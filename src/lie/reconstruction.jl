### Output ###

@inline _monomial_exp(m::PackedMonomial, shifts::Vector{Int}, i::Int) =
    exponent(m, i) + @inbounds(shifts[i])
@inline _monomial_exp(::Nothing, exps::Vector{Int}, i::Int) = @inbounds exps[i]

function _build_monomial(
    m::M, exps::Vector{Int}, atoms::AtomTable, all_plain::Bool, coeff::Number=1
) where {M<:Union{Nothing,PackedMonomial}}
    natoms = length(atoms.unwrapped)
    n_nz = 0
    first_i = 0
    first_e = 0
    @inbounds for i in 1:natoms
        e = _monomial_exp(m, exps, i)
        if e > 0
            n_nz += 1
            if n_nz == 1
                first_i = i
                first_e = e
            end
        end
    end
    n_nz == 0 && return nothing
    if all_plain
        if n_nz == 1 && coeff === 1
            u = @inbounds atoms.unwrapped[first_i]
            return first_e == 1 ? u : u^first_e
        end
        kh = Vector{UInt}(undef, n_nz)
        ks = Vector{BasicSymbolic{SymReal}}(undef, n_nz)
        vs = Vector{Number}(undef, n_nz)
        pos = 0
        @inbounds for i in 1:natoms
            e = _monomial_exp(m, exps, i)
            if e > 0
                pos += 1
                u = atoms.unwrapped[i]
                ks[pos] = u
                kh[pos] = hash(u)::UInt
                vs[pos] = e
            end
        end
        return SymbolicUtils.Mul{SymReal}(
            coeff, QuestBase.build_sorted_acdict!(kh, ks, vs); type=Real
        )
    end
    factors = BasicSymbolic{SymReal}[]
    sizehint!(factors, n_nz)
    @inbounds for i in 1:natoms
        e = _monomial_exp(m, exps, i)
        e > 0 && push!(factors, e == 1 ? atoms.unwrapped[i] : atoms.unwrapped[i]^e)
    end
    return length(factors) == 1 ? factors[1] : mul_worker(SymReal, factors)
end

function _fraction_no_compound(p::Polynomial{C,W}, atoms::AtomTable) where {C,W}
    natoms = length(atoms.unwrapped)
    shifts = zeros(Int, natoms)
    has_shift = false
    for m in keys(p.terms)
        @inbounds for i in 1:natoms
            e = exponent(m, i)
            if e < 0
                has_shift = true
                neg = -e
                neg > shifts[i] && (shifts[i] = neg)
            end
        end
    end
    all_plain = true
    @inbounds for i in 1:natoms
        if !atoms.plain_atom[i]
            if shifts[i] > 0 || any(m -> !iszero(exponent(m, i)), keys(p.terms))
                all_plain = false
                break
            end
        end
    end
    num_node = if all_plain
        if length(p.terms) == 1
            m, c = first(p.terms)
            if iszero(c)
                unwrap(Num(0))
            else
                cv = QuestBase.number_value(c)
                node = _build_monomial(m, shifts, atoms, true, isone(cv) ? 1 : cv)
                node === nothing ? SymbolicUtils.Const{SymReal}(cv) : node
            end
        else
            nt = length(p.terms)
            const_val = zero(C)
            kh = Vector{UInt}(undef, nt)
            ks = Vector{BasicSymbolic{SymReal}}(undef, nt)
            vs = Vector{Number}(undef, nt)
            n = 0
            for (m, c) in p.terms
                iszero(c) && continue
                key = _build_monomial(m, shifts, atoms, true)
                if key === nothing
                    const_val += c
                else
                    n += 1
                    @inbounds begin
                        ks[n] = key
                        kh[n] = hash(key)::UInt
                        vs[n] = QuestBase.number_value(c)
                    end
                end
            end
            if n == 0
                SymbolicUtils.Const{SymReal}(QuestBase.number_value(const_val))
            else
                if n < nt
                    resize!(kh, n)
                    resize!(ks, n)
                    resize!(vs, n)
                end
                SymbolicUtils.Add{SymReal}(
                    QuestBase.number_value(const_val),
                    QuestBase.build_sorted_acdict!(kh, ks, vs);
                    type=Real,
                )
            end
        end
    else
        terms = BasicSymbolic{SymReal}[]
        sizehint!(terms, length(p.terms))
        for (m, c) in p.terms
            iszero(c) && continue
            key = _build_monomial(m, shifts, atoms, false)
            c_node = SymbolicUtils.Const{SymReal}(QuestBase.number_value(c))
            if key === nothing
                push!(terms, c_node)
            elseif isone(c)
                push!(terms, key)
            else
                push!(terms, mul_worker(SymReal, BasicSymbolic{SymReal}[c_node, key]))
            end
        end
        isempty(terms) ? unwrap(Num(0)) : add_worker(SymReal, terms)
    end
    has_shift || return Num(num_node)
    denom_node = _build_monomial(nothing, shifts, atoms, all_plain)
    return denom_node === nothing ? Num(num_node) : Num(num_node) / Num(denom_node)
end

"""
`p` as one fraction: the numerator a polynomial in the atoms, the denominator the product
of the highest inverse power of every atom and of every inverted denominator in `p`.
"""
function fraction(p::Polynomial{C,W}, atoms::AtomTable) where {C,W}
    isempty(p) && return Num(0)
    has_compound_denom = false
    if !isempty(atoms.denominators)
        for i in keys(atoms.denominators)
            for m in keys(p.terms)
                if !iszero(exponent(m, i))
                    has_compound_denom = true
                    break
                end
            end
            has_compound_denom && break
        end
    end
    has_compound_denom || return _fraction_no_compound(p, atoms)

    natoms = length(atoms.expressions)
    terms = [(unpack(m, natoms), c) for (m, c) in p.terms]
    shift = Dict{Int,Int}()
    for (m, _) in terms, (i, e) in m
        if haskey(atoms.denominators, i)
            shift[i] = max(get(shift, i, 0), e)
        elseif e < 0
            shift[i] = max(get(shift, i, 0), -e)
        end
    end
    denom_terms = Dict{Int,Vector{Tuple{SparseMonomial,C}}}()
    for (i, _) in shift
        haskey(atoms.denominators, i) || continue
        denom_terms[i] = sparse_terms!(atoms, C, atoms.denominators[i])
    end
    numerator = Dict{SparseMonomial,C}()
    for (m, c) in terms
        powers = Dict{Int,Int}(i => e for (i, e) in m if !haskey(atoms.denominators, i))
        cleared = Dict{SparseMonomial,C}()
        for (i, k) in shift
            haskey(atoms.denominators, i) || (powers[i] = get(powers, i, 0) + k)
        end
        cleared[sparse_monomial(powers)] = c
        for (i, k) in shift
            haskey(atoms.denominators, i) || continue
            denominator = denom_terms[i]
            for _ in 1:(k - sparse_power(m, i))
                cleared = sparse_product(cleared, denominator)
            end
        end
        for (mc, cc) in cleared
            numerator[mc] = get(numerator, mc, zero(C)) + cc
        end
    end
    num_expr = Num(sparse_expression(numerator, atoms))
    isempty(shift) && return num_expr
    denominator = prod(
        (haskey(atoms.denominators, i) ? atoms.denominators[i] : atoms.expressions[i])^k for
        (i, k) in shift;
        init=Num(1),
    )
    return num_expr / denominator
end

function sparse_power(m::SparseMonomial, atom::Int)
    for (i, e) in m
        i == atom && return e
    end
    return 0
end

function sparse_product(
    a::Dict{SparseMonomial,C}, b::Vector{Tuple{SparseMonomial,C}}
) where {C}
    product = Dict{SparseMonomial,C}()
    for (ma, ca) in a, (mb, cb) in b
        powers = Dict{Int,Int}(ma)
        for (i, e) in mb
            powers[i] = get(powers, i, 0) + e
        end
        m = sparse_monomial(powers)
        product[m] = get(product, m, zero(C)) + ca * cb
    end
    return product
end

"The expression of a polynomial with nonnegative powers, each term interned once."
function sparse_expression(p::Dict{SparseMonomial,C}, atoms::AtomTable) where {C}
    all_plain = true
    for (m, c) in p
        iszero(c) && continue
        for (i, _) in m
            if !@inbounds(atoms.plain_atom[i])
                all_plain = false
                break
            end
        end
        all_plain || break
    end
    if all_plain
        nt = length(p)
        const_val = zero(C)
        kh = Vector{UInt}(undef, nt)
        ks = Vector{BasicSymbolic{SymReal}}(undef, nt)
        vs = Vector{Number}(undef, nt)
        n = 0
        for (m, c) in p
            iszero(c) && continue
            if isempty(m)
                const_val += c
            else
                key = if length(m) == 1
                    i, e = m[1]
                    u = @inbounds atoms.unwrapped[i]
                    e == 1 ? u : u^e
                else
                    nm = length(m)
                    pkh = Vector{UInt}(undef, nm)
                    pks = Vector{BasicSymbolic{SymReal}}(undef, nm)
                    pvs = Vector{Number}(undef, nm)
                    @inbounds for (pi, (i, e)) in enumerate(m)
                        u = atoms.unwrapped[i]
                        pks[pi] = u
                        pkh[pi] = hash(u)::UInt
                        pvs[pi] = e
                    end
                    SymbolicUtils.Mul{SymReal}(
                        1, QuestBase.build_sorted_acdict!(pkh, pks, pvs); type=Real
                    )
                end
                n += 1
                @inbounds begin
                    ks[n] = key
                    kh[n] = hash(key)::UInt
                    vs[n] = QuestBase.number_value(c)
                end
            end
        end
        n == 0 && return SymbolicUtils.Const{SymReal}(QuestBase.number_value(const_val))
        if n < nt
            resize!(kh, n)
            resize!(ks, n)
            resize!(vs, n)
        end
        return SymbolicUtils.Add{SymReal}(
            QuestBase.number_value(const_val),
            QuestBase.build_sorted_acdict!(kh, ks, vs);
            type=Real,
        )
    end
    terms = BasicSymbolic{SymReal}[]
    sizehint!(terms, length(p))
    for (m, c) in p
        iszero(c) && continue
        factors = BasicSymbolic{SymReal}[]
        isone(c) || push!(factors, SymbolicUtils.Const{SymReal}(QuestBase.number_value(c)))
        for (i, e) in m
            u = @inbounds atoms.unwrapped[i]
            push!(factors, e == 1 ? u : u^e)
        end
        if isempty(factors)
            push!(terms, SymbolicUtils.Const{SymReal}(1))
        elseif length(factors) == 1
            push!(terms, factors[1])
        else
            push!(terms, mul_worker(SymReal, factors))
        end
    end
    isempty(terms) && return unwrap(Num(0))
    return add_worker(SymReal, terms)
end
