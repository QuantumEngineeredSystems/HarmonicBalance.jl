### Frequencies ###

"""
The base frequencies of a periodic field. Every frequency the recursion produces is an
integer combination of the frequencies of the field itself, hence a rational combination
``\\sum_i k_i a_i`` of their monomials `atoms`, stored as the vector `k`. Its sign is
canonical: the first nonzero entry is positive.
"""
struct FrequencyBasis
    atoms::Vector{Num}
end

function FrequencyBasis(series::Vector{Vector{FourierComponent}})
    atoms = Num[]
    for components in series, component in components
        for (_, atom) in frequency_terms(component.frequency)
            any(a -> isequal(a, atom), atoms) || push!(atoms, atom)
        end
    end
    return FrequencyBasis(atoms)
end

"The terms `coefficient * atom` of the frequency `ν`."
function frequency_terms(ν::Num)
    return map(QuestBase.expanded_terms(unwrap(ν))) do term
        coefficient = 1 // 1
        atom = Num(1)
        for factor in term.factors
            if SymbolicUtils.isconst(factor)
                coefficient *= QuestBase.with_const(Rational{Int}, factor)
            else
                atom *= Num(factor)
            end
        end
        return coefficient, atom
    end
end

const FrequencyKey = Vector{Rational{Int}}

function frequency_key(basis::FrequencyBasis, ν::Num)
    key = zeros(Rational{Int}, length(basis.atoms))
    for (coefficient, atom) in frequency_terms(ν)
        iszero(coefficient) && continue
        for (i, a) in enumerate(basis.atoms)
            isequal(a, atom) && (key[i] += coefficient)
        end
    end
    return key
end

zero_key(basis::FrequencyBasis) = zeros(Rational{Int}, length(basis.atoms))

function frequency(basis::FrequencyBasis, key::FrequencyKey)
    acc = Num(0)
    has_term = false
    for (k, a) in zip(key, basis.atoms)
        iszero(k) && continue
        term = isone(k) ? a : (k == -1 ? -a : _number_value(k) * a)
        acc = has_term ? acc + term : term
        has_term = true
    end
    return acc
end

"`key` with its canonical sign, and whether it was flipped."
function canonical(key::FrequencyKey)
    for value in key
        iszero(value) && continue
        return value < 0 ? (-key, true) : (key, false)
    end
    return key, false
end

"Canonicalize `key` in place and return whether its sign was flipped."
function _canonicalize!(key::FrequencyKey)::Bool
    @inbounds for value in key
        iszero(value) && continue
        if value < 0
            for i in eachindex(key)
                key[i] = -key[i]
            end
            return true
        end
        return false
    end
    return false
end

"""
The canonical frequencies of products of up to `order` harmonics with the frequencies
`keys`, a superset of every frequency the triangle meets to that order.
"""
function reachable_frequencies(keys::Vector{FrequencyKey}, order::Int)
    reached = Set{FrequencyKey}(keys)
    frontier = copy(reached)
    for _ in 2:order
        next = Set{FrequencyKey}()
        for a in frontier, b in keys, combined in (a + b, a - b)
            key = first(canonical(combined))
            key in reached || push!(next, key)
        end
        union!(reached, next)
        frontier = next
    end
    return reached
end

### Atoms ###

"""
The atoms of the coefficient polynomials: the factors of the coefficients of the field,
among them the slow variables, and one atom for the inverse of every denominator that is
not a monomial. Monomial denominators enter as negative powers.
"""
struct AtomTable
    expressions::Vector{Num}
    unwrapped::Vector{BasicSymbolic{SymReal}}
    plain_atom::Vector{Bool}
    index::Dict{Num,Int}
    inverses::Dict{Num,Int}
    denominators::Dict{Int,Num}
    variables::Vector{Num}
end

function is_plain_atom(u::BasicSymbolic{SymReal})
    return !(
        SymbolicUtils.isconst(u) ||
        SymbolicUtils.isadd(u) ||
        SymbolicUtils.ismul(u) ||
        SymbolicUtils.isdiv(u) ||
        SymbolicUtils.ispow(u)
    )
end

function AtomTable(variables::Vector{Num})
    table = AtomTable(
        Num[],
        BasicSymbolic{SymReal}[],
        Bool[],
        Dict{Num,Int}(),
        Dict{Num,Int}(),
        Dict{Int,Num}(),
        variables,
    )
    foreach(v -> atom_index!(table, v), variables)
    return table
end

function atom_index!(table::AtomTable, atom::Num)
    return get!(table.index, atom) do
        is_variable = any(v -> isequal(v, atom), table.variables)
        is_variable ||
            !any(v -> QuestBase.occurs_in(v, atom), table.variables) ||
            throw(
                ArgumentError("The factor $atom is not polynomial in the slow variables.")
            )
        push!(table.expressions, atom)
        u = unwrap(atom)
        push!(table.unwrapped, u)
        push!(table.plain_atom, is_plain_atom(u))
        return length(table.expressions)
    end
end

function inverse_index!(table::AtomTable, denominator::Num)
    return get!(table.inverses, denominator) do
        any(v -> QuestBase.occurs_in(v, denominator), table.variables) && throw(
            ArgumentError("The denominator $denominator depends on the slow variables.")
        )
        inv_expr = 1 / denominator
        push!(table.expressions, inv_expr)
        u = unwrap(inv_expr)
        push!(table.unwrapped, u)
        push!(table.plain_atom, false)
        table.denominators[length(table.expressions)] = denominator
        return length(table.expressions)
    end
end

variable_index(table::AtomTable, j::Int) = table.index[table.variables[j]]

"A monomial `Π atomᵢ^eᵢ` as its nonzero `i => eᵢ`, sorted by atom."
const SparseMonomial = Vector{Pair{Int,Int}}

function sparse_monomial(powers::Dict{Int,Int})
    return sort!([i => e for (i, e) in powers if !iszero(e)]; by=first)
end

function _add_sparse_power!(m::SparseMonomial, atom::Int, delta::Int)
    iszero(delta) && return m
    for k in eachindex(m)
        i, e = @inbounds m[k]
        if i == atom
            ne = e + delta
            if iszero(ne)
                deleteat!(m, k)
            else
                @inbounds m[k] = atom => ne
            end
            return m
        elseif i > atom
            insert!(m, k, atom => delta)
            return m
        end
    end
    push!(m, atom => delta)
    return m
end

"The terms `coefficient * monomial` of `x`, registering its factors and denominators."
function sparse_terms!(atoms::AtomTable, ::Type{C}, x::Num) where {C}
    expanded = QuestBase.expanded_terms(unwrap(x))
    terms = Vector{Tuple{SparseMonomial,C}}(undef, length(expanded))
    for (ti, term) in enumerate(expanded)
        coefficient = one(C)
        powers = SparseMonomial()
        for factor in term.factors
            if SymbolicUtils.isconst(factor)
                coefficient *= QuestBase.with_const(C, factor)
            else
                i = atom_index!(atoms, Num(factor))
                _add_sparse_power!(powers, i, 1)
            end
        end
        if SymbolicUtils.isconst(term.denominator)
            coefficient /= QuestBase.with_const(C, term.denominator)
        else
            inverse, inverted = sparse_inverse!(atoms, C, Num(term.denominator))
            coefficient *= inverse
            for (i, e) in inverted
                _add_sparse_power!(powers, i, e)
            end
        end
        @inbounds terms[ti] = (powers, coefficient)
    end
    return terms
end

"`1 / denominator` as `coefficient * monomial`."
function sparse_inverse!(atoms::AtomTable, ::Type{C}, denominator::Num) where {C}
    terms = sparse_terms!(atoms, C, denominator)
    if length(terms) == 1
        m, c = only(terms)
        return inv(c), SparseMonomial([i => -e for (i, e) in m])
    end
    return one(C), SparseMonomial([inverse_index!(atoms, denominator) => 1])
end

### Packed monomials ###

# Four exponents per word, each biased by 2^14 into the lower 15 bits of a 16-bit slot.
# A product adds words and removes one bias; a slot leaving the range sets its top bit.
const SLOT_BIAS = UInt64(0x4000)
const BIAS_WORD = 0x4000_4000_4000_4000
const OVERFLOW_MASK = 0x8000_8000_8000_8000

"A monomial with the exponents of every atom packed into `W` words."
const PackedMonomial{W} = NTuple{W,UInt64}

# Bucket to multiples of 4 words (16 atoms) so typical systems share one compiled `Val{4}` specialization.
words_for(atoms::AtomTable) = 4 * max(1, cld(length(atoms.expressions), 16))

slot(atom::Int) = (div(atom - 1, 4) + 1, 16 * mod(atom - 1, 4))

function pack(::Val{W}, m::SparseMonomial) where {W}
    words = ntuple(_ -> BIAS_WORD, Val(W))
    for (i, e) in m
        word, shift = slot(i)
        delta = reinterpret(UInt64, Int64(e)) << shift
        words = Base.setindex(words, words[word] + delta, word)
    end
    return words
end

function exponent(m::PackedMonomial, atom::Int)
    word, shift = slot(atom)
    return Int((m[word] >> shift) & 0xffff) - Int(SLOT_BIAS)
end

function unpack(m::PackedMonomial{W}, natoms::Int) where {W}
    return SparseMonomial([
        i => exponent(m, i) for i in 1:natoms if !iszero(exponent(m, i))
    ])
end

function monomial_product(a::PackedMonomial{W}, b::PackedMonomial{W}) where {W}
    product = ntuple(k -> a[k] + b[k] - BIAS_WORD, Val(W))
    any(word -> !iszero(word & OVERFLOW_MASK), product) &&
        throw(OverflowError("A power in the averaged flow exceeds the packed range."))
    return product
end

"`m` with the power of `atom` lowered by one."
function lowered(m::PackedMonomial{W}, atom::Int) where {W}
    word, shift = slot(atom)
    return Base.setindex(m, m[word] - (UInt64(1) << shift), word)
end

function make_probe_mask(::Val{W}, probe_atoms::Vector{Int}) where {W}
    mask = ntuple(_ -> UInt64(0), Val(W))
    for atom in probe_atoms
        word, shift = slot(atom)
        mask = Base.setindex(mask, mask[word] | (UInt64(0xffff) << shift), word)
    end
    return mask
end

@inline function has_probe(m::PackedMonomial{W}, mask::NTuple{W,UInt64}) where {W}
    acc = UInt64(0)
    @inbounds for k in 1:W
        acc |= (m[k] ⊻ BIAS_WORD) & mask[k]
    end
    return !iszero(acc)
end

function probe_degree(m::PackedMonomial{W}, probe_atoms::Vector{Int}) where {W}
    deg = 0
    for atom in probe_atoms
        e = exponent(m, atom)
        e < 0 && return -1
        deg += e
    end
    return deg
end

### Polynomials ###

"A sparse Laurent polynomial over the atoms of an [`AtomTable`](@ref)."
struct Polynomial{C,W}
    terms::Dict{PackedMonomial{W},C}
end

Polynomial{C,W}() where {C,W} = Polynomial{C,W}(Dict{PackedMonomial{W},C}())

Base.copy(p::Polynomial) = typeof(p)(copy(p.terms))
Base.isempty(p::Polynomial) = isempty(p.terms)

function add_term!(p::Polynomial{C,W}, m::PackedMonomial{W}, c::C) where {C,W}
    iszero(c) && return p
    d = p.terms
    index = Base.ht_keyindex2!(d, m)
    if index > 0
        @inbounds begin
            total = d.vals[index] + c
            if iszero(total)
                delete!(d, m)
            else
                d.vals[index] = total
            end
        end
    else
        @inbounds Base._setindex!(d, c, m, -index)
    end
    return p
end

"`p += weight * q`"
function add!(p::Polynomial{C,W}, q::Polynomial{C,W}, weight::C) where {C,W}
    for (m, c) in q.terms
        add_term!(p, m, weight * c)
    end
    return p
end

"`p += weight * a * b`"
function add_product!(
    p::Polynomial{C,W}, a::Polynomial{C,W}, b::Polynomial{C,W}, weight::C, ::Nothing=nothing
) where {C,W}
    for (ma, ca) in a.terms
        wa = weight * ca
        for (mb, cb) in b.terms
            add_term!(p, monomial_product(ma, mb), wa * cb)
        end
    end
    return p
end

function add_product!(
    p::Polynomial{C,W},
    a::Polynomial{C,W},
    b::Polynomial{C,W},
    weight::C,
    probe_mask::NTuple{W,UInt64},
) where {C,W}
    for (ma, ca) in a.terms
        wa = weight * ca
        if has_probe(ma, probe_mask)
            for (mb, cb) in b.terms
                has_probe(mb, probe_mask) && continue
                add_term!(p, monomial_product(ma, mb), wa * cb)
            end
        else
            for (mb, cb) in b.terms
                add_term!(p, monomial_product(ma, mb), wa * cb)
            end
        end
    end
    return p
end

"`weight * factor * p`"
function times_monomial(
    p::Polynomial{C,W}, factor::PackedMonomial{W}, weight::C
) where {C,W}
    result = Polynomial{C,W}()
    (iszero(weight) || isempty(p.terms)) && return result
    sizehint!(result.terms, length(p.terms))
    for (m, c) in p.terms
        result.terms[monomial_product(m, factor)] = weight * c
    end
    return result
end

function derivative(p::Polynomial{C,W}, atom::Int) where {C,W}
    dp = _derivative_nonempty(p, atom)
    return dp === nothing ? Polynomial{C,W}() : dp
end

function _derivative_nonempty(
    p::Polynomial{C,W}, atom::Int
)::Union{Nothing,Polynomial{C,W}} where {C,W}
    isempty(p.terms) && return nothing
    n_nz = 0
    for m in keys(p.terms)
        iszero(exponent(m, atom)) || (n_nz += 1)
    end
    n_nz == 0 && return nothing
    result = Polynomial{C,W}()
    sizehint!(result.terms, n_nz)
    for (m, c) in p.terms
        power = exponent(m, atom)
        iszero(power) || (result.terms[lowered(m, atom)] = c * power)
    end
    return result
end

function Polynomial{C,W}(terms::Vector{Tuple{SparseMonomial,C}}) where {C,W}
    p = Polynomial{C,W}()
    for (m, c) in terms
        add_term!(p, pack(Val(W), m), c)
    end
    return p
end

"Flip the sign of the `reflected` atoms, `x → -x`."
function reflect!(p::Polynomial, reflected::Vector{Int})
    for (m, c) in p.terms
        isodd(sum(i -> exponent(m, i), reflected; init=0)) && (p.terms[m] = -c)
    end
    return p
end

### Output ###

_number_value(v::Real) = v
_number_value(v::Rational) = isone(denominator(v)) ? numerator(v) : v

function _monomial_from_shifts(
    m::PackedMonomial{W}, shifts::Vector{Int}, atoms::AtomTable, all_plain::Bool
) where {W}
    natoms = length(atoms.unwrapped)
    n_nz = 0
    first_i = 0
    first_e = 0
    @inbounds for i in 1:natoms
        e = exponent(m, i) + shifts[i]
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
        if n_nz == 1
            u = @inbounds atoms.unwrapped[first_i]
            return first_e == 1 ? u : u^first_e
        end
        powers = SymbolicUtils.ACDict{SymReal}()
        sizehint!(powers, n_nz)
        @inbounds for i in 1:natoms
            e = exponent(m, i) + shifts[i]
            e > 0 && (powers[atoms.unwrapped[i]] = e)
        end
        return SymbolicUtils.Mul{SymReal}(1, powers; type=Real)
    end
    factors = BasicSymbolic{SymReal}[]
    sizehint!(factors, n_nz)
    @inbounds for i in 1:natoms
        e = exponent(m, i) + shifts[i]
        e > 0 && push!(factors, e == 1 ? atoms.unwrapped[i] : atoms.unwrapped[i]^e)
    end
    return length(factors) == 1 ? factors[1] : mul_worker(SymReal, factors)
end

function _monomial_from_exponents(exps::Vector{Int}, atoms::AtomTable, all_plain::Bool)
    natoms = length(atoms.unwrapped)
    n_nz = 0
    first_i = 0
    first_e = 0
    @inbounds for i in 1:natoms
        e = exps[i]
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
        if n_nz == 1
            u = @inbounds atoms.unwrapped[first_i]
            return first_e == 1 ? u : u^first_e
        end
        powers = SymbolicUtils.ACDict{SymReal}()
        sizehint!(powers, n_nz)
        @inbounds for i in 1:natoms
            e = exps[i]
            e > 0 && (powers[atoms.unwrapped[i]] = e)
        end
        return SymbolicUtils.Mul{SymReal}(1, powers; type=Real)
    end
    factors = BasicSymbolic{SymReal}[]
    sizehint!(factors, n_nz)
    @inbounds for i in 1:natoms
        e = exps[i]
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
                cv = _number_value(c)
                n_nz = 0
                first_i = 0
                first_e = 0
                @inbounds for i in 1:natoms
                    e = exponent(m, i) + shifts[i]
                    if e > 0
                        n_nz += 1
                        if n_nz == 1
                            first_i = i
                            first_e = e
                        end
                    end
                end
                if n_nz == 0
                    SymbolicUtils.Const{SymReal}(cv)
                elseif n_nz == 1 && isone(cv)
                    u = @inbounds atoms.unwrapped[first_i]
                    first_e == 1 ? u : u^first_e
                else
                    powers = SymbolicUtils.ACDict{SymReal}()
                    sizehint!(powers, n_nz)
                    @inbounds for i in 1:natoms
                        e = exponent(m, i) + shifts[i]
                        e > 0 && (powers[atoms.unwrapped[i]] = e)
                    end
                    SymbolicUtils.Mul{SymReal}(cv, powers; type=Real)
                end
            end
        else
            const_val = zero(C)
            ac = SymbolicUtils.ACDict{SymReal}()
            sizehint!(ac, length(p.terms))
            for (m, c) in p.terms
                iszero(c) && continue
                key = _monomial_from_shifts(m, shifts, atoms, true)
                if key === nothing
                    const_val += c
                else
                    ac[key] = _number_value(c)
                end
            end
            SymbolicUtils.Add{SymReal}(_number_value(const_val), ac; type=Real)
        end
    else
        terms = BasicSymbolic{SymReal}[]
        sizehint!(terms, length(p.terms))
        for (m, c) in p.terms
            iszero(c) && continue
            key = _monomial_from_shifts(m, shifts, atoms, false)
            c_node = SymbolicUtils.Const{SymReal}(_number_value(c))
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
    denom_node = _monomial_from_exponents(shifts, atoms, all_plain)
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
        const_val = zero(C)
        ac = SymbolicUtils.ACDict{SymReal}()
        sizehint!(ac, length(p))
        for (m, c) in p
            iszero(c) && continue
            if isempty(m)
                const_val += c
            elseif length(m) == 1
                i, e = m[1]
                u = @inbounds atoms.unwrapped[i]
                ac[e == 1 ? u : u^e] = _number_value(c)
            else
                powers = SymbolicUtils.ACDict{SymReal}()
                sizehint!(powers, length(m))
                for (i, e) in m
                    powers[@inbounds atoms.unwrapped[i]] = e
                end
                ac[SymbolicUtils.Mul{SymReal}(1, powers; type=Real)] = _number_value(c)
            end
        end
        return SymbolicUtils.Add{SymReal}(_number_value(const_val), ac; type=Real)
    end
    terms = BasicSymbolic{SymReal}[]
    sizehint!(terms, length(p))
    for (m, c) in p
        iszero(c) && continue
        factors = BasicSymbolic{SymReal}[]
        isone(c) || push!(factors, SymbolicUtils.Const{SymReal}(_number_value(c)))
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

### Spectra ###

"""
One component ``\\sum_\\nu c_\\nu \\cos\\nu t + s_\\nu \\sin\\nu t`` of a periodic field, by
its coefficients. The time-independent part is the cosine coefficient at the zero frequency.
"""
struct Spectrum{P<:Polynomial}
    cosines::Dict{FrequencyKey,P}
    sines::Dict{FrequencyKey,P}
end

Spectrum{P}() where {P} = Spectrum{P}(Dict{FrequencyKey,P}(), Dict{FrequencyKey,P}())

function Base.copy(s::Spectrum{P}) where {P}
    copies(d) = Dict{FrequencyKey,P}(k => copy(p) for (k, p) in d)
    return Spectrum{P}(copies(s.cosines), copies(s.sines))
end

Base.isempty(s::Spectrum) = isempty(s.cosines) && isempty(s.sines)

coefficient!(d::Dict{FrequencyKey,P}, key::FrequencyKey) where {P} = get!(P, d, key)

function _coefficient_from_buf!(d::Dict{FrequencyKey,P}, buf::FrequencyKey) where {P}
    p = get(d, buf, nothing)
    if p === nothing
        p = P()
        d[copy(buf)] = p
    end
    return p
end

"Drop the coefficients that cancelled."
function prune!(s::Spectrum)
    filter!(p -> !isempty(last(p)), s.cosines)
    filter!(p -> !isempty(last(p)), s.sines)
    return s
end

function _set_sum!(buf::FrequencyKey, α::FrequencyKey, β::FrequencyKey)
    @inbounds for i in eachindex(buf)
        buf[i] = α[i] + β[i]
    end
    return buf
end

function _set_diff!(buf::FrequencyKey, α::FrequencyKey, β::FrequencyKey)
    @inbounds for i in eachindex(buf)
        buf[i] = α[i] - β[i]
    end
    return buf
end

function _add_cosine_buf!(
    s::Spectrum{P}, buf::FrequencyKey, a::P, b::P, weight::C, probe_mask
) where {C,P<:Polynomial{C}}
    _canonicalize!(buf)
    add_product!(_coefficient_from_buf!(s.cosines, buf), a, b, weight, probe_mask)
    return s
end

function _add_sine_buf!(
    s::Spectrum{P}, buf::FrequencyKey, a::P, b::P, weight::C, probe_mask
) where {C,P<:Polynomial{C}}
    flipped = _canonicalize!(buf)
    all(iszero, buf) && return s
    add_product!(
        _coefficient_from_buf!(s.sines, buf), a, b, flipped ? -weight : weight, probe_mask
    )
    return s
end

"""
Add `weight * a * b` to `s`, with the products of harmonics turned into sums:
`cos α cos β = (cos(α-β) + cos(α+β))/2`, `sin α sin β = (cos(α-β) - cos(α+β))/2` and
`cos α sin β = (sin(α+β) - sin(α-β))/2`.
"""
function add_product!(
    s::Spectrum{P}, a::Spectrum{P}, b::Spectrum{P}, weight::C, probe_mask=nothing
) where {C,P<:Polynomial{C}}
    (isempty(a) || isempty(b)) && return s
    nb = length(isempty(a.cosines) ? first(keys(a.sines)) : first(keys(a.cosines)))
    buf = FrequencyKey(undef, nb)
    half = weight / 2
    for (α, ca) in a.cosines
        for (β, cb) in b.cosines
            _set_diff!(buf, α, β)
            _add_cosine_buf!(s, buf, ca, cb, half, probe_mask)
            _set_sum!(buf, α, β)
            _add_cosine_buf!(s, buf, ca, cb, half, probe_mask)
        end
        for (β, sb) in b.sines
            _set_sum!(buf, α, β)
            _add_sine_buf!(s, buf, ca, sb, half, probe_mask)
            _set_diff!(buf, α, β)
            _add_sine_buf!(s, buf, ca, sb, -half, probe_mask)
        end
    end
    for (α, sa) in a.sines
        for (β, cb) in b.cosines
            _set_sum!(buf, α, β)
            _add_sine_buf!(s, buf, sa, cb, half, probe_mask)
            _set_diff!(buf, α, β)
            _add_sine_buf!(s, buf, sa, cb, half, probe_mask)
        end
        for (β, sb) in b.sines
            _set_diff!(buf, α, β)
            _add_cosine_buf!(s, buf, sa, sb, half, probe_mask)
            _set_sum!(buf, α, β)
            _add_cosine_buf!(s, buf, sa, sb, -half, probe_mask)
        end
    end
    return s
end

"Add the zero-frequency (mean) part of `weight * a * b` to `p`."
function add_product_mean!(
    p::P, a::Spectrum{P}, b::Spectrum{P}, weight::C, zero::FrequencyKey, probe_mask=nothing
) where {C,P<:Polynomial{C}}
    (isempty(a) || isempty(b)) && return p
    half = weight / 2
    if length(a.cosines) <= length(b.cosines)
        for (α, ca) in a.cosines
            cb = get(b.cosines, α, nothing)
            cb === nothing && continue
            add_product!(p, ca, cb, α == zero ? weight : half, probe_mask)
        end
    else
        for (β, cb) in b.cosines
            ca = get(a.cosines, β, nothing)
            ca === nothing && continue
            add_product!(p, ca, cb, β == zero ? weight : half, probe_mask)
        end
    end
    if length(a.sines) <= length(b.sines)
        for (α, sa) in a.sines
            sb = get(b.sines, α, nothing)
            sb === nothing && continue
            add_product!(p, sa, sb, half, probe_mask)
        end
    else
        for (β, sb) in b.sines
            sa = get(a.sines, β, nothing)
            sa === nothing && continue
            add_product!(p, sa, sb, half, probe_mask)
        end
    end
    return p
end

function derivative(s::Spectrum{P}, atom::Int) where {P}
    result = Spectrum{P}()
    for (target, source) in ((result.cosines, s.cosines), (result.sines, s.sines))
        for (key, p) in source
            dp = _derivative_nonempty(p, atom)
            dp === nothing || (target[key] = dp)
        end
    end
    return result
end

function mean_value(s::Spectrum{P}, basis::FrequencyBasis) where {P}
    return get(s.cosines, zero_key(basis), P())
end

"Add `weight` times the oscillating part of `source` to `s`."
function add_oscillations!(
    s::Spectrum{P}, source::Spectrum{P}, weight::C
) where {C,P<:Polynomial{C}}
    for (key, p) in source.cosines
        all(iszero, key) || add!(coefficient!(s.cosines, key), p, weight)
    end
    for (key, p) in source.sines
        add!(coefficient!(s.sines, key), p, weight)
    end
    return prune!(s)
end

### Fields ###

"""
A periodic vector field by the spectra of its components, with their Jacobian if the field
enters a Lie derivative later on, and none otherwise.
"""
struct SpectralField{P<:Polynomial}
    components::Vector{Spectrum{P}}
    jacobian::Matrix{Spectrum{P}}
end

function SpectralField(
    components::Vector{Spectrum{P}}, variable_atoms::Vector{Int}, differentiate::Bool
) where {P}
    foreach(prune!, components)
    columns = differentiate ? variable_atoms : Int[]
    jacobian = [derivative(c, atom) for c in components, atom in columns]
    return SpectralField{P}(components, jacobian)
end

is_zero(field::SpectralField) = all(isempty, field.components)

"Add `weight * L(W) Z = weight * (DW⋅Z - DZ⋅W)` to `entry`."
function add_lie_derivative!(
    entry::Vector{Spectrum{P}},
    weight::C,
    W::SpectralField{P},
    Z::SpectralField{P},
    probe_mask=nothing,
) where {C,P<:Polynomial{C}}
    for i in eachindex(entry), j in eachindex(Z.components)
        add_product!(entry[i], W.jacobian[i, j], Z.components[j], weight, probe_mask)
        add_product!(entry[i], Z.jacobian[i, j], W.components[j], -weight, probe_mask)
    end
    return entry
end

"Add the zero-frequency (mean) part of `weight * L(W) Z` to `entry`."
function add_lie_derivative_mean!(
    entry::Vector{P},
    weight::C,
    W::SpectralField{P},
    Z::SpectralField{P},
    zero::FrequencyKey,
    probe_mask=nothing,
) where {C,P<:Polynomial{C}}
    for i in eachindex(entry), j in eachindex(Z.components)
        add_product_mean!(
            entry[i], W.jacobian[i, j], Z.components[j], weight, zero, probe_mask
        )
        add_product_mean!(
            entry[i], Z.jacobian[i, j], W.components[j], -weight, zero, probe_mask
        )
    end
    return entry
end

"""
The zero-mean generator ``W`` with ``\\partial_t W = g - K``, for ``K`` = `known`: the
antiderivative of the oscillating part of ``K`` with opposite sign,
``(s \\cos\\nu t - c \\sin\\nu t)/\\nu`` for every harmonic. `inverses` holds ``1/\\nu`` for
every frequency.
"""
function homological_generator(
    known::SpectralField{P},
    inverses::Dict{FrequencyKey,Tuple{C,PackedMonomial{W}}},
    variable_atoms::Vector{Int},
) where {C,W,P<:Polynomial{C,W}}
    components = map(known.components) do spectrum
        generator = Spectrum{P}()
        for (key, c) in spectrum.cosines
            all(iszero, key) && continue
            inverse, inverted = inverses[key]
            generator.sines[key] = times_monomial(c, inverted, -inverse)
        end
        for (key, s) in spectrum.sines
            inverse, inverted = inverses[key]
            generator.cosines[key] = times_monomial(s, inverted, inverse)
        end
        return generator
    end
    return SpectralField(components, variable_atoms, true)
end

### Averaging ###

"""
$(TYPEDSIGNATURES)

The autonomous slow flow of ``\\dot u = f(u, t)``, with ``f`` = `field`, to the given
`order`, by Hori-Deprit averaging.

The flow is the vector field ``X = \\partial_t + \\varepsilon X_1`` with ``X_1 = f``, and
the generator of the near-identity transformation is
``W = \\sum_n \\varepsilon^{n-1} W_n / (n-1)!``. Deprit's triangle

```math
T_{k,j} = T_{k-1,j+1} + \\sum_m \\binom{j}{m} L_{W_{m+1}} T_{k-1,j-m} \\,, \\qquad T_{0,j} = X_j \\,,
```

with the Lie derivative ``L_W Z = DW \\cdot Z - DZ \\cdot W`` and
``L_W \\partial_t = \\partial_t W``, gives the transformed field
``\\sum_n \\varepsilon^n T_{n,0} / n!``. Only ``T_{1,n-1}`` contains ``W_n``, through
``\\partial_t W_n``, and it passes unchanged into every ``T_{k,n-k}``. Without it,
``T_{n,0}`` is the known part ``K_n``, and the homological equation
``\\partial_t W_n = g_n - K_n`` makes ``T_{n,0} = g_n`` autonomous.

The variables marked `reflected` change sign in the result, ``v_i \\to -v_i`` in the
averaged flow as in its time derivatives.

Every field is held by its Fourier coefficients in `t`, which are sparse Laurent
polynomials over the factors of the coefficients of `field`, with packed exponents.
Denominators, the frequencies and those of `field`, enter as negative powers, or as atoms
standing for their inverses if they are not monomials. The recursion thus only multiplies,
adds and differentiates polynomials; Symbolics reads `field` and writes the result.
"""
function lie_transform_average(
    field::Vector{Num},
    variables::Vector{Num},
    t::Num,
    order::Int;
    reflected::Vector{Bool}=fill(false, length(variables)),
)
    return first(
        lie_transform(
            field, variables, t, order, reflected, FourierComponent[], Int[], Int[]
        ),
    )
end

"""
$(TYPEDSIGNATURES)

The averaged flow of [`lie_transform_average`](@ref), and the natural variables in terms of
the averaged variables. Each natural variable is ``\\sum_r c_r u_{s_r}``, with ``c_r`` =
`carriers[r]` and ``s_r`` = `sources[r]`, over the read-outs ``r`` with `natural[r]` its
index, such as
``u \\cos\\omega t - v \\sin\\omega t``, in the variables ``u_j`` before the near-identity
transformation. These follow from the averaged ones by Deprit's triangle for the identity,
``u = \\sum_n F_{n,0} / n!`` with ``F_{0,0} = u``, ``F_{0,j} = 0`` and the Lie derivative
``L_W F = -DF \\cdot W`` of a function, as one [`FourierComponent`](@ref) per harmonic.
"""
function lie_transform(
    field::Vector{Num},
    variables::Vector{Num},
    t::Num,
    order::Int,
    reflected::Vector{Bool},
    carriers::Vector{FourierComponent},
    natural::Vector{Int},
    sources::Vector{Int},
)
    series = [fourier_series(component, t) for component in field]
    return lie_transform(
        series,
        variables,
        order,
        reflected,
        carriers,
        natural,
        sources,
        coefficient_type(series),
    )
end

"""
Describes how a field component is formed from pre-computed Fourier series in `raw_series`:
- `kind == 0`: direct (`raw_series[src1]`)
- `kind == 1`: `-raw_series[src1] * sin(ωt) / ω`
- `kind == 2`: `-raw_series[src1] * cos(ωt) / ω`
- `kind == 3`: `raw_series[src1] * cos(ωt) - raw_series[src2] * sin(ωt)`
- `kind == 4`: `raw_series[src1] * sin(ωt) + raw_series[src2] * cos(ωt)`
"""
struct FieldTransform
    kind::UInt8
    src1::Int
    src2::Int
    ω::Num
end

function _prepare_lie_inputs(
    series::Vector{Vector{FourierComponent}},
    variables::Vector{Num},
    order::Int,
    carriers::Vector{FourierComponent},
    ::Type{C},
    transforms::Vector{FieldTransform}=FieldTransform[],
) where {C}
    extra_freqs = FourierComponent[
        FourierComponent(tr.ω, Num(0), Num(0)) for tr in transforms if tr.kind != 0
    ]
    basis = FrequencyBasis(
        isempty(extra_freqs) ? [series; [carriers]] : [series; [carriers]; [extra_freqs]]
    )
    atoms = AtomTable(variables)
    # every atom is registered before the exponents are packed
    input = [
        Tuple{FrequencyKey,Vector{Tuple{SparseMonomial,C}},Vector{Tuple{SparseMonomial,C}}}[
            (
                frequency_key(basis, c.frequency),
                sparse_terms!(atoms, C, c.cosine),
                sparse_terms!(atoms, C, c.sine),
            ) for c in components
        ] for components in series
    ]
    carrier_input = Tuple{
            FrequencyKey,Vector{Tuple{SparseMonomial,C}},Vector{Tuple{SparseMonomial,C}}
        }[
        (
            frequency_key(basis, c.frequency),
            sparse_terms!(atoms, C, c.cosine),
            sparse_terms!(atoms, C, c.sine),
        ) for c in carriers
    ]
    tr_data = Tuple{FrequencyKey,Bool,C,SparseMonomial}[]
    keys = FrequencyKey[]
    if isempty(transforms)
        for components in input, (key, _, _) in components
            push!(keys, first(canonical(key)))
        end
    else
        sizehint!(tr_data, length(transforms))
        inv_cache = Dict{Num,Tuple{C,SparseMonomial}}()
        for tr in transforms
            if tr.kind == 0
                push!(tr_data, (zero_key(basis), false, one(C), SparseMonomial()))
                for (key, _, _) in input[tr.src1]
                    push!(keys, first(canonical(key)))
                end
            else
                ckey, flipped = canonical(frequency_key(basis, tr.ω))
                c_inv, m_inv = if tr.kind == 1 || tr.kind == 2
                    get!(inv_cache, tr.ω) do
                        return sparse_inverse!(atoms, C, tr.ω)
                    end
                else
                    (one(C), SparseMonomial())
                end
                push!(tr_data, (ckey, flipped, c_inv, m_inv))
                for (key, _, _) in input[tr.src1]
                    push!(keys, first(canonical(key + ckey)))
                    push!(keys, first(canonical(key - ckey)))
                end
                if tr.src2 > 0
                    for (key, _, _) in input[tr.src2]
                        push!(keys, first(canonical(key + ckey)))
                        push!(keys, first(canonical(key - ckey)))
                    end
                end
            end
        end
    end
    unique!(keys)
    sparse_inverses = if order > 1
        Dict{FrequencyKey,Tuple{C,SparseMonomial}}(
            key => sparse_inverse!(atoms, C, frequency(basis, key)) for
            key in reachable_frequencies(keys, order - 1) if !all(iszero, key)
        )
    else
        Dict{FrequencyKey,Tuple{C,SparseMonomial}}()
    end
    return basis, atoms, input, carrier_input, sparse_inverses, tr_data
end

function lie_transform(
    series::Vector{Vector{FourierComponent}},
    variables::Vector{Num},
    order::Int,
    reflected::Vector{Bool},
    carriers::Vector{FourierComponent},
    natural::Vector{Int},
    sources::Vector{Int},
    ::Type{C},
    transforms::Vector{FieldTransform}=FieldTransform[],
) where {C}
    basis, atoms, input, carrier_input, sparse_inverses, tr_data = _prepare_lie_inputs(
        series, variables, order, carriers, C, transforms
    )
    W = words_for(atoms)
    return if W == 4
        average_packed(
            Val(4),
            input,
            sparse_inverses,
            basis,
            atoms,
            order,
            reflected,
            carrier_input,
            natural,
            sources,
            transforms,
            tr_data,
        )
    else
        average_packed(
            Val(W),
            input,
            sparse_inverses,
            basis,
            atoms,
            order,
            reflected,
            carrier_input,
            natural,
            sources,
            transforms,
            tr_data,
        )
    end
end

"""
Variant of [`lie_transform`](@ref) that tracks first-order symbolic probes directly in
packed-polynomial arithmetic, pruning quadratic-and-higher probe monomials and returning
unprobed `(averaged, series, last_order)` together with exact `(probe, series_probes)`.
Returns `nothing` if a probe appears in a denominator (caller falls back to symbolic removal).
"""
function lie_transform_probed(
    field::Vector{Num},
    variables::Vector{Num},
    t::Num,
    order::Int,
    reflected::Vector{Bool},
    carriers::Vector{FourierComponent},
    natural::Vector{Int},
    sources::Vector{Int},
    probe_for_var::Vector{Union{Nothing,Num}},
    all_probes::Vector{Num},
)
    series = [fourier_series(component, t) for component in field]
    return lie_transform_probed(
        series,
        variables,
        order,
        reflected,
        carriers,
        natural,
        sources,
        probe_for_var,
        all_probes,
        coefficient_type(series),
    )
end

function lie_transform_probed(
    series::Vector{Vector{FourierComponent}},
    variables::Vector{Num},
    order::Int,
    reflected::Vector{Bool},
    carriers::Vector{FourierComponent},
    natural::Vector{Int},
    sources::Vector{Int},
    probe_for_var::Vector{Union{Nothing,Num}},
    all_probes::Vector{Num},
    ::Type{C},
    transforms::Vector{FieldTransform}=FieldTransform[],
) where {C}
    basis, atoms, input, carrier_input, sparse_inverses, tr_data = _prepare_lie_inputs(
        series, variables, order, carriers, C, transforms
    )
    # Check that no probe enters a compound denominator or negative exponent
    for denom in values(atoms.denominators)
        if any(ξ -> QuestBase.occurs_in(ξ, denom), all_probes)
            return nothing
        end
    end
    all_probe_atoms = Int[atoms.index[ξ] for ξ in all_probes if haskey(atoms.index, ξ)]
    if !isempty(all_probe_atoms)
        for (_, m) in values(sparse_inverses), (i, _) in m
            i in all_probe_atoms && return nothing
        end
        for (_, _, _, m) in tr_data, (i, _) in m
            i in all_probe_atoms && return nothing
        end
        for components in input, (_, cos_t, sin_t) in components
            for (m, _) in cos_t, (i, e) in m
                e < 0 && i in all_probe_atoms && return nothing
            end
            for (m, _) in sin_t, (i, e) in m
                e < 0 && i in all_probe_atoms && return nothing
            end
        end
    end
    probe_atom_for_var = Int[
        isnothing(ξ) ? 0 : get(atoms.index, ξ, 0) for ξ in probe_for_var
    ]
    W = words_for(atoms)
    return if W == 4
        average_packed_probed(
            Val(4),
            input,
            sparse_inverses,
            basis,
            atoms,
            order,
            reflected,
            carrier_input,
            natural,
            sources,
            probe_atom_for_var,
            all_probe_atoms,
            transforms,
            tr_data,
        )
    else
        average_packed_probed(
            Val(W),
            input,
            sparse_inverses,
            basis,
            atoms,
            order,
            reflected,
            carrier_input,
            natural,
            sources,
            probe_atom_for_var,
            all_probe_atoms,
            transforms,
            tr_data,
        )
    end
end

function _build_trig_carrier(
    ::Type{P},
    key::FrequencyKey,
    flipped::Bool,
    weight::C,
    factor::PackedMonomial{W},
    is_cos::Bool,
) where {C,W,P<:Polynomial{C,W}}
    s = Spectrum{P}()
    if is_cos
        p = P()
        p.terms[factor] = weight
        s.cosines[key] = p
    elseif !all(iszero, key)
        p = P()
        p.terms[factor] = flipped ? -weight : weight
        s.sines[key] = p
    end
    return s
end

function _deprit_recursion(
    ::Val{W},
    input::Vector{
        Vector{
            Tuple{
                FrequencyKey,Vector{Tuple{SparseMonomial,C}},Vector{Tuple{SparseMonomial,C}}
            },
        },
    },
    sparse_inverses::Dict{FrequencyKey,Tuple{C,SparseMonomial}},
    basis::FrequencyBasis,
    atoms::AtomTable,
    order::Int,
    reflected::Vector{Bool},
    carrier_input::Vector{
        Tuple{FrequencyKey,Vector{Tuple{SparseMonomial,C}},Vector{Tuple{SparseMonomial,C}}}
    },
    natural::Vector{Int},
    sources::Vector{Int},
    probe_mask::M,
    all_probe_atoms::Vector{Int},
    transforms::Vector{FieldTransform},
    tr_data::Vector{Tuple{FrequencyKey,Bool,C,SparseMonomial}},
) where {C,W,M<:Union{Nothing,NTuple{W,UInt64}}}
    P = Polynomial{C,W}
    variable_atoms = [variable_index(atoms, j) for j in eachindex(atoms.variables)]
    inverses = Dict{FrequencyKey,Tuple{C,PackedMonomial{W}}}(
        key => (c, pack(Val(W), m)) for (key, (c, m)) in sparse_inverses
    )
    function make_poly(terms::Vector{Tuple{SparseMonomial,C}})
        p = P()
        for (m, c) in terms
            pm = pack(Val(W), m)
            if probe_mask !== nothing && probe_degree(pm, all_probe_atoms) >= 2
                continue
            end
            add_term!(p, pm, c)
        end
        return p
    end
    raw_specs = map(input) do harmonics
        spectrum = Spectrum{P}()
        for (key, cosine, sine) in harmonics
            ckey, flipped = canonical(key)
            isempty(cosine) ||
                add!(coefficient!(spectrum.cosines, ckey), make_poly(cosine), one(C))
            if !isempty(sine) && !all(iszero, ckey)
                add!(
                    coefficient!(spectrum.sines, ckey),
                    make_poly(sine),
                    flipped ? -one(C) : one(C),
                )
            end
        end
        return spectrum
    end
    components = if isempty(transforms)
        raw_specs
    else
        id_mon = ntuple(_ -> BIAS_WORD, Val(W))
        out = Vector{Spectrum{P}}(undef, length(transforms))
        for (i, tr) in enumerate(transforms)
            if tr.kind == 0
                out[i] = raw_specs[tr.src1]
            elseif tr.kind == 1
                ckey, flipped, c_inv, m_inv = tr_data[i]
                car = _build_trig_carrier(
                    P, ckey, flipped, -c_inv, pack(Val(W), m_inv), false
                )
                out[i] = add_product!(
                    Spectrum{P}(), raw_specs[tr.src1], car, one(C), probe_mask
                )
            elseif tr.kind == 2
                ckey, flipped, c_inv, m_inv = tr_data[i]
                car = _build_trig_carrier(
                    P, ckey, flipped, -c_inv, pack(Val(W), m_inv), true
                )
                out[i] = add_product!(
                    Spectrum{P}(), raw_specs[tr.src1], car, one(C), probe_mask
                )
            elseif tr.kind == 3
                ckey, flipped, _, _ = tr_data[i]
                c_car = _build_trig_carrier(P, ckey, flipped, one(C), id_mon, true)
                s_car = _build_trig_carrier(P, ckey, flipped, -one(C), id_mon, false)
                s = Spectrum{P}()
                add_product!(s, raw_specs[tr.src1], c_car, one(C), probe_mask)
                add_product!(s, raw_specs[tr.src2], s_car, one(C), probe_mask)
                out[i] = s
            else
                ckey, flipped, _, _ = tr_data[i]
                s_car = _build_trig_carrier(P, ckey, flipped, one(C), id_mon, false)
                c_car = _build_trig_carrier(P, ckey, flipped, one(C), id_mon, true)
                s = Spectrum{P}()
                add_product!(s, raw_specs[tr.src1], s_car, one(C), probe_mask)
                add_product!(s, raw_specs[tr.src2], c_car, one(C), probe_mask)
                out[i] = s
            end
        end
        out
    end
    ncomp = length(components)
    first_order = SpectralField(components, variable_atoms, order > 1)
    empty_field = SpectralField([Spectrum{P}() for _ in 1:ncomp], variable_atoms, false)

    triangle = Dict{Tuple{Int,Int},SpectralField{P}}()
    for j in 1:order
        triangle[(0, j)] = j == 1 ? first_order : empty_field
    end
    generators = SpectralField{P}[]
    averages = Vector{P}[]
    zero = zero_key(basis)
    for n in 1:order
        if n == order
            if order == 1
                avg_n = P[
                    mean_value(component, basis) for component in first_order.components
                ]
            else
                avg_n = P[P() for _ in 1:ncomp]
                for k in 1:order
                    j = order - k
                    for m in 0:(j - (k == 1))
                        lower = triangle[(k - 1, j - m)]
                        is_zero(lower) && continue
                        add_lie_derivative_mean!(
                            avg_n,
                            C(binomial(j, m)),
                            generators[m + 1],
                            lower,
                            zero,
                            probe_mask,
                        )
                    end
                end
            end
            push!(averages, avg_n)
            break
        end
        for k in 1:n
            j = n - k
            entry = map(copy, triangle[(k - 1, j + 1)].components)
            for m in 0:(j - (k == 1))
                lower = triangle[(k - 1, j - m)]
                is_zero(lower) && continue
                add_lie_derivative!(
                    entry, C(binomial(j, m)), generators[m + 1], lower, probe_mask
                )
            end
            triangle[(k, j)] = SpectralField(entry, variable_atoms, false)
        end
        known = triangle[(n, 0)]
        avg_n = P[mean_value(component, basis) for component in known.components]
        push!(averages, avg_n)
        push!(generators, homological_generator(known, inverses, variable_atoms))
        for k in 1:(n - 1)
            entry = triangle[(k, n - k)].components
            for (spectrum, oscillating) in zip(entry, known.components)
                add_oscillations!(spectrum, oscillating, -one(C))
            end
            triangle[(k, n - k)] = SpectralField(entry, variable_atoms, true)
        end
        mean_entry = Spectrum{P}[
            let s = Spectrum{P}()
                isempty(avg_p) || (s.cosines[zero] = copy(avg_p))
                s
            end for avg_p in avg_n
        ]
        triangle[(n, 0)] = SpectralField(mean_entry, variable_atoms, true)
    end
    reflected_atoms = [variable_atoms[j] for j in eachindex(variable_atoms) if reflected[j]]
    isempty(natural) && return averages, reflected_atoms, Spectrum{P}[]

    identity = map(variable_atoms) do atom
        spectrum = Spectrum{P}()
        spectrum.cosines[zero] = P([(SparseMonomial([atom => 1]), one(C))])
        return spectrum
    end
    functions = Dict{Tuple{Int,Int},SpectralField{P}}(
        (0, 0) => SpectralField(identity, variable_atoms, order > 1)
    )
    empty_function = SpectralField([Spectrum{P}() for _ in 1:ncomp], variable_atoms, true)
    for j in 1:(order - 1)
        functions[(0, j)] = empty_function
    end
    for n in 1:(order - 2), k in 1:n
        j = n - k
        entry = map(copy, functions[(k - 1, j + 1)].components)
        for m in 0:j
            lower = functions[(k - 1, j - m)]
            is_zero(lower) && continue
            for i in eachindex(entry), l in eachindex(lower.components)
                add_product!(
                    entry[i],
                    lower.jacobian[i, l],
                    generators[m + 1].components[l],
                    -C(binomial(j, m)),
                    probe_mask,
                )
            end
        end
        functions[(k, j)] = SpectralField(entry, variable_atoms, true)
    end
    last_func = if order >= 2
        entry = [Spectrum{P}() for _ in 1:ncomp]
        for k in 1:(order - 1)
            j = (order - 1) - k
            for m in 0:j
                lower = functions[(k - 1, j - m)]
                is_zero(lower) && continue
                w = -C(binomial(j, m))
                for i in eachindex(entry), l in eachindex(lower.components)
                    add_product!(
                        entry[i],
                        lower.jacobian[i, l],
                        generators[m + 1].components[l],
                        w,
                        probe_mask,
                    )
                end
            end
        end
        foreach(prune!, entry)
        entry
    else
        Spectrum{P}[]
    end
    original = map(1:ncomp) do i
        spectrum = Spectrum{P}()
        for n in 0:(order - 1)
            comp = if n == order - 1 && order >= 2
                last_func[i]
            else
                functions[(n, 0)].components[i]
            end
            w = inv(C(factorial(n)))
            for (key, p) in comp.cosines
                add!(coefficient!(spectrum.cosines, key), p, w)
            end
            for (key, p) in comp.sines
                add!(coefficient!(spectrum.sines, key), p, w)
            end
        end
        prune!(spectrum)
        foreach(p -> reflect!(p, reflected_atoms), values(spectrum.cosines))
        foreach(p -> reflect!(p, reflected_atoms), values(spectrum.sines))
        return spectrum
    end

    naturals = [Spectrum{P}() for _ in 1:maximum(natural)]
    for (j, (key, cosine, sine)) in enumerate(carrier_input)
        carrier = Spectrum{P}()
        isempty(cosine) || (carrier.cosines[key] = make_poly(cosine))
        isempty(sine) || (carrier.sines[key] = make_poly(sine))
        add_product!(
            naturals[natural[j]], carrier, original[sources[j]], one(C), probe_mask
        )
    end
    return averages, reflected_atoms, naturals
end

function average_packed(
    ::Val{W},
    input::Vector{
        Vector{
            Tuple{
                FrequencyKey,Vector{Tuple{SparseMonomial,C}},Vector{Tuple{SparseMonomial,C}}
            },
        },
    },
    sparse_inverses::Dict{FrequencyKey,Tuple{C,SparseMonomial}},
    basis::FrequencyBasis,
    atoms::AtomTable,
    order::Int,
    reflected::Vector{Bool},
    carrier_input::Vector{
        Tuple{FrequencyKey,Vector{Tuple{SparseMonomial,C}},Vector{Tuple{SparseMonomial,C}}}
    },
    natural::Vector{Int},
    sources::Vector{Int},
    transforms::Vector{FieldTransform}=FieldTransform[],
    tr_data::Vector{Tuple{FrequencyKey,Bool,C,SparseMonomial}}=Tuple{
        FrequencyKey,Bool,C,SparseMonomial
    }[],
)::Tuple{Vector{Num},Vector{Vector{FourierComponent}},Vector{Num}} where {C,W}
    P = Polynomial{C,W}
    averages, reflected_atoms, naturals = _deprit_recursion(
        Val(W),
        input,
        sparse_inverses,
        basis,
        atoms,
        order,
        reflected,
        carrier_input,
        natural,
        sources,
        nothing,
        Int[],
        transforms,
        tr_data,
    )
    nrows = isempty(transforms) ? length(input) : length(transforms)
    averaged = Num[
        let acc = P()
            for n in 1:order
                add!(acc, averages[n][i], inv(C(factorial(n))) * (reflected[i] ? -1 : 1))
            end
            fraction(reflect!(acc, reflected_atoms), atoms)
        end for i in 1:nrows
    ]
    last_order = if order >= 2
        Num[
            let term = P()
                add!(
                    term,
                    averages[order][i],
                    inv(C(factorial(order))) * (reflected[i] ? -1 : 1),
                )
                fraction(reflect!(term, reflected_atoms), atoms)
            end for i in 1:nrows
        ]
    else
        Num[]
    end
    isempty(natural) && return averaged, Vector{FourierComponent}[], last_order

    components = map(naturals) do spectrum
        prune!(spectrum)
        frequencies = unique(
            [collect(keys(spectrum.cosines)); collect(keys(spectrum.sines))]
        )
        return FourierComponent[
            FourierComponent(
                frequency(basis, key),
                if haskey(spectrum.cosines, key)
                    fraction(spectrum.cosines[key], atoms)
                else
                    Num(0)
                end,
                haskey(spectrum.sines, key) ? fraction(spectrum.sines[key], atoms) : Num(0),
            ) for key in frequencies
        ]
    end
    return averaged, components, last_order
end

function _split_polynomial_probes(
    p::Polynomial{C,W},
    probe_mask::NTuple{W,UInt64},
    all_probe_atoms::Vector{Int},
    atom_to_col::Vector{Int},
    ncols::Int;
    negate_probe::Bool=false,
) where {C,W}
    P = Polynomial{C,W}
    p0 = P()
    sizehint!(p0.terms, length(p.terms))
    cols = Vector{Union{Nothing,P}}(nothing, ncols)
    for (m, c) in p.terms
        if !has_probe(m, probe_mask)
            p0.terms[m] = c
        else
            for atom in all_probe_atoms
                if exponent(m, atom) == 1
                    col = @inbounds atom_to_col[atom]
                    if col > 0
                        pc = @inbounds cols[col]
                        if pc === nothing
                            pc = P()
                            @inbounds cols[col] = pc
                        end
                        pc.terms[lowered(m, atom)] = negate_probe ? -c : c
                    end
                    break
                end
            end
        end
    end
    return p0, cols
end

function average_packed_probed(
    ::Val{W},
    input::Vector{
        Vector{
            Tuple{
                FrequencyKey,Vector{Tuple{SparseMonomial,C}},Vector{Tuple{SparseMonomial,C}}
            },
        },
    },
    sparse_inverses::Dict{FrequencyKey,Tuple{C,SparseMonomial}},
    basis::FrequencyBasis,
    atoms::AtomTable,
    order::Int,
    reflected::Vector{Bool},
    carrier_input::Vector{
        Tuple{FrequencyKey,Vector{Tuple{SparseMonomial,C}},Vector{Tuple{SparseMonomial,C}}}
    },
    natural::Vector{Int},
    sources::Vector{Int},
    probe_atom_for_var::Vector{Int},
    all_probe_atoms::Vector{Int},
    transforms::Vector{FieldTransform}=FieldTransform[],
    tr_data::Vector{Tuple{FrequencyKey,Bool,C,SparseMonomial}}=Tuple{
        FrequencyKey,Bool,C,SparseMonomial
    }[],
)::Tuple{
    Vector{Num},
    Vector{Vector{FourierComponent}},
    Vector{Num},
    Matrix{Num},
    Vector{Matrix{FourierComponent}},
} where {C,W}
    P = Polynomial{C,W}
    probe_mask = make_probe_mask(Val(W), all_probe_atoms)
    averages, reflected_atoms, naturals = _deprit_recursion(
        Val(W),
        input,
        sparse_inverses,
        basis,
        atoms,
        order,
        reflected,
        carrier_input,
        natural,
        sources,
        probe_mask,
        all_probe_atoms,
        transforms,
        tr_data,
    )
    ncols = length(probe_atom_for_var)
    atom_to_col = zeros(Int, length(atoms.expressions))
    for (col, atom) in enumerate(probe_atom_for_var)
        atom > 0 && (atom_to_col[atom] = col)
    end

    nrows = isempty(transforms) ? length(input) : length(transforms)
    averaged = Vector{Num}(undef, nrows)
    probe_matrix = fill(Num(0), nrows, ncols)
    for i in 1:nrows
        acc = P()
        for n in 1:order
            add!(acc, averages[n][i], inv(C(factorial(n))) * (reflected[i] ? -1 : 1))
        end
        reflect!(acc, reflected_atoms)
        p0, cols = _split_polynomial_probes(
            acc, probe_mask, all_probe_atoms, atom_to_col, ncols; negate_probe=true
        )
        averaged[i] = fraction(p0, atoms)
        for j in 1:ncols
            pc = @inbounds cols[j]
            pc === nothing || (probe_matrix[i, j] = fraction(pc, atoms))
        end
    end

    last_order = if order >= 2
        Num[
            let term = P()
                w = inv(C(factorial(order))) * (reflected[i] ? -1 : 1)
                for (m, c) in averages[order][i].terms
                    has_probe(m, probe_mask) && continue
                    add_term!(term, m, w * c)
                end
                fraction(reflect!(term, reflected_atoms), atoms)
            end for i in 1:nrows
        ]
    else
        Num[]
    end
    if isempty(natural)
        return averaged,
        Vector{FourierComponent}[], last_order, probe_matrix,
        Matrix{FourierComponent}[]
    end

    components = Vector{Vector{FourierComponent}}(undef, length(naturals))
    component_probes = Vector{Matrix{FourierComponent}}(undef, length(naturals))
    for (k, spectrum) in enumerate(naturals)
        prune!(spectrum)
        frequencies = unique(
            [collect(keys(spectrum.cosines)); collect(keys(spectrum.sines))]
        )
        nfreq = length(frequencies)
        comps = Vector{FourierComponent}(undef, nfreq)
        pmat = Matrix{FourierComponent}(undef, nfreq, ncols)
        for (fi, key) in enumerate(frequencies)
            freq = frequency(basis, key)
            if haskey(spectrum.cosines, key)
                c0, ccols = _split_polynomial_probes(
                    spectrum.cosines[key],
                    probe_mask,
                    all_probe_atoms,
                    atom_to_col,
                    ncols;
                    negate_probe=false,
                )
                c0_expr = fraction(c0, atoms)
            else
                ccols = nothing
                c0_expr = Num(0)
            end
            if haskey(spectrum.sines, key)
                s0, scols = _split_polynomial_probes(
                    spectrum.sines[key],
                    probe_mask,
                    all_probe_atoms,
                    atom_to_col,
                    ncols;
                    negate_probe=false,
                )
                s0_expr = fraction(s0, atoms)
            else
                scols = nothing
                s0_expr = Num(0)
            end
            comps[fi] = FourierComponent(freq, c0_expr, s0_expr)
            for j in 1:ncols
                pc = ccols === nothing ? nothing : @inbounds(ccols[j])
                ps = scols === nothing ? nothing : @inbounds(scols[j])
                c_p = pc === nothing ? Num(0) : fraction(pc, atoms)
                s_p = ps === nothing ? Num(0) : fraction(ps, atoms)
                pmat[fi, j] = FourierComponent(freq, c_p, s_p)
            end
        end
        components[k] = comps
        component_probes[k] = pmat
    end
    return averaged, components, last_order, probe_matrix, component_probes
end

"""
The type of the polynomial coefficients: exact rationals, unless `series` carries a
floating-point constant.
"""
function coefficient_type(
    series::Vector{Vector{FourierComponent}},
    transforms::Vector{FieldTransform}=FieldTransform[],
)
    exact = all(series) do components
        all(components) do c
            return constants_are_rational(c.cosine) && constants_are_rational(c.sine)
        end
    end
    if exact && !isempty(transforms)
        exact = all(tr -> tr.kind == 0 || constants_are_rational(tr.ω), transforms)
    end
    return exact ? Rational{Int} : Float64
end

function constants_are_rational(x::Num)
    return all(QuestBase.expanded_terms(unwrap(x))) do term
        all(term.factors) do factor
            return !SymbolicUtils.isconst(factor) ||
                   SymbolicUtils.unwrap_const(factor) isa Union{Integer,Rational}
        end
    end
end
