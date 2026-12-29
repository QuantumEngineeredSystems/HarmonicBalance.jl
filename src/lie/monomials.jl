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
        term = isone(k) ? a : (k == -1 ? -a : QuestBase.number_value(k) * a)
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
function canonicalize!(key::FrequencyKey)::Bool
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
        push!(table.plain_atom, QuestBase.is_plain_atom(u))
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
    return sort!(Pair{Int,Int}[i => e for (i, e) in powers if !iszero(e)]; by=first)
end

function add_sparse_power!(m::SparseMonomial, atom::Int, delta::Int)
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
                add_sparse_power!(powers, i, 1)
            end
        end
        if SymbolicUtils.isconst(term.denominator)
            coefficient /= QuestBase.with_const(C, term.denominator)
        else
            inverse, inverted = sparse_inverse!(atoms, C, Num(term.denominator))
            coefficient *= inverse
            for (i, e) in inverted
                add_sparse_power!(powers, i, e)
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

packed_slot(atom::Int) = (div(atom - 1, 4) + 1, 16 * mod(atom - 1, 4))

function pack(::Val{W}, m::SparseMonomial) where {W}
    words = ntuple(_ -> BIAS_WORD, Val(W))
    for (i, e) in m
        word, shift = packed_slot(i)
        delta = reinterpret(UInt64, Int64(e)) << shift
        words = Base.setindex(words, words[word] + delta, word)
    end
    return words
end

function exponent(m::PackedMonomial, atom::Int)
    word, shift = packed_slot(atom)
    return Int((m[word] >> shift) & 0xffff) - Int(SLOT_BIAS)
end

function unpack(m::PackedMonomial{W}, natoms::Int) where {W}
    res = SparseMonomial()
    for i in 1:natoms
        e = exponent(m, i)
        iszero(e) || push!(res, i => e)
    end
    return res
end

function monomial_product(a::PackedMonomial{W}, b::PackedMonomial{W}) where {W}
    product = ntuple(k -> a[k] + b[k] - BIAS_WORD, Val(W))
    any(word -> !iszero(word & OVERFLOW_MASK), product) &&
        throw(OverflowError("A power in the averaged flow exceeds the packed range."))
    return product
end

"`m` with the power of `atom` lowered by one."
function lowered(m::PackedMonomial{W}, atom::Int) where {W}
    word, shift = packed_slot(atom)
    return Base.setindex(m, m[word] - (UInt64(1) << shift), word)
end

function make_probe_mask(::Val{W}, probe_atoms::Vector{Int}) where {W}
    mask = ntuple(_ -> UInt64(0), Val(W))
    for atom in probe_atoms
        word, shift = packed_slot(atom)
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

abstract type ProbeFilter end

struct NoProbeFilter <: ProbeFilter end

struct LinearProbeFilter{W} <: ProbeFilter
    mask::NTuple{W,UInt64}
    atoms::Vector{Int}
end

function LinearProbeFilter(::Val{W}, probe_atoms::Vector{Int}) where {W}
    return LinearProbeFilter{W}(make_probe_mask(Val(W), probe_atoms), probe_atoms)
end

is_probed(::PackedMonomial, ::NoProbeFilter) = false
function is_probed(m::PackedMonomial{W}, filter::LinearProbeFilter{W}) where {W}
    return has_probe(m, filter.mask)
end

exceeds_probe_order(::PackedMonomial, ::NoProbeFilter) = false
function exceeds_probe_order(m::PackedMonomial{W}, filter::LinearProbeFilter{W}) where {W}
    has_probe(m, filter.mask) || return false
    deg = 0
    for atom in filter.atoms
        deg += exponent(m, atom)
        deg >= 2 && return true
    end
    return false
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
    p::Polynomial{C,W},
    a::Polynomial{C,W},
    b::Polynomial{C,W},
    weight::C,
    ::NoProbeFilter=NoProbeFilter(),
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
    probe_filter::LinearProbeFilter{W},
) where {C,W}
    probe_mask = probe_filter.mask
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

function add_derivative_entry!(
    target::Dict{FrequencyKey,Polynomial{C,W}},
    key::FrequencyKey,
    p::Polynomial{C,W},
    atom::Int,
) where {C,W}
    isempty(p.terms) && return target
    n_nz = 0
    for m in keys(p.terms)
        iszero(exponent(m, atom)) || (n_nz += 1)
    end
    n_nz == 0 && return target
    result = Polynomial{C,W}()
    sizehint!(result.terms, n_nz)
    for (m, c) in p.terms
        power = exponent(m, atom)
        iszero(power) || (result.terms[lowered(m, atom)] = c * power)
    end
    target[key] = result
    return target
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
    isempty(reflected) && return p
    for (m, c) in p.terms
        isodd(sum(i -> exponent(m, i), reflected; init=0)) && (p.terms[m] = -c)
    end
    return p
end
