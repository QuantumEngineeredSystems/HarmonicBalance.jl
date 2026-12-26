
"""
One term `Π factors / denominator` of an expanded expression. No factor is a sum or a
fraction; a numeric constant may appear among the factors more than once.
"""
struct ExpandedTerm
    factors::Vector{SymbolicNode}
    denominator::SymbolicNode
end

ExpandedTerm(factor::SymbolicNode) = ExpandedTerm(SymbolicNode[factor], SYMBOLIC_ONE)

"The product of two denominators, either of which may be one."
function denominator_product(a::SymbolicNode, b::SymbolicNode)
    isequal(a, SYMBOLIC_ONE) && return b
    isequal(b, SYMBOLIC_ONE) && return a
    return mul_worker(NUM_VARTYPE, SymbolicNode[a, b])
end

function Base.:*(a::ExpandedTerm, b::ExpandedTerm)
    return ExpandedTerm(
        vcat(a.factors, b.factors), denominator_product(a.denominator, b.denominator)
    )
end

"Every product of a term of `a` with a term of `b`."
function distribute(a::Vector{ExpandedTerm}, b::Vector{ExpandedTerm})
    products = Vector{ExpandedTerm}(undef, length(a) * length(b))
    k = 0
    for x in a, y in b
        products[k += 1] = x * y
    end
    return products
end

"""
    expanded_terms(x)

The terms of `x` with every product and positive integer power of a sum distributed, and
every fraction split over the terms of its numerator. Denominators are expanded on their
own and kept whole. Arguments of function calls are left as they stand.

Sums and products are read from their coefficient dictionaries rather than through
`arguments`, which would build a node for every summand and power. A positive integer power
of an atom enters as that many copies of the atom.
"""
function expanded_terms(x::SymbolicNode)
    return @match x begin
        BSImpl.AddMul(; coeff, dict, variant) => if variant === AddMulVariant.ADD
            terms = ExpandedTerm[]
            _iszero_val(coeff) || push!(terms, ExpandedTerm(_constant_node(coeff)))
            for (summand, weight) in dict
                append_weighted!(terms, expanded_terms(summand), weight)
            end
            terms
        else
            terms = [ExpandedTerm(SymbolicNode[], SYMBOLIC_ONE)]
            _isone_val(coeff) ||
                (terms = distribute(terms, [ExpandedTerm(_constant_node(coeff))]))
            for (base, exponent) in dict
                terms = distribute(terms, power_terms(base, exponent))
            end
            terms
        end
        BSImpl.Div(; num, den) => begin
            denominator = expanded_expression(expanded_terms(den))
            ExpandedTerm[
                ExpandedTerm(
                    term.factors, denominator_product(term.denominator, denominator)
                ) for term in expanded_terms(num)
            ]
        end
        BSImpl.Term(; f, args) && if f === (^) && isconst(args[2])
        end => power_terms(args[1], unwrap_const(args[2]))
        _ => [ExpandedTerm(x)]
    end
end

"Append `terms`, each multiplied by the numeric `weight`, onto `destination`."
function append_weighted!(
    destination::Vector{ExpandedTerm}, terms::Vector{ExpandedTerm}, @nospecialize(weight)
)
    if _isone_val(weight)
        append!(destination, terms)
    else
        factor = _constant_node(weight)
        for term in terms
            push!(
                destination,
                ExpandedTerm(push!(copy(term.factors), factor), term.denominator),
            )
        end
    end
    return destination
end

"The expanded terms of `base^exponent` for a numeric `exponent`."
function power_terms(base::SymbolicNode, @nospecialize(exponent))
    _isone_val(exponent) && return expanded_terms(base)
    if _is_inverse_power(exponent)
        n = _repetitions(exponent)
        denominator = expanded_expression(power_terms(base, n))
        return [ExpandedTerm(SymbolicNode[], denominator)]
    end
    _is_distributed_power(exponent) || return [ExpandedTerm(base^_constant_node(exponent))]
    n = _repetitions(exponent)
    terms = expanded_terms(base)
    if length(terms) == 1
        term = only(terms)
        isequal(term.denominator, SYMBOLIC_ONE) ||
            return [ExpandedTerm(base^_constant_node(exponent))]
        return [ExpandedTerm(repeat(term.factors, n), SYMBOLIC_ONE)]
    end
    powers = terms
    for _ in 2:n
        powers = distribute(powers, terms)
    end
    return powers
end

function _expanded_const_rational(x::SymbolicNode)::Tuple{Bool,Rational{Int}}
    v = unwrap_const(x)
    v isa Int && return (true, Rational{Int}(v))
    v isa Rational{Int} && return (true, v)
    v isa Bool && return (true, Rational{Int}(v))
    return (false, 0//1)
end

@inline function _as_rational_int(@nospecialize(v))::Rational{Int}
    v isa Int && return Rational{Int}(v)
    return v::Rational{Int}
end

function _plain_factors_monomial(factors::Vector{SymbolicNode}, n_plain::Int)::SymbolicNode
    n_plain == 0 && return SYMBOLIC_ONE
    if n_plain == 1
        @inbounds for f in factors
            isconst(f) || return f
        end
    end
    powers = SymbolicUtils.ACDict{NUM_VARTYPE}()
    sizehint!(powers, n_plain)
    @inbounds for f in factors
        isconst(f) && continue
        prev = get(powers, f, nothing)
        powers[f] = prev === nothing ? 1 : (prev::Int + 1)
    end
    return SymbolicUtils.Mul{NUM_VARTYPE}(1, powers; type=Real)
end

@noinline function _expanded_expression_fallback(terms::Vector{ExpandedTerm})
    return polynomial(SymbolicNode[term_expression(term) for term in terms])
end

"The term as an expression."
function term_expression(term::ExpandedTerm)
    numerator = monomial(term.factors)
    isequal(term.denominator, SYMBOLIC_ONE) && return numerator
    return numerator / term.denominator
end

"The sum of `terms` as an expression, with like terms combined."
function expanded_expression(terms::Vector{ExpandedTerm})
    isempty(terms) && return SYMBOLIC_ZERO
    nt = length(terms)
    constant = 0//1
    kh = Vector{UInt}(undef, nt)
    ks = Vector{SymbolicNode}(undef, nt)
    vs = Vector{Number}(undef, nt)
    n = 0
    try
        @inbounds for term in terms
            isequal(term.denominator, SYMBOLIC_ONE) ||
                return _expanded_expression_fallback(terms)
            coeff = 1//1
            n_plain = 0
            for f in term.factors
                if isconst(f)
                    ok, r = _expanded_const_rational(f)
                    ok || return _expanded_expression_fallback(terms)
                    coeff *= r
                elseif is_plain_atom(f)
                    n_plain += 1
                else
                    return _expanded_expression_fallback(terms)
                end
            end
            iszero(coeff) && continue
            if n_plain == 0
                constant += coeff
            else
                mon = _plain_factors_monomial(term.factors, n_plain)
                n += 1
                ks[n] = mon
                kh[n] = hash(mon)::UInt
                vs[n] = number_value(coeff)
            end
        end
        n == 0 && return _constant_node(number_value(constant))
        if n < nt
            resize!(kh, n)
            resize!(ks, n)
            resize!(vs, n)
        end
        if n > 1
            _sort_vecdict_arrays!(kh, ks, vs)
            has_hash_tie = false
            @inbounds for i in 2:n
                if kh[i] == kh[i - 1]
                    has_hash_tie = true
                    break
                end
            end
            if has_hash_tie
                out = 0
                i = 1
                @inbounds while i <= n
                    h = kh[i]
                    j = i + 1
                    while j <= n && kh[j] == h
                        j += 1
                    end
                    if j - i == 1
                        out += 1
                        if out != i
                            kh[out] = h
                            ks[out] = ks[i]
                            vs[out] = vs[i]
                        end
                    else
                        run_start = out + 1
                        for ii in i:(j - 1)
                            ki = ks[ii]
                            vi = _as_rational_int(vs[ii])
                            merged = false
                            for jj in run_start:out
                                if isequal(ks[jj], ki)
                                    vs[jj] = number_value(_as_rational_int(vs[jj]) + vi)
                                    merged = true
                                    break
                                end
                            end
                            if !merged
                                out += 1
                                kh[out] = h
                                ks[out] = ki
                                vs[out] = vs[ii]
                            end
                        end
                    end
                    i = j
                end
                kept = 0
                @inbounds for idx in 1:out
                    if !_iszero_val(vs[idx])
                        kept += 1
                        if kept != idx
                            kh[kept] = kh[idx]
                            ks[kept] = ks[idx]
                            vs[kept] = vs[idx]
                        end
                    end
                end
                kept == 0 && return _constant_node(number_value(constant))
                if kept != n
                    resize!(kh, kept)
                    resize!(ks, kept)
                    resize!(vs, kept)
                end
            end
        end
    catch e
        e isa OverflowError || rethrow()
        return _expanded_expression_fallback(terms)
    end
    return SymbolicUtils.Add{NUM_VARTYPE}(
        number_value(constant), SymbolicUtils.ACDict{NUM_VARTYPE}(kh, ks, vs); type=Real
    )
end
