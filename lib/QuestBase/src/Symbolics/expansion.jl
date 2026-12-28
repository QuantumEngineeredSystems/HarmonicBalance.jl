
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
            is_zero_value(coeff) || push!(terms, ExpandedTerm(constant_node(coeff)))
            for (summand, weight) in dict
                append_weighted!(terms, expanded_terms(summand), weight)
            end
            terms
        else
            terms = [ExpandedTerm(SymbolicNode[], SYMBOLIC_ONE)]
            is_one_value(coeff) ||
                (terms = distribute(terms, [ExpandedTerm(constant_node(coeff))]))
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
    if is_one_value(weight)
        append!(destination, terms)
    else
        factor = constant_node(weight)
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
    is_one_value(exponent) && return expanded_terms(base)
    if is_inverse_power(exponent)
        n = exponent_repetitions(exponent)
        denominator = expanded_expression(power_terms(base, n))
        return [ExpandedTerm(SymbolicNode[], denominator)]
    end
    is_distributed_power(exponent) || return [ExpandedTerm(base^constant_node(exponent))]
    n = exponent_repetitions(exponent)
    terms = expanded_terms(base)
    if length(terms) == 1
        term = only(terms)
        isequal(term.denominator, SYMBOLIC_ONE) ||
            return [ExpandedTerm(base^constant_node(exponent))]
        return [ExpandedTerm(repeat(term.factors, n), SYMBOLIC_ONE)]
    end
    powers = terms
    for _ in 2:n
        powers = distribute(powers, terms)
    end
    return powers
end

function try_exact_rational(x::SymbolicNode)::Tuple{Bool,Rational{Int}}
    v = unwrap_const(x)
    v isa Int && return (true, Rational{Int}(v))
    v isa Rational{Int} && return (true, v)
    v isa Bool && return (true, Rational{Int}(v))
    return (false, 0//1)
end

function plain_factors_monomial(factors::Vector{SymbolicNode}, n_plain::Int)::SymbolicNode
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
        powers[f] = (get(powers, f, 0)::Int) + 1
    end
    return SymbolicUtils.Mul{NUM_VARTYPE}(1, powers; type=Real)
end

@noinline function expanded_expression_fallback(terms::Vector{ExpandedTerm})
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
                return expanded_expression_fallback(terms)
            coeff = 1//1
            n_plain = 0
            for f in term.factors
                if isconst(f)
                    ok, r = try_exact_rational(f)
                    ok || return expanded_expression_fallback(terms)
                    coeff *= r
                elseif is_plain_atom(f)
                    n_plain += 1
                else
                    return expanded_expression_fallback(terms)
                end
            end
            iszero(coeff) && continue
            if n_plain == 0
                constant += coeff
            else
                mon = plain_factors_monomial(term.factors, n_plain)
                n += 1
                ks[n] = mon
                kh[n] = hash(mon)::UInt
                vs[n] = number_value(coeff)
            end
        end
        return build_merged_add!(Rational{Int}, constant, kh, ks, vs, n)
    catch e
        e isa OverflowError || rethrow()
        return expanded_expression_fallback(terms)
    end
end
