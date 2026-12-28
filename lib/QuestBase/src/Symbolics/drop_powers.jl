"""
$(SIGNATURES)
Remove terms of `expr` whose combined degree in `vars` is at least `deg`.

Accept raw `BasicSymbolic` expressions or `Num` wrappers, with a symbolic variable or
a vector of variables. Raw symbolic inputs stay raw; `Num` inputs return `Num`.
Vectors and equations are truncated componentwise.
`deg` must be nonnegative; degree zero removes every term.

# Example
```julia-repl
julia> @variables x,y;
julia>drop_powers((x+y)^2, x, 2)
y^2 + 2*x*y
julia>drop_powers((x+y)^2, [x,y], 2)
0
julia>drop_powers((x+y)^2 + (x+y)^3, [x,y], 3)
x^2 + y^2 + 2*x*y
```
"""
function drop_powers(expr::SymbolicNode, vars::AbstractVector, deg::Int)
    deg >= 0 || throw(ArgumentError("deg must be nonnegative"))
    all(var -> unwrap(var) isa BasicSymbolic, vars) ||
        throw(ArgumentError("vars must contain symbolic expressions"))
    iszero(deg) && return SYMBOLIC_ZERO
    raw_vars = Set{SymbolicNode}(unwrap(var) for var in vars)
    degree_bound(expr, raw_vars) < deg && return expr
    mdb = min_degree_bound(expr, raw_vars)
    mdb >= deg && return SYMBOLIC_ZERO
    dropped = Ref(false)
    kept = expanded_terms_below_degree_checked(expr, raw_vars, deg, dropped, mdb)
    dropped[] || return expr
    return expanded_expression(kept)
end

function distribute_below_degree(
    a::Vector{Tuple{ExpandedTerm,Int}},
    b::Vector{Tuple{ExpandedTerm,Int}},
    deg::Int,
    dropped::Base.RefValue{Bool},
)
    products = Tuple{ExpandedTerm,Int}[]
    sizehint!(products, length(a) * length(b))
    @inbounds for (xa, da) in a, (xb, db) in b
        d = da + db
        if d >= deg
            dropped[] = true
        else
            push!(products, (xa * xb, d))
        end
    end
    return products
end

function power_terms_below_degree(
    base::SymbolicNode,
    @nospecialize(exponent),
    vars::Set{SymbolicNode},
    deg::Int,
    dropped::Base.RefValue{Bool},
)
    is_one_value(exponent) &&
        return expanded_monotone_below_degree(base, vars, deg, dropped)
    is_distributed_power(exponent) || begin
        t = ExpandedTerm(base^constant_node(exponent))
        d_rat, _ = monomial_degree(t.factors, vars)
        d = Int(d_rat)
        if d >= deg
            dropped[] = true
            return Tuple{ExpandedTerm,Int}[]
        end
        return Tuple{ExpandedTerm,Int}[(t, d)]
    end
    n = exponent_repetitions(exponent)
    terms = expanded_monotone_below_degree(base, vars, deg, dropped)
    isempty(terms) && return terms
    if length(terms) == 1
        term, d1 = only(terms)
        dn = d1 * n
        if dn >= deg
            dropped[] = true
            return Tuple{ExpandedTerm,Int}[]
        end
        isequal(term.denominator, SYMBOLIC_ONE) ||
            return Tuple{ExpandedTerm,Int}[(ExpandedTerm(base^constant_node(exponent)), dn)]
        return Tuple{ExpandedTerm,Int}[(
            ExpandedTerm(repeat(term.factors, n), SYMBOLIC_ONE), dn
        )]
    end
    min_d = minimum(last, terms)
    if min_d * n >= deg
        dropped[] = true
        return Tuple{ExpandedTerm,Int}[]
    end
    powers = terms
    for _ in 2:n
        powers = distribute_below_degree(powers, terms, deg, dropped)
        isempty(powers) && return powers
    end
    return powers
end

function expanded_monotone_below_degree(
    x::SymbolicNode, vars::Set{SymbolicNode}, deg::Int, dropped::Base.RefValue{Bool}
)::Vector{Tuple{ExpandedTerm,Int}}
    return @match x begin
        BSImpl.AddMul(; coeff, dict, variant) => if variant === AddMulVariant.ADD
            terms = Tuple{ExpandedTerm,Int}[]
            is_zero_value(coeff) ||
                push!(terms, (ExpandedTerm(constant_node(coeff)), 0))
            for (summand, weight) in dict
                sub = expanded_monotone_below_degree(summand, vars, deg, dropped)
                if is_one_value(weight)
                    append!(terms, sub)
                else
                    factor = constant_node(weight)
                    for (t, d) in sub
                        push!(
                            terms,
                            (
                                ExpandedTerm(push!(copy(t.factors), factor), t.denominator),
                                d,
                            ),
                        )
                    end
                end
            end
            terms
        else
            terms = Tuple{ExpandedTerm,Int}[(ExpandedTerm(SymbolicNode[], SYMBOLIC_ONE), 0)]
            if !is_one_value(coeff)
                c_term = Tuple{ExpandedTerm,Int}[(ExpandedTerm(constant_node(coeff)), 0)]
                terms = distribute_below_degree(terms, c_term, deg, dropped)
            end
            for (base, exponent) in dict
                terms = distribute_below_degree(
                    terms,
                    power_terms_below_degree(base, exponent, vars, deg, dropped),
                    deg,
                    dropped,
                )
                isempty(terms) && return terms
            end
            terms
        end
        BSImpl.Div(; num, den) => begin
            denominator = expanded_expression(expanded_terms(den))
            Tuple{ExpandedTerm,Int}[
                (
                    ExpandedTerm(
                        t.factors, denominator_product(t.denominator, denominator)
                    ),
                    d,
                ) for (t, d) in expanded_monotone_below_degree(num, vars, deg, dropped)
            ]
        end
        BSImpl.Term(; f, args) && if f === (^) && isconst(args[2])
        end => power_terms_below_degree(args[1], unwrap_const(args[2]), vars, deg, dropped)
        _ => begin
            d = x in vars ? 1 : 0
            if d >= deg
                dropped[] = true
                Tuple{ExpandedTerm,Int}[]
            else
                Tuple{ExpandedTerm,Int}[(ExpandedTerm(x), d)]
            end
        end
    end
end

function expanded_terms_below_degree(
    expr::SymbolicNode, vars::Set{SymbolicNode}, deg::Int, dropped::Base.RefValue{Bool}
)::Vector{ExpandedTerm}
    degree_bound(expr, vars) < deg && return expanded_terms(expr)
    mdb = min_degree_bound(expr, vars)
    if mdb >= deg
        dropped[] = true
        return ExpandedTerm[]
    end
    return expanded_terms_below_degree_checked(expr, vars, deg, dropped, mdb)
end

function expanded_terms_below_degree_checked(
    expr::SymbolicNode,
    vars::Set{SymbolicNode},
    deg::Int,
    dropped::Base.RefValue{Bool},
    mdb::Rational{Int},
)::Vector{ExpandedTerm}
    @match expr begin
        BSImpl.AddMul(; coeff, dict, variant) && if variant === AddMulVariant.ADD
        end => begin
            terms = ExpandedTerm[]
            is_zero_value(coeff) || push!(terms, ExpandedTerm(constant_node(coeff)))
            for (summand, weight) in dict
                sub = expanded_terms_below_degree(summand, vars, deg, dropped)
                append_weighted!(terms, sub, weight)
            end
            return terms
        end
        _ => nothing
    end
    if mdb >= 0
        pairs = expanded_monotone_below_degree(expr, vars, deg, dropped)
        return ExpandedTerm[t for (t, _) in pairs]
    end
    all_terms = expanded_terms(expr)
    kept = ExpandedTerm[]
    sizehint!(kept, length(all_terms))
    for term in all_terms
        if is_dropped(term, vars, deg)
            dropped[] = true
        else
            push!(kept, term)
        end
    end
    return kept
end

"""
Whether the expanded `term` has combined degree at least `deg` in `vars`. A fraction's
degree is that of its numerator less that of its denominator. A term holding a power of a
variable that is not a number has no degree and is kept.
"""
function is_dropped(term::ExpandedTerm, vars::Set{SymbolicNode}, deg::Int)
    num_degree, num_determined = monomial_degree(term.factors, vars)
    num_determined || return false
    if isequal(term.denominator, SYMBOLIC_ONE)
        return isinteger(num_degree) && num_degree >= deg
    end
    den_degree, den_determined = monomial_degree(factors_of(term.denominator), vars)
    degree = num_degree - den_degree
    return den_determined && isinteger(degree) && degree >= deg
end

"""
A guaranteed lower bound on the degree in `vars` of every term of `expanded_terms(x)`, or
`-1//0` whenever any term may have a negative, fractional, or undetermined degree.
"""
function min_degree_bound(x::SymbolicNode, vars::Set{SymbolicNode})::Rational{Int}
    x in vars && return 1//1
    return @match x begin
        BSImpl.AddMul(; coeff, dict, variant) => if variant === AddMulVariant.ADD
            bound = is_zero_value(coeff) ? 1//0 : 0//1
            for summand in keys(dict)
                b = min_degree_bound(summand, vars)
                b < bound && (bound = b)
                bound == -1//0 && return -1//0
            end
            bound == 1//0 ? 0//1 : bound
        else
            bound = 0//1
            for (base, exponent) in dict
                b = power_min_degree_bound(base, exponent, vars)
                b == -1//0 && return -1//0
                bound += b
            end
            bound
        end
        BSImpl.Div(; num, den) =>
            contains_variable(den, vars) ? -1//0 : min_degree_bound(num, vars)
        BSImpl.Term(; f, args) && if f === (^)
        end => if isconst(args[2])
            power_min_degree_bound(args[1], unwrap_const(args[2]), vars)
        else
            args[1] in vars ? -1//0 : 0//1
        end
        _ => 0//1
    end
end

function power_min_degree_bound(
    base::SymbolicNode, @nospecialize(exponent), vars::Set{SymbolicNode}
)::Rational{Int}
    if base in vars
        e = to_rational_int(exponent)
        return isinteger(e) ? e : -1//0
    end
    if is_positive_integer_power(exponent)
        b = min_degree_bound(base, vars)
        return b == -1//0 ? -1//0 : to_rational_int(exponent) * b
    end
    return contains_variable(base, vars) ? -1//0 : 0//1
end

"""
The combined degree in `vars` of `factors`, and whether every power of a variable among
them is a number. A factor that is not a power of a variable, such as `sin(x)` or a sum,
has degree zero.
"""
function monomial_degree(factors, vars::Set{SymbolicNode})
    degree = 0//1
    for factor in factors
        base, exponent = base_exponent(factor)
        base in vars || continue
        isconst(exponent) || return degree, false
        degree += to_rational_int(unwrap_const(exponent))
    end
    return degree, true
end

"""
An upper bound on the degree in `vars` of every term of `expanded_terms(x)`, read off the
structure of `x` without expanding it. A fraction whose denominator holds a variable has no
bound, `1//0`.
"""
function degree_bound(x::SymbolicNode, vars::Set{SymbolicNode})
    x in vars && return 1//1
    return @match x begin
        BSImpl.AddMul(; dict, variant) => if variant === AddMulVariant.ADD
            maximum(summand -> degree_bound(summand, vars), keys(dict); init=0//1)
        else
            bound = 0//1
            for (base, exponent) in dict
                bound += power_degree_bound(base, exponent, vars)
            end
            bound
        end
        BSImpl.Div(; num, den) =>
            contains_variable(den, vars) ? 1//0 : degree_bound(num, vars)
        BSImpl.Term(; f, args) && if f === (^) && isconst(args[2])
        end => power_degree_bound(args[1], unwrap_const(args[2]), vars)
        _ => 0//1
    end
end

"""
An upper bound on the degree in `vars` of the terms of `base^exponent`. A power of a
variable has the degree of its exponent and a negative one is a denominator, of degree at
most zero. Expansion distributes only positive integer powers, so any other power of an
expression is a single factor that is not a variable.
"""
function power_degree_bound(
    base::SymbolicNode, @nospecialize(exponent), vars::Set{SymbolicNode}
)
    base in vars && return max(to_rational_int(exponent), 0//1)
    is_positive_integer_power(exponent) || return 0//1
    return to_rational_int(exponent) * degree_bound(base, vars)
end

function drop_powers(expr::Num, vars::AbstractVector, deg::Int)
    return Num(drop_powers(unwrap(expr), vars, deg))
end
drop_powers(expr::Real, vars::AbstractVector, deg::Int) = drop_powers(Num(expr), vars, deg)
function drop_powers(expr::AbstractVector, vars::AbstractVector, deg::Int)
    return [drop_powers(term, vars, deg) for term in expr]
end
function drop_powers(eq::Equation, vars::AbstractVector, deg::Int)
    return Equation(drop_powers(eq.lhs, vars, deg), drop_powers(eq.rhs, vars, deg))
end
drop_powers(expr, var::Union{Num,BasicSymbolic}, deg::Int) = drop_powers(expr, [var], deg)

"Return the highest power of `y` occurring in the term `x`."
function max_power(x::Num, y::Num)
    return maximum(term -> power_of(term, y), get_all_terms(x))
end

max_power(x::Vector{Num}, y::Num) = maximum(term -> max_power(term, y), x)
max_power(x::Complex{Num}, y::Num) = max(max_power(x.re, y), max_power(x.im, y))
max_power(x::SymbolicNode, y::SymbolicNode) = max_power(Num(x), Num(y))

"Return the power of the symbol `y` in the term `x`."
function power_of(x::Num, y::Num)
    issym(unwrap(y)) || throw(ArgumentError("The power of $y is ambiguous."))
    return power_of(unwrap(x), unwrap(y))
end

function power_of(x::SymbolicNode, y::SymbolicNode)
    issym(y) || return 0//1
    base, exponent = base_exponent(x)
    isequal(base, y) || return 0//1
    isconst(exponent) || throw(ArgumentError("The power of $y in $x is not a number."))
    return to_rational_int(unwrap_const(exponent))
end
