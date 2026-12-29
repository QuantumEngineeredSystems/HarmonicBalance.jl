"The vartype every expression here is built on, for callers with no `BasicSymbolic` to read it off."
const NUM_VARTYPE = vartype(fieldtype(Num, 1))

"The concrete expression node every real-valued `Num` wraps."
const SymbolicNode = BasicSymbolic{NUM_VARTYPE}
const SymbolicArguments = SymbolicUtils.ROArgsT{NUM_VARTYPE}
const SYMBOLIC_ONE = Const{NUM_VARTYPE}(1)
const SYMBOLIC_ZERO = Const{NUM_VARTYPE}(0)
const SYMBOLIC_TWO = Const{NUM_VARTYPE}(2)

"`x` as `base^exponent`, with exponent one for anything that is not a power."
function base_exponent(x::SymbolicNode)
    return @match x begin
        BSImpl.Term(; f, args) && if f === (^)
        end => (args[1], args[2])
        _ => (x, SYMBOLIC_ONE)
    end
end

"`x` as `numerator / denominator`, with denominator one for anything that is not a fraction."
function numerator_denominator(x::SymbolicNode)
    return @match x begin
        BSImpl.Div(; num, den) => (num, den)
        _ => (x, SYMBOLIC_ONE)
    end
end

"Return true if `x` is a call to `cos` or `sin`."
function is_trig_call(x::SymbolicNode)
    return @match x begin
        BSImpl.Term(; f) => f === cos || f === sin
        _ => false
    end
end

apply_termwise(f, x::Num) = Num(apply_termwise(f, unwrap(x)))

function expand_fraction(x::SymbolicNode)
    return @match x begin
        BSImpl.AddMul(;) => apply_termwise(expand_fraction, x)
        BSImpl.Div(; num, den) => begin
            expanded = SymbolicUtils.expand(num)
            isadd(expanded) || return x
            add_worker(
                NUM_VARTYPE,
                SymbolicNode[expand_fraction(arg / den) for arg in arguments(expanded)],
            )
        end
        _ => x
    end
end
expand_fraction(x::Num) = Num(expand_fraction(unwrap(x)))

"""
    with_number(f, value)

`f` applied to the number `value` with its concrete type. SymbolicUtils stores constants and
the coefficients of sums and products untyped; splitting them over the literal types here
keeps every reader inferable.
"""
function with_number(f::F, @nospecialize(value)) where {F}
    return @match value begin
        number::Int => f(number)
        number::Float64 => f(number)
        number::Rational{Int} => f(number)
        number::BigInt => f(number)
        number::Rational{BigInt} => f(number)
        number::BigFloat => f(number)
        number::Float32 => f(number)
        number::Bool => f(number)
        number::Complex{Int} => f(number)
        number::ComplexF64 => f(number)
        number::Complex{Bool} => f(number)
        number::Complex{Rational{Int}} => f(number)
        number::Irrational{:π} => f(number)
        number::Irrational{:ℯ} => f(number)
        number::Irrational{:γ} => f(number)
        number::Irrational{:φ} => f(number)
        number::Irrational{:catalan} => f(number)
        _ => throw(ArgumentError("Unsupported constant $value of type $(typeof(value))."))
    end
end

"`f` applied to the payload of the constant `x` with its concrete type."
with_const(f::F, x::SymbolicNode) where {F} = with_number(f, unwrap_const(x))

"`f` applied to the payload of the constant `x`, which must be an exact rational."
function with_exact(f::F, x::SymbolicNode) where {F}
    return @match unwrap_const(x) begin
        value::Int => f(value)
        value::Rational{Int} => f(value)
        value::BigInt => f(value)
        value::Rational{BigInt} => f(value)
        value::Bool => f(value)
        _ => throw(ArgumentError("$x is not an exact rational constant."))
    end
end

"Convert an exact or floating real number payload to `Rational{Int}` without touching Irrational/Complex branches."
function to_rational_int(@nospecialize(value))::Rational{Int}
    return @match value begin
        n::Int => Rational{Int}(n)
        n::Rational{Int} => n
        n::Float64 => Rational{Int}(n)
        n::BigInt => Rational{Int}(n)
        n::Rational{BigInt} => Rational{Int}(n)
        n::BigFloat => Rational{Int}(n)
        n::Float32 => Rational{Int}(n)
        n::Bool => Rational{Int}(n)
        _ => throw(ArgumentError("Unsupported exponent $value of type $(typeof(value))."))
    end
end

@inline function is_zero_value(@nospecialize(v))::Bool
    v isa Int && return v == 0
    v isa Float64 && return v == 0.0
    v isa Rational{Int} && return iszero(v)
    v isa Bool && return !v
    v isa BigInt && return iszero(v)
    v isa Rational{BigInt} && return iszero(v)
    v isa BigFloat && return iszero(v)
    v isa Float32 && return v == 0.0f0
    v isa Complex{Int} && return iszero(v)
    v isa ComplexF64 && return iszero(v)
    v isa Complex{Bool} && return iszero(v)
    v isa Complex{Rational{Int}} && return iszero(v)
    return false
end

@inline function is_one_value(@nospecialize(v))::Bool
    v isa Int && return v == 1
    v isa Float64 && return v == 1.0
    v isa Rational{Int} && return isone(v)
    v isa Bool && return v
    v isa BigInt && return isone(v)
    v isa Rational{BigInt} && return isone(v)
    v isa BigFloat && return isone(v)
    v isa Float32 && return v == 1.0f0
    v isa Complex{Int} && return isone(v)
    v isa ComplexF64 && return isone(v)
    v isa Complex{Bool} && return isone(v)
    v isa Complex{Rational{Int}} && return isone(v)
    return false
end

@inline function is_distributed_power(@nospecialize(v))::Bool
    return (v isa Int && v > 1) || (v isa BigInt && v > 1)
end

@inline function is_inverse_power(@nospecialize(v))::Bool
    return (v isa Int && v < 0) || (v isa BigInt && v < 0)
end

@inline function is_positive_integer_power(@nospecialize(v))::Bool
    return (v isa Int && v > 0) || (v isa BigInt && v > 0) || (v isa Bool && v)
end

@inline function is_nonnegative_integer(@nospecialize(v))::Bool
    return (v isa Int && v >= 0) || (v isa BigInt && v >= 0) || (v isa Bool)
end

@inline function exponent_repetitions(@nospecialize(v))::Int
    v isa Int && return abs(v)
    v isa BigInt && return Int(abs(v))
    v isa Bool && return Int(v)
    return throw(ArgumentError("Expected an integer power."))
end

@inline constant_node(@nospecialize(v))::SymbolicNode = Const{NUM_VARTYPE}(v)
negate_constant(x) = Const{NUM_VARTYPE}(-x)
@inline negated_constant_node(@nospecialize(v))::SymbolicNode =
    with_number(negate_constant, v)

# Shared read-only empty sentinel; never mutate in place.
const EMPTY_SYMBOLIC_NODES = SymbolicNode[]

"The addends of a sum, or `x` itself."
function summands_of(x::SymbolicNode)
    return @match x begin
        BSImpl.AddMul(; variant) && if variant === AddMulVariant.ADD
        end => arguments(x)
        _ => SymbolicArguments(SymbolicUtils.ArgsT{NUM_VARTYPE}((x,)))
    end
end

"The factors of a product, or `x` itself."
function factors_of(x::SymbolicNode)
    return @match x begin
        BSImpl.AddMul(; variant) && if variant === AddMulVariant.MUL
        end => arguments(x)
        _ => SymbolicArguments(SymbolicUtils.ArgsT{NUM_VARTYPE}((x,)))
    end
end

"The product of `factors`, which may be empty."
function monomial(factors::Vector{SymbolicNode})
    isempty(factors) && return SYMBOLIC_ONE
    length(factors) == 1 && return only(factors)
    return mul_worker(NUM_VARTYPE, copy(factors))
end

"The sum of `terms`, which may be empty."
function polynomial(terms::Vector{SymbolicNode})
    isempty(terms) && return SYMBOLIC_ZERO
    length(terms) == 1 && return only(terms)
    return add_worker(NUM_VARTYPE, terms)
end

@inline function is_ring_coefficient(@nospecialize(v))::Bool
    return v isa Int ||
           v isa Rational{Int} ||
           v isa BigInt ||
           v isa Rational{BigInt} ||
           v isa Bool
end

"Return true if `x` is a plain symbol or non-power function call that can be placed directly into a `SymbolicUtils.Mul` power dictionary."
function is_plain_atom(x::SymbolicNode)::Bool
    return @match x begin
        BSImpl.Sym(;) => true
        BSImpl.Term(; f) => f !== (^)
        _ => false
    end
end

"The number `value` in the narrowest type that holds it, as SymbolicUtils stores constants."
number_value(value::Real) = value
number_value(value::Rational) = isone(denominator(value)) ? numerator(value) : value

"""
$(TYPEDSIGNATURES)

Build a `SymbolicUtils.ACDict` from parallel `(kh, ks, vs)` arrays of key hashes, keys, and
values, sorting all three arrays in-place by ascending hash if needed. All three vectors must
have equal length, `kh[i] == hash(ks[i])`, keys must be unique, and the returned dictionary
aliases the passed arrays.
"""
function build_sorted_acdict!(
    kh::Vector{UInt}, ks::Vector{SymbolicNode}, vs::Vector{Number}
)
    if !(length(kh) == length(ks) == length(vs))
        throw(
            DimensionMismatch(
                "Expected equal lengths for key hashes ($(length(kh))), keys ($(length(ks))), and values ($(length(vs))).",
            ),
        )
    end
    if length(kh) > 1 && !issorted(kh)
        sort_acdict_arrays!(kh, ks, vs)
    end
    return SymbolicUtils.ACDict{NUM_VARTYPE}(kh, ks, vs)
end

"In-place sort of parallel `(keyhashes, keys, vals)` arrays by ascending `keyhashes`."
function sort_acdict_arrays!(
    kh::Vector{UInt},
    ks::Vector{SymbolicNode},
    vs::Vector{Number},
    lo::Int=1,
    hi::Int=length(kh),
)
    @inbounds while hi - lo >= 16
        mid = (lo + hi) >>> 1
        if kh[mid] < kh[lo]
            kh[lo], kh[mid] = kh[mid], kh[lo]
            ks[lo], ks[mid] = ks[mid], ks[lo]
            vs[lo], vs[mid] = vs[mid], vs[lo]
        end
        if kh[hi] < kh[lo]
            kh[lo], kh[hi] = kh[hi], kh[lo]
            ks[lo], ks[hi] = ks[hi], ks[lo]
            vs[lo], vs[hi] = vs[hi], vs[lo]
        end
        if kh[hi] < kh[mid]
            kh[mid], kh[hi] = kh[hi], kh[mid]
            ks[mid], ks[hi] = ks[hi], ks[mid]
            vs[mid], vs[hi] = vs[hi], vs[mid]
        end
        pivot = kh[mid]
        i = lo
        j = hi
        while true
            while kh[i] < pivot
                i += 1
            end
            while kh[j] > pivot
                j -= 1
            end
            i >= j && break
            kh[i], kh[j] = kh[j], kh[i]
            ks[i], ks[j] = ks[j], ks[i]
            vs[i], vs[j] = vs[j], vs[i]
            i += 1
            j -= 1
        end
        if j - lo < hi - j
            sort_acdict_arrays!(kh, ks, vs, lo, j)
            lo = j + 1
        else
            sort_acdict_arrays!(kh, ks, vs, j + 1, hi)
            hi = j
        end
    end
    @inbounds for i in (lo + 1):hi
        h = kh[i]
        k = ks[i]
        v = vs[i]
        j = i - 1
        while j >= lo && kh[j] > h
            kh[j + 1] = kh[j]
            ks[j + 1] = ks[j]
            vs[j + 1] = vs[j]
            j -= 1
        end
        kh[j + 1] = h
        ks[j + 1] = k
        vs[j + 1] = v
    end
    return nothing
end

"Symbolic atoms numbered in order of appearance."
struct AtomTable
    index::Dict{SymbolicNode,Int}
    atoms::Vector{SymbolicNode}
end
AtomTable() = AtomTable(Dict{SymbolicNode,Int}(), SymbolicNode[])

@inline function atom_index!(table::AtomTable, atom::SymbolicNode)::Int
    return get!(table.index, atom) do
        push!(table.atoms, atom)
        return length(table.atoms)
    end
end

@inline function coerce_acdict_weight(::Type{R}, @nospecialize(v))::R where {R}
    v isa R && return v
    v isa Int && return R(v)
    v isa BigInt && return R(v)
    return throw(ArgumentError("Unexpected weight value of type $(typeof(v))."))
end

"""
Sort parallel `(kh, ks, vs)` entries of length `n`, merge duplicate monomials within
equal-hash tie runs, drop entries that cancel to zero, and construct a `SymbolicUtils.Add`
with constant term `constant`.
"""
function build_merged_add!(
    ::Type{R},
    constant::R,
    kh::Vector{UInt},
    ks::Vector{SymbolicNode},
    vs::Vector{Number},
    n::Int,
)::SymbolicNode where {R}
    n == 0 && return constant_node(number_value(constant))
    if n < length(kh)
        resize!(kh, n)
        resize!(ks, n)
        resize!(vs, n)
    end
    if n > 1
        sort_acdict_arrays!(kh, ks, vs)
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
                        vi = coerce_acdict_weight(R, vs[ii])
                        merged = false
                        for jj in run_start:out
                            if isequal(ks[jj], ki)
                                vs[jj] = number_value(coerce_acdict_weight(R, vs[jj]) + vi)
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
                if !is_zero_value(vs[idx])
                    kept += 1
                    if kept != idx
                        kh[kept] = kh[idx]
                        ks[kept] = ks[idx]
                        vs[kept] = vs[idx]
                    end
                end
            end
            kept == 0 && return constant_node(number_value(constant))
            if kept != n
                resize!(kh, kept)
                resize!(ks, kept)
                resize!(vs, kept)
            end
        end
    end
    return SymbolicUtils.Add{NUM_VARTYPE}(
        number_value(constant), SymbolicUtils.ACDict{NUM_VARTYPE}(kh, ks, vs); type=Real
    )
end

"Return true if `value` is a negative real number, without dynamic dispatch."
function is_negative_real(@nospecialize(value))::Bool
    return @match value begin
        n::Int => n < 0
        n::Float64 => n < 0
        n::Rational{Int} => n < 0
        n::BigInt => n < 0
        n::Rational{BigInt} => n < 0
        n::BigFloat => n < 0
        n::Float32 => n < 0
        _ => false
    end
end

"""
Apply a function f on every member of a sum or a product.

Rebuilt with `add_worker`/`mul_worker`; folding with `sum` is `O(n²)`.
"""
function apply_termwise(f::F, x::SymbolicNode) where {F}
    return @match x begin
        BSImpl.AddMul(; variant) => begin
            args = arguments(x)
            terms = EMPTY_SYMBOLIC_NODES
            changed = false
            @inbounds for i in eachindex(args)
                a = args[i]
                t = f(a)
                if !changed
                    t === a && continue
                    changed = true
                    terms = Vector{SymbolicNode}(undef, length(args))
                    for j in 1:(i - 1)
                        terms[j] = args[j]
                    end
                end
                terms[i] = t
            end
            !changed && return x
            if variant === AddMulVariant.ADD
                add_worker(NUM_VARTYPE, terms)
            else
                mul_worker(NUM_VARTYPE, terms)
            end
        end
        BSImpl.Div(; num, den) => begin
            n2 = apply_termwise(f, num)
            d2 = apply_termwise(f, den)
            (n2 === num && d2 === den) ? x : n2 / d2
        end
        _ => f(x)
    end
end

simplify_complex(x::Complex) = isequal(x.im, 0) ? x.re : x.re + im * x.im
simplify_complex(x) = x
function simplify_complex(x::SymbolicNode)
    return @match x begin
        BSImpl.AddMul(;) || BSImpl.Div(;) => apply_termwise(simplify_complex, x)
        BSImpl.Const(;) =>
            with_const(has_zero_imaginary, x) ? with_const(real_constant, x) : x
        _ => x
    end
end

"Return true if the complex constant `value` is real."
has_zero_imaginary(value::Complex) = iszero(imag(value))
has_zero_imaginary(value::Real) = false

"The real part of `value` as a symbolic constant."
real_constant(value::Number) = Const{NUM_VARTYPE}(real(value))

const SymbolicExpression = Union{Num,Equation,BasicSymbolic}

function deep_substitute(e::BasicSymbolic, unwrap_rules::Dict)
    return SymbolicUtils.substitute(e, unwrap_rules; filterer=_ -> true)
end
deep_substitute(x::Num, ur::Dict) = wrap(deep_substitute(unwrap(x), ur))
function deep_substitute(eq::Equation, ur::Dict)
    return Equation(
        deep_substitute(unwrap(eq.lhs), ur), deep_substitute(unwrap(eq.rhs), ur)
    )
end
deep_substitute(x, ::Dict) = x

function unwrap_rules_dict(rules::Dict)
    unwrap_rules = Dict{Any,Any}()
    sizehint!(unwrap_rules, length(rules))
    for (k, v) in rules
        unwrap_rules[unwrap(k)] = unwrap(v)
    end
    return unwrap_rules
end

function substitute_prepared(
    x::SymbolicExpression, rules::Dict, unwrap_rules::Dict, include_derivatives::Bool
)
    result = deep_substitute(x, unwrap_rules)
    if include_derivatives
        result = Symbolics.substitute_in_deriv(result, rules)
    end
    return result
end

"""
$(TYPEDSIGNATURES)

Perform substitutions in `rules` on `x`.
`include_derivatives=true` also substitutes inside derivative arguments using
`Symbolics.substitute_in_deriv`.
"""
function substitute_all(x::SymbolicExpression, rules::Dict; include_derivatives=true)
    isempty(rules) && return x
    unwrap_rules = unwrap_rules_dict(rules)
    return substitute_prepared(x, rules, unwrap_rules, include_derivatives)
end

const SubstitutionRules = Union{Dict,Pair,Vector,OrderedDict}
function substitute_all(
    v::AbstractArray{<:SymbolicExpression},
    rules::SubstitutionRules;
    include_derivatives=true,
)
    rules_dict = rules isa Dict ? rules : Dict(rules)
    isempty(rules_dict) && return copy(v)
    unwrap_rules = unwrap_rules_dict(rules_dict)
    return [
        substitute_prepared(x, rules_dict, unwrap_rules, include_derivatives) for x in v
    ]
end
substitute_all(v::AbstractArray, rules) = [substitute_all(x, rules) for x in v]
function substitute_all(
    x::SymbolicExpression, rules::SubstitutionRules; include_derivatives=true
)
    return substitute_all(x, Dict(rules); include_derivatives)
end
function substitute_all(x::Complex{Num}, rules::SubstitutionRules; include_derivatives=true)
    rules_dict = rules isa Dict ? rules : Dict(rules)
    isempty(rules_dict) && return x
    unwrap_rules = unwrap_rules_dict(rules_dict)
    return substitute_prepared(x.re, rules_dict, unwrap_rules, include_derivatives) +
           im * substitute_prepared(x.im, rules_dict, unwrap_rules, include_derivatives)
end

get_independent(x::Num, t::Num) = Num(get_independent(unwrap(x), t))
function get_independent(x::Complex{Num}, t::Num)
    return get_independent(x.re, t) + im * get_independent(x.im, t)
end
get_independent(v::Vector{Num}, t::Num) = [get_independent(el, t) for el in v]
get_independent(x, t::Num) = x

function get_independent(x::SymbolicNode, t::Num)
    return @match x begin
        BSImpl.AddMul(;) => apply_termwise(arg -> get_independent(arg, t), x)
        BSImpl.Div(; num, den) =>
            is_function(den, t) ? SYMBOLIC_ZERO : get_independent(num, t) / den
        BSImpl.Term(;) || BSImpl.Sym(;) => is_function(x, t) ? SYMBOLIC_ZERO : x
        _ => x
    end
end

"Return all the terms contained in `x`"
get_all_terms(x::Num) = Num.(get_all_terms(unwrap(x)))
get_all_terms(x::SymbolicNode) = unique(append_terms!(SymbolicNode[], Symbolics.expand(x)))
function get_all_terms(x::Equation)
    return unique(cat(get_all_terms(Num(x.lhs)), get_all_terms(Num(x.rhs)); dims=1))
end

"Push the summands of `x` onto `terms`, split into their factors and fraction parts."
function append_terms!(terms::Vector{SymbolicNode}, x::SymbolicNode)
    @match x begin
        BSImpl.AddMul(; variant) => if variant === AddMulVariant.ADD
            for arg in arguments(x)
                append_terms!(terms, arg)
            end
        else
            append!(terms, arguments(x))
        end
        BSImpl.Div(; num, den) => begin
            append_terms!(terms, num)
            append_terms!(terms, den)
        end
        _ => push!(terms, x)
    end
    return terms
end

function is_harmonic(x::Num, t::Num)
    all_terms = get_all_terms(Num(time_dependent_part(unwrap(x), t)))
    t_terms = setdiff(all_terms, get_independent(all_terms, t))
    return all(term -> is_harmonic_factor(unwrap(term), t), t_terms)
end

"""
Return true if `term` is a positive integer power of a cosine or sine whose argument is
linear in `t`. A power such as `cos(ωt)^2` is a finite Fourier series too, and the
projection expands it exactly.
"""
function is_harmonic_factor(term::SymbolicNode, t::Num)
    base, exponent = base_exponent(term)
    is_trig_call(base) || return false
    (isconst(exponent) && is_positive_integer_power(unwrap_const(exponent))) || return false
    return isone(max_power(Num(first(arguments(base))), t))
end

"""
The summands of `x` that are functions of `t`. Expanding a summand free of `t` yields only
terms free of `t`, and those can neither merge with nor cancel a term holding `t`, so the
terms of `x` that depend on `t` are those of this part. It is far smaller to expand.
"""
function time_dependent_part(x::SymbolicNode, t::Num)
    return @match x begin
        BSImpl.AddMul(; dict, variant) && if variant === AddMulVariant.ADD
        end => SymbolicUtils.Add{NUM_VARTYPE}(
            0,
            Dict{SymbolicNode,Number}(
                summand => weight for (summand, weight) in dict if is_function(summand, t)
            );
            type=Real,
        )
        _ => x
    end
end

is_harmonic(x::Equation, t::Num) = is_harmonic(x.lhs, t) && is_harmonic(x.rhs, t)
is_harmonic(x, t) = is_harmonic(Num(x), Num(t))

"Return true if `f` is a function of `var`."
is_function(f, var) = unwrap(var) in get_variables(f)

"""
$(TYPEDSIGNATURES)

Return true if `needle` occurs as a subexpression of `haystack`.

Structural, not `occursin(string(needle), string(haystack))`: pretty-printing costs a full
render and normalises, reorders and elides.
"""
occurs_in(needle::BasicSymbolic, haystack::BasicSymbolic) = occurs_within(needle, haystack)
occurs_in(needle, haystack) = occurs_within(unwrap(needle), unwrap(haystack))

function occurs_within(target, expr)
    isequal(expr, target) && return true
    expr isa BasicSymbolic && SymbolicUtils.iscall(expr) || return false
    return any(arg -> occurs_within(target, arg), arguments(expr))
end

"""
$(TYPEDSIGNATURES)

Return the subexpressions of `x` in which a variable of `vars` (or a derivative of one)
appears inside an operation other than an addition, a multiplication or a power with a
non-negative integer exponent. An empty result means `x` is a polynomial in `vars`.

Averaging replaces each variable by a truncated Fourier series and projects the result onto
the harmonics of the ansatz. Only polynomials map a finite Fourier series onto a finite
Fourier series, so terms such as `sin(x)`, `exp(x)` or `1/x` cannot be averaged and are
returned here.
"""
function nonpolynomial_terms(x, vars)
    ux = unwrap(x)
    ux isa SymbolicNode || return SymbolicNode[]
    var_set = Set{SymbolicNode}()
    if vars isa AbstractVector
        for v in vars
            push!(var_set, unwrap(v))
        end
    else
        push!(var_set, unwrap(vars))
    end
    terms = SymbolicNode[]
    collect_nonpolynomial!(terms, ux, var_set)
    return unique(terms)
end
function nonpolynomial_terms(eq::Equation, vars)
    return unique(
        cat(nonpolynomial_terms(eq.lhs, vars), nonpolynomial_terms(eq.rhs, vars); dims=1)
    )
end

"""
$(TYPEDSIGNATURES)

Return true if `x` is a polynomial in `vars` and their derivatives, i.e. if it has no
[`nonpolynomial_terms`](@ref).
"""
is_polynomial(x, vars) = isempty(nonpolynomial_terms(x, vars))

@inline in_variables(x::SymbolicNode, vars::Set{SymbolicNode})::Bool = x in vars
@inline in_variables(x, vars::AbstractDict)::Bool = haskey(vars, x)
@inline function in_variables(x, vars)::Bool
    for v in vars
        isequal(x, v) && return true
    end
    return false
end
"Return true if `x` is one of `vars` or contains one of them as a subexpression."
contains_variable(x, vars)::Bool = in_variables(x, vars)
function contains_variable(x::SymbolicNode, vars)::Bool
    in_variables(x, vars) && return true
    return @match x begin
        BSImpl.Const(;) || BSImpl.Sym(;) => false
        BSImpl.AddMul(; dict) => begin
            for k in keys(dict)
                contains_variable(k, vars) && return true
            end
            false
        end
        BSImpl.Div(; num, den) =>
            contains_variable(num, vars) || contains_variable(den, vars)
        BSImpl.Term(; args) => begin
            for a in args
                contains_variable(a, vars) && return true
            end
            false
        end
        _ => begin
            iscall(x) || return false
            for a in arguments(x)
                contains_variable(a, vars) && return true
            end
            false
        end
    end
end

"Walk `x` in one bottom-up pass, pushing subexpressions not polynomial in `vars` onto `terms`, and return whether `x` depends on `vars`."
function collect_nonpolynomial!(
    terms::Vector{SymbolicNode}, x::SymbolicNode, vars::Set{SymbolicNode}
)::Bool
    x in vars && return true
    return @match x begin
        BSImpl.Const(;) || BSImpl.Sym(;) => false
        BSImpl.AddMul(; dict, variant) => begin
            has_var = false
            if variant === AddMulVariant.ADD
                for summand in keys(dict)
                    has_var |= collect_nonpolynomial!(terms, summand, vars)
                end
            else
                for (base, exponent) in dict
                    if is_natural_exponent(exponent)
                        has_var |= collect_nonpolynomial!(terms, base, vars)
                    elseif contains_variable(base, vars)
                        has_var = true
                        push!(terms, base^constant_node(exponent))
                    end
                end
            end
            has_var
        end
        BSImpl.Div(; num, den) => begin
            num_has = collect_nonpolynomial!(terms, num, vars)
            den_has = contains_variable(den, vars)
            den_has && push!(terms, x)
            num_has || den_has
        end
        BSImpl.Term(; f, args) => if f === (^)
            base, exponent = args
            if isconst(exponent) && is_natural_exponent(unwrap_const(exponent))
                collect_nonpolynomial!(terms, base, vars)
            else
                has_var = contains_variable(base, vars) || contains_variable(exponent, vars)
                has_var && push!(terms, x)
                has_var
            end
        elseif f isa Differential
            collect_nonpolynomial!(terms, first(args), vars)
        else
            has_var = any(a -> contains_variable(a, vars), args)
            has_var && push!(terms, x)
            has_var
        end
        _ => begin
            has_var = contains_variable(x, vars)
            has_var && push!(terms, x)
            has_var
        end
    end
end

"Return true if `power` is a non-negative integer, so that raising to it keeps a polynomial."
function is_natural_exponent(@nospecialize(power))::Bool
    return @match power begin
        n::Int => n >= 0
        n::Int32 => n >= 0
        n::Int16 => n >= 0
        n::Int8 => n >= 0
        n::Int128 => n >= 0
        ::UInt => true
        ::UInt32 => true
        ::UInt16 => true
        ::UInt8 => true
        ::UInt128 => true
        n::BigInt => n >= 0
        ::Bool => true
        n::Float64 => isinteger(n) && n >= 0
        n::Float32 => isinteger(n) && n >= 0
        n::Float16 => isinteger(n) && n >= 0
        n::Rational{Int} => isone(denominator(n)) && numerator(n) >= 0
        n::Rational{BigInt} => isone(denominator(n)) && numerator(n) >= 0
        n::BigFloat => isinteger(n) && n >= 0
        _ => false
    end
end

"""
Counts the number of derivatives of a symbolic variable.
"""
function count_derivatives(x::SymbolicNode)
    return @match x begin
        BSImpl.Term(; f) => f isa Differential ? f.order : 0
        BSImpl.Sym(;) => 0
        _ => throw(ArgumentError("The input is not a single term or symbol"))
    end
end
count_derivatives(x::Num) = count_derivatives(unwrap(x))
