"""
A variable no expression contains. Projected against it, every trig argument is a phase, so the
time-independent part of the series is the whole expression in product-to-sum form.
"""
const LINEARIZATION_TIME = Symbolics.variable(:questbase_linearization_time)

"""
    trig_reduce(x)

Rewrite `x` with every product and power of `cos` and `sin` expanded into a sum of single
`cos` and `sin` terms, as in `cos(a)^2 => 1/2 + cos(2a)/2`. Identities such as
`cos(a)^2 + sin(a)^2 = 1` therefore cancel, including in denominators, which are reduced on
their own first.

The rewrite is the exact spectral projection behind [`fourier_terms`](@ref): each trig
product is expanded through its exponential spectrum with numeric weights, and the
arguments are written in a canonical sign. Trig arguments may be any linear combination of
symbolic monomials. A trig factor that is not a positive integer power, such as
`1/cos(a)`, is left as it stands.
"""
function trig_reduce(x::Num)
    terms = reduce_denominators!(expanded_terms(unwrap(x)))
    series = expanded_fourier_series(terms, LINEARIZATION_TIME)
    isempty(series) && return Num(SYMBOLIC_ZERO)
    return only(series).cosine
end
trig_reduce(x::SymbolicNode) = trig_reduce(Num(x))

"The expanded `terms` with every denominator that contains a trig function reduced."
function reduce_denominators!(terms::Vector{ExpandedTerm})
    reduced = Dict{SymbolicNode,SymbolicNode}()
    for (i, term) in enumerate(terms)
        contains_trig(term.denominator) || continue
        denominator = get!(reduced, term.denominator) do
            return unwrap(trig_reduce(Num(term.denominator)))
        end
        terms[i] = ExpandedTerm(term.factors, denominator)
    end
    return terms
end

"""
    reduce_denominator(x)

Reduce trigonometric identities left in the denominator of a fraction.

Fraction denominators arise from solving linear systems (`rearrange!` divides by the
coefficient determinant), and identities such as the Pythagorean `cos(ωt)² + sin(ωt)² => 1`
can survive in them. Reduce the denominator on its own with [`trig_reduce`](@ref) and leave
the numerator untouched. Trig-free denominators are returned unchanged.
"""
@noinline function _reduce_trig_denominator(num::SymbolicNode, den::SymbolicNode)
    return num / unwrap(trig_reduce(Num(den)))
end

function _is_positive_real_coeff(@nospecialize(v))::Bool
    return (v isa Int && v > 0) ||
           (v isa Rational{Int} && v > 0) ||
           (v isa Float64 && v > 0.0) ||
           (v isa BigInt && v > 0) ||
           (v isa Rational{BigInt} && v > 0) ||
           (v isa BigFloat && v > 0) ||
           (v isa Float32 && v > 0.0f0)
end

function _is_canonical_simple_trig(x::SymbolicNode)::Bool
    return @match x begin
        BSImpl.Term(; f, args) && if (f === cos || f === sin) && length(args) == 1
        end => @match args[1] begin
            BSImpl.Sym(;) => true
            BSImpl.AddMul(; coeff, dict, variant) && if variant === AddMulVariant.MUL
            end => begin
                _is_positive_real_coeff(coeff) || return false
                for (base, exponent) in dict
                    issym(base) || return false
                    _is_expanded_power(exponent) || return false
                end
                true
            end
            _ => false
        end
        _ => false
    end
end

# 0 = trig-free, 1 = linear in canonical simple trigs only, 2 = has trig product/power/non-canonical arg
function _trig_complexity(x::SymbolicNode)::Int
    return @match x begin
        BSImpl.Const(;) || BSImpl.Sym(;) => 0
        BSImpl.Div(;) => contains_trig(x) ? 2 : 0
        BSImpl.Term(; f) => if f === cos || f === sin
            _is_canonical_simple_trig(x) ? 1 : 2
        else
            contains_trig(x) ? 2 : 0
        end
        BSImpl.AddMul(; dict, variant) => if variant === AddMulVariant.MUL
            total = 0
            for (k, v) in dict
                c = if _isone_val(v)
                    _trig_complexity(k)
                else
                    contains_trig(k) ? 2 : 0
                end
                total += c
                total >= 2 && return 2
            end
            total
        else
            has_trig = false
            for k in keys(dict)
                c = _trig_complexity(k)
                c >= 2 && return 2
                c == 1 && (has_trig = true)
            end
            has_trig ? 1 : 0
        end
        _ => contains_trig(x) ? 2 : 0
    end
end

reduce_denominator(x::Num) = Num(reduce_denominator(unwrap(x)))
function reduce_denominator(x::SymbolicNode)
    return @match x begin
        BSImpl.Div(; num, den) =>
            _trig_complexity(den) >= 2 ? _reduce_trig_denominator(num, den) : x
        _ => x
    end
end

"Return true if any subterm of `x` is a sin or cos."
contains_trig(x::Num) = contains_trig(unwrap(x))
function contains_trig(x::SymbolicNode)
    is_trig_call(x) && return true
    return @match x begin
        BSImpl.Const(;) || BSImpl.Sym(;) => false
        _ => any(contains_trig, arguments(x))
    end
end

"Return true if `f` is a sin or cos, or a power of one."
is_trig(f::Num) = is_trig(unwrap(f))
is_trig(f::Number) = false
is_trig(f::SymbolicNode) = is_trig_call(first(base_exponent(f)))
