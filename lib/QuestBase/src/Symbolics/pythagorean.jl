"""
    collapse_pythagorean(x)

Collapse `cos(θ)^2 + sin(θ)^2` to `1` wherever the pair appears in a sum, including with a
shared coefficient, as in `a*cos(θ)^2 + a*sin(θ)^2 => a`.

SymbolicUtils 3 folded this identity away on its own. SymbolicUtils 4 does not, which is
why the determinant-carrying denominators of a symbolic linear solve stopped simplifying
and started growing without bound on a trigonometric ansatz. Applying the identity directly
keeps those expressions small again, at the cost of one bottom-up walk, rather than the full
exponential round trip [`trig_reduce`](@ref) needs.
"""
collapse_pythagorean(x::Num) = Num(collapse_pythagorean(unwrap(x)))
function collapse_pythagorean(x::Equation)
    return Equation(collapse_pythagorean(x.lhs), collapse_pythagorean(x.rhs))
end
# Shared read-only empty sentinels; never mutate in place.
const EMPTY_SYMBOLIC_NODES = SymbolicNode[]
const EMPTY_INT_VECTOR = Int[]

function has_squared_trig_key(k::SymbolicNode)::Bool
    is_squared_trig(k) && return true
    return @match k begin
        BSImpl.AddMul(; dict, variant) && if variant === AddMulVariant.MUL
        end => begin
            for (base, exponent) in dict
                if is_trig_call(base) && exponent isa Int && exponent == 2
                    return true
                end
            end
            false
        end
        _ => false
    end
end

function collapse_pythagorean(x::SymbolicNode)
    return @match x begin
        BSImpl.AddMul(; coeff, dict, variant) => begin
            changed = false
            mapped = EMPTY_SYMBOLIC_NODES
            seen = 0
            for (k, v) in dict
                new_k = collapse_pythagorean(k)
                if new_k !== k && !changed
                    changed = true
                    mapped = Vector{SymbolicNode}()
                    sizehint!(mapped, length(dict) + 1)
                    if variant === AddMulVariant.ADD
                        is_zero_value(coeff) || push!(mapped, constant_node(coeff))
                    else
                        is_one_value(coeff) || push!(mapped, constant_node(coeff))
                    end
                    idx = 0
                    for (pk, pv) in dict
                        idx == seen && break
                        idx += 1
                        push!(
                            mapped,
                            if variant === AddMulVariant.ADD
                                is_one_value(pv) ? pk : constant_node(pv) * pk
                            else
                                is_one_value(pv) ? pk : pk^constant_node(pv)
                            end,
                        )
                    end
                end
                if changed
                    push!(
                        mapped,
                        if variant === AddMulVariant.ADD
                            is_one_value(v) ? new_k : constant_node(v) * new_k
                        else
                            is_one_value(v) ? new_k : new_k^constant_node(v)
                        end,
                    )
                end
                seen += 1
            end
            rebuilt = if !changed
                x
            elseif variant === AddMulVariant.ADD
                add_worker(NUM_VARTYPE, mapped)
            else
                mul_worker(NUM_VARTYPE, mapped)
            end
            variant === AddMulVariant.ADD ? collapse_pythagorean_sum(rebuilt) : rebuilt
        end
        BSImpl.Div(; num, den) => begin
            n2 = collapse_pythagorean(num)
            d2 = collapse_pythagorean(den)
            (n2 === num && d2 === den) ? x : n2 / d2
        end
        BSImpl.Term(; f, args) => begin
            changed = false
            mapped = EMPTY_SYMBOLIC_NODES
            @inbounds for i in eachindex(args)
                a = args[i]
                new_arg = collapse_pythagorean(a)
                if new_arg !== a
                    if !changed
                        changed = true
                        mapped = Vector{SymbolicNode}(undef, length(args))
                        for j in 1:(i - 1)
                            mapped[j] = args[j]
                        end
                    end
                    mapped[i] = new_arg
                elseif changed
                    mapped[i] = new_arg
                end
            end
            changed ? SymbolicUtils.maketerm(SymbolicNode, f, mapped, nothing) : x
        end
        _ => x
    end
end

"""
One way to read summand `summand` of a sum as `coefficient * f(argument)^2`, with `f` the
cosine when `is_cosine` and the sine otherwise.
"""
struct SquaredTrig
    summand::Int
    is_cosine::Bool
    argument::SymbolicNode
    coefficient::SymbolicNode
end

"Key under which a [`SquaredTrig`](@ref) waits for its partner."
squared_trig_key(split::SquaredTrig) = (split.is_cosine, split.argument, split.coefficient)
"Key of the partner that completes `split` to `coefficient * (cos^2 + sin^2)`."
partner_key(split::SquaredTrig) = (!split.is_cosine, split.argument, split.coefficient)

"Is `x` a cosine or sine raised to the literal power 2?"
function is_squared_trig(x::SymbolicNode)
    base, exponent = base_exponent(x)
    return isequal(exponent, SYMBOLIC_TWO) && is_trig_call(base)
end

"Append the reading of a bare `f(θ)^2` summand, with coefficient one."
function push_squared_trig!(splits::Vector{SquaredTrig}, index::Int, power::SymbolicNode)
    base = first(arguments(power))
    push!(
        splits,
        SquaredTrig(index, operation(base) === cos, first(arguments(base)), SYMBOLIC_ONE),
    )
    return splits
end

"""
Append every way to read summand `index` as `coefficient * f(θ)^2` by pulling out one squared
trig factor; nothing is appended when it carries none.

A summand can hold more than one squared trig factor, as `cos(3θ)^2*sin(θ)^2*a` does, and
only one of its splits pairs up with a partner elsewhere in the sum. Committing to the first
factor found leaves `cos(3θ)^2*sin(θ)^2*a + sin(3θ)^2*sin(θ)^2*a` unpaired, so every split
has to stay a candidate.
"""
function append_squared_trigs!(
    splits::Vector{SquaredTrig}, index::Int, summand::SymbolicNode
)
    is_squared_trig(summand) && return push_squared_trig!(splits, index, summand)
    ismul(summand) || return splits
    factors = arguments(summand)
    for (i, factor) in enumerate(factors)
        is_squared_trig(factor) || continue
        rest = SymbolicNode[factors[j] for j in eachindex(factors) if j != i]
        base = first(arguments(factor))
        coefficient = length(rest) == 1 ? only(rest) : mul_worker(NUM_VARTYPE, rest)
        push!(
            splits,
            SquaredTrig(
                index, operation(base) === cos, first(arguments(base)), coefficient
            ),
        )
    end
    return splits
end

"""
Pair up squared sines and cosines among the summands of a single sum node.

Each split is filed under `(is_cosine, argument, coefficient)`, so finding the partner of a split
is one hash lookup rather than a scan over the other summands. SymbolicUtils hash-conses its
expressions, so hashing the argument and coefficient is cheap. Summands are visited in order
and each pairs with the earliest summand still free, which keeps the result deterministic.
"""
function collapse_pythagorean_sum(x::SymbolicNode)
    has_candidate = @match x begin
        BSImpl.AddMul(; dict, variant) && if variant === AddMulVariant.ADD
        end => begin
            length(dict) > 1 || return x
            found = false
            for k in keys(dict)
                if has_squared_trig_key(k)
                    found = true
                    break
                end
            end
            found
        end
        _ => return x
    end
    has_candidate || return x
    summands = summands_of(x)
    length(summands) > 1 || return x
    splits = SquaredTrig[]
    for (index, summand) in enumerate(summands)
        append_squared_trigs!(splits, index, summand)
    end
    length(splits) > 1 || return x

    candidates = Dict{Tuple{Bool,SymbolicNode,SymbolicNode},Vector{Int}}()
    for split in splits
        push!(get!(Vector{Int}, candidates, squared_trig_key(split)), split.summand)
    end

    taken = falses(length(summands))
    kept = SymbolicNode[]
    collapsed_any = false
    next_split = 1
    for index in eachindex(summands)
        first_split = next_split
        while next_split <= length(splits) && splits[next_split].summand == index
            next_split += 1
        end
        taken[index] && continue
        taken[index] = true
        partner = 0
        coefficient = SYMBOLIC_ONE
        for split in view(splits, first_split:(next_split - 1))
            js = get(candidates, partner_key(split), EMPTY_INT_VECTOR)
            isempty(js) && continue
            for j in js
                taken[j] && continue
                partner = j
                break
            end
            partner == 0 && continue
            coefficient = split.coefficient
            break
        end
        if partner == 0
            push!(kept, summands[index])
        else
            taken[partner] = true
            push!(kept, coefficient)
            collapsed_any = true
        end
    end
    collapsed_any || return x
    return length(kept) == 1 ? only(kept) : add_worker(NUM_VARTYPE, kept)
end
