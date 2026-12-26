"""
$(TYPEDSIGNATURES)

Transforms a higher-order differential equation system into an equivalent first-order system
by introducing additional variables. Modifies the system in place. The `time` parameter
specifies the independent variable used for differentiation (defaulting to the sole
independent variable of `diff_eom`). The harmonics are unchanged.
"""
function first_order_transform!(
    diff_eom::DifferentialEquation, time=only(get_independent_variables(diff_eom))
)
    states = unwrap.(get_variables(diff_eom))
    eqs = collect(values(diff_eom.equations))
    orders = _state_orders(eqs, states)
    D = Differential(time)
    highest = Num[(D^orders[state])(state) for state in states]
    if !_is_rearranged_for(eqs, highest)
        rearrange!(diff_eom, highest)
    end
    diff_eom.equations = ode_order_lowering(diff_eom.equations, time, orders)
    return nothing
end

function _is_rearranged_for(eqs::Vector{Equation}, highest::Vector{Num})
    length(eqs) == length(highest) || return false
    for (eq, h) in zip(eqs, highest)
        isequal(eq.lhs, h) || return false
    end
    highest_u = unwrap.(highest)
    for eq in eqs
        for v in get_variables(eq.rhs)
            any(h -> isequal(v, h), highest_u) && return false
        end
    end
    return true
end

# Symbolics 7 packs D(D(x)) into Differential(t, 2)(x). Sum the order fields
# of any chained Differential nodes to recover the complete derivative order.
function _var_and_order(expr)
    e = unwrap(expr)
    total = 0
    while SymbolicUtils.iscall(e) && SymbolicUtils.operation(e) isa Differential
        op = SymbolicUtils.operation(e)
        total += op.order
        e = first(SymbolicUtils.arguments(e))
    end
    return e, total
end

function _state_orders(equations, states)
    orders = OrderedDict(state => 0 for state in states)
    for equation in equations, variable in get_variables(equation)
        state, order = _var_and_order(variable)
        haskey(orders, state) && (orders[state] = max(orders[state], order))
    end
    any(iszero, values(orders)) &&
        throw(ArgumentError("Each ODE state must appear with a time derivative."))
    return orders
end

function ode_order_lowering(equations, iv, orders)
    D = Differential(iv)
    lowered = Dict(
        state => [lower_varname(state, iv, order) for order in 0:(count - 1)] for
        (state, count) in orders
    )
    # diff2term does not walk composite expressions. Replace derivative nodes
    # explicitly with the very same symbols used to declare the new states.
    rules = Dict(
        Num((D^order)(state)) => Num(lowered[state][order + 1]) for (state, count) in
                                                                    orders for
        order in 1:(count - 1)
    )
    diff_eqs = empty(equations)
    # Keep highest-derivative equations first, followed by the kinematic chain.
    # The Krylov construction consumes this established ordering.
    for (state, count) in orders
        variable = last(lowered[state])
        rhs = substitute_all(Num(equations[Num(state)].rhs), rules)
        diff_eqs[variable] = D(variable) ~ rhs
    end
    for (state, count) in orders, order in (count - 1):-1:1
        variable = lowered[state][order]
        diff_eqs[variable] = D(variable) ~ lowered[state][order + 1]
    end
    return diff_eqs
end
