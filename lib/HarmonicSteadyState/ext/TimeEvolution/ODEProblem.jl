using OrdinaryDiffEqTsit5: ODEProblem, solve

# Accept both the time-dependent harmonic symbols and the bracket-free symbols
# returned by get_single_solution, preserving the equation's variable order.
function initial_values(eom::HarmonicEquation, values)
    return map(zip(get_variables(eom), declare_variables(eom))) do (variable, bare)
        haskey(values, variable) && return values[variable]
        haskey(values, bare) && return values[bare]
        return throw(ArgumentError("No initial value for $bare; pass it or set `u0`."))
    end
end

"""
    $(TYPEDSIGNATURES)

Creates an ODEProblem object used by OrdinaryDiffEqTsit5.jl from the equations in `eom` to
simulate time-evolution within `timespan`. `fixed_parameters` must be a dictionary mapping
parameters+variables to numbers (possible to use a solution index, e.g. solutions[x][y] for
branch y of solution x). The right-hand side is compiled once; each evaluation only computes
numerical sweep values. If `u0` is specified, it is used as an initial condition; otherwise
state values are read in harmonic-variable order from `fixed_parameters`. Both harmonic
symbols and the bracket-free symbols returned by `get_single_solution` are accepted.

If the harmonic equations keep slow-time derivatives above the first, the derivatives below
the order of each variable are states as well. The state is then the harmonic variables in
the order of `get_variables(eom)`, followed by the derivatives of order `1` to `n - 1` of each
variable of order `n`, variable by variable, e.g. `[u1, v1, a1, a1ˍT1]` for a second-order
variable `a1`. Without `u0`, these derivatives start at zero; `u0` gives the whole state.
"""
function OrdinaryDiffEqTsit5.ODEProblem(
    eom::HarmonicEquation,
    fixed_parameters;
    sweep::AdiabaticSweep=AdiabaticSweep(),
    u0::Vector=[],
    timespan::Tuple,
    perturb_initial=0.0,
    kwargs...,
)
    algebraic = findfirst(iszero, QuestBase.derivative_orders(eom))
    isnothing(algebraic) || throw(
        ArgumentError(
            "$algebraic has no slow-time derivative, so its equation is algebraic and cannot be integrated as an ODE.",
        ),
    )
    if !is_rearranged(eom) # check if time-derivatives of the variable are on the right hand side
        eom = rearrange_standard(eom)
    end

    vars = get_variables(eom)
    fixed = filter_duplicate_parameters(sweep, Dict(fixed_parameters))
    # State values initialize the trajectory; they must not freeze its variables.
    for variable in vcat(vars, declare_variables(eom))
        delete!(fixed, variable)
    end
    time = only(get_independent_variables(eom))
    # the derivatives below the order of each variable are states of their own
    orders = collect(values(QuestBase.derivative_orders(eom)))
    lower = [
        (i, k, Symbolics.variable(Symbol(var_name(vars[i]), "ˍT", k))) for
        i in eachindex(vars) for k in 1:(orders[i] - 1)
    ]
    states = vcat(vars, last.(lower))
    derivatives = Dict{Num,Num}(d(vars[i], time, k) => s for (i, k, s) in lower)
    highest = substitute_all(Num.(getfield.(eom.equations, :lhs)), derivatives)
    # the `k`-th derivative of `u` changes at the rate of the next, the highest by its equation
    rate(i, k) = k + 1 == orders[i] ? highest[i] : derivatives[d(vars[i], time, k + 1)]
    rates = vcat(
        Num[rate(i, 0) for i in eachindex(vars)], Num[rate(i, k) for (i, k, _) in lower]
    )
    rhs = real.(substitute_all(rates, fixed))
    parameters = collect(keys(sweep))
    functions = Tuple(sweep[parameter] for parameter in parameters)
    _, compiled! = Symbolics.build_function(
        rhs, states, parameters, time; expression=Val(false)
    )

    function f!(du, u, p, T)
        values = map(functions) do function_at_time
            return function_at_time(T)
        end
        compiled!(du, u, values, T)
        return nothing
    end

    initial = if isempty(u0)
        vcat(
            real.(initial_values(eom, fixed_parameters)) * (1 - perturb_initial),
            zeros(length(lower)),
        )
    else
        length(u0) == length(states) || throw(
            ArgumentError(
                "`u0` has $(length(u0)) values, but the state has $(length(states)): \
                the harmonic variables, then their kept derivatives, $(join(states, ", ")).",
            ),
        )
        u0
    end

    return ODEProblem(f!, initial, timespan; kwargs...)
end
