module ModelingToolkitBaseExt

using DocStringExtensions: TYPEDSIGNATURES

using QuestBase: is_rearranged, rearrange_standard

using HarmonicBalance:
    HarmonicEquation, get_variables, DifferentialEquation, get_independent_variables
using HarmonicBalance: first_order_transform!
using Symbolics: simplify, Equation, substitute, Num, expand, arguments, wrap
using SymbolicUtils: unwrap
using ModelingToolkitBase:
    ModelingToolkitBase,
    System,
    ODEProblem,
    unknowns,
    @parameters,
    @mtkcompile,
    @independent_variables

swapsides(eq::Equation) = Equation(eq.rhs, eq.lhs)

"""
    varmap_to_dict(p)

Normalise a variable map into a `Dict`. Accepts anything holding symbolic pairs:
a `Dict`, a `Vector` or `Tuple` of pairs, or a `NamedTuple`.
"""
varmap_to_dict(p::AbstractDict) = p
varmap_to_dict(p::NamedTuple) = Dict(k => v for (k, v) in pairs(p))
function varmap_to_dict(p)
    applicable(iterate, p) && all(x -> x isa Pair, p) && return Dict(p)
    return throw(
        ArgumentError(
            "expected the parameters to be a map of symbolic variables to values, " *
            "e.g. a Dict, or a Vector or Tuple of pairs. Got a $(typeof(p)).",
        ),
    )
end

function declare_parameter(var::Num)
    var_sym = Symbol(var)
    return only(@parameters $var_sym)
end

@doc """
$(TYPEDSIGNATURES)

Creates a `ModelingToolkitBase.System` from a `HarmonicEquation`.

### Example
```julia
using ModelingToolkitBase

@variables α ω ω0 F γ t x(t)
diff_eq = DifferentialEquation(
    d(x, t, 2) + ω0^2 * x + α * x^3 + γ * d(x, t) ~ F * cos(ω * t), x
)
add_harmonic!(diff_eq, x, ω) #
harmonic_eq = get_harmonic_equations(diff_eq)

sys = System(harmonic_eq)
param = Dict(α => 1.0, ω0 => 1.1, F => 0.01, γ => 0.01, ω => 1.1)
u0 = Dict(unknowns(sys) .=> [1.0, 0.0])
ODEProblem(sys, merge(u0, param), (0, 100); jac=true)
SteadyStateProblem(sys, merge(u0, param); jac=true)
```
"""
function ModelingToolkitBase.System(eom::HarmonicEquation)
    if !is_rearranged(eom) # check if time-derivatives of the variable are on the right hand side
        eom = rearrange_standard(eom)
    end

    vars = get_variables(eom)
    slow_times = arguments.(unwrap.(vars))
    all(isone.(length.(slow_times))) ||
        throw(ArgumentError("Only one argument for each variable is allowed."))
    slow_time = unique(first.(slow_times))
    isone(length(slow_time)) ||
        throw(ArgumentError("All variables must depend on the same independent variable."))
    time_name = Symbol(first(slow_time))
    slow_time_ivp = only(@independent_variables $time_name)

    # we have the replace the param made with @variables with the ones made with @parameters
    par_names = declare_parameter.(eom.parameters)

    eqs = deepcopy(eom.equations)
    eqs = swapsides.(eqs)
    eqs = simplify.(expand.(eqs))
    eqs = substitute(eqs, Dict(zip(eom.parameters, par_names)))

    # ∨ mtk v10 need @mtkcompile
    @mtkcompile sys = System(eqs, slow_time_ivp, vars, par_names)
    return sys
end

@doc """
$(TYPEDSIGNATURES)

Creates a `ModelingToolkitBase.System` from a `DifferentialEquation`.

### Example
```julia
using ModelingToolkitBase

@variables α ω ω0 F γ t x(t)
diff_eq = DifferentialEquation(
    d(x, t, 2) + ω0^2 * x + α * x^3 + γ * d(x, t) ~ F * cos(ω * t), x
)
sys = System(diff_eq)

param = Dict(α => 1.0, ω0 => 1.1, F => 0.01, γ => 0.01, ω => 1.1)
u0 = Dict(unknowns(sys) .=> [1.0, 0.0])
ODEProblem(sys, merge(u0, param), (0, 100))
```
"""
function ModelingToolkitBase.System(diff_eq::DifferentialEquation)
    diff_eq = deepcopy(diff_eq)
    times = get_independent_variables(diff_eq)
    isone(length(times)) || throw(ArgumentError("Only one independent variable allowed."))
    first_order_transform!(diff_eq, only(times))
    time_name = Symbol(only(times))
    iv = only(@independent_variables $time_name)

    eqs = collect(values(diff_eq.equations))
    vars = get_variables(diff_eq)

    diff_eq_sym = collect(Iterators.flatten(get_variables.(getfield.(eqs, :rhs))))
    param_undeclared = setdiff(setdiff(wrap.(diff_eq_sym), vars), iv)
    params = declare_parameter.(param_undeclared)

    eqs = substitute(eqs, Dict(zip(param_undeclared, params)))

    @mtkcompile sys = System(eqs, iv, vars, params)

    return sys
end

@doc """
$(TYPEDSIGNATURES)

Creates a `ModelingToolkitBase.ODEProblem` from a `DifferentialEquation`. For a
`HarmonicEquation`, `ODEProblem` is defined by HarmonicSteadyState; to use ModelingToolkit,
build the problem from its `System(eom)`.

The parameters `p` can be any map of symbolic variables to values: a `Dict`, or a
`Vector` or `Tuple` of pairs. Whether the generated function is in-place is set with
the `in_place` keyword or, equivalently, with the `ODEProblem{iip}` type parameter.
The entries of `u0` follow `unknowns(System(eom))`; a raw higher-order system includes
the lowered derivative states in that order.

### Example
```julia
using ModelingToolkitBase, StaticArrays

@variables α ω ω0 F γ t x(t)
diff_eq = DifferentialEquation(
    d(x, t, 2) + ω0^2 * x + α * x^3 + γ * d(x, t) ~ F * cos(ω * t), x
)

param = (α => 1.0, ω0 => 1.1, F => 0.01, γ => 0.01, ω => 1.1)

# in place (most performant for large systems)
ODEProblem(diff_eq, [1.0, 0.0], (0, 100), param)

# out of place (most performant for small systems with StaticArrays)
ODEProblem(
    diff_eq, [1.0, 0.0], (0, 100), param;
    in_place=false, u0_constructor=x -> SVector(x...)
)

# the in-placeness can also be set with a type parameter
ODEProblem{false}(diff_eq, [1.0, 0.0], (0, 100), param)
```

"""
function ModelingToolkitBase.ODEProblem(
    eom::DifferentialEquation, u0, tspan::Tuple, p; in_place::Bool=true, kwargs...
)
    sys = System(eom)
    u0_map = isempty(u0) ? Dict{Any,Any}() : Dict{Any,Any}(unknowns(sys) .=> u0)
    dict = merge(u0_map, varmap_to_dict(p))
    if !in_place # out-of-place
        prob = ODEProblem{false}(sys, dict, tspan; jac=true, kwargs...)
    else # in-place
        prob = ODEProblem{true}(sys, dict, tspan; jac=true, kwargs...)
    end # compute jacobian for performance
    return prob
end

function ModelingToolkitBase.ODEProblem{iip}(
    eom::DifferentialEquation, u0, tspan::Tuple, p; in_place::Bool=iip, kwargs...
) where {iip}
    in_place == iip || throw(
        ArgumentError("Conflicting `in_place=$in_place` keyword for `ODEProblem{$iip}`."),
    )
    return ODEProblem(eom, u0, tspan, p; in_place=iip, kwargs...)
end

end # module
