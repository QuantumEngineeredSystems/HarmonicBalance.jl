"""
    SteadyStateProblem

    Abstract type for steady state problems.
"""
abstract type SteadyStateProblem end

struct NoSpectrum end

"""
$(TYPEDEF)

Holds a set of algebraic equations describing the steady state of a system.

# Fields
$(TYPEDFIELDS)

#  Constructors
```julia
HomotopyContinuationProblem(
    eom::HarmonicEquation,
    swept::AbstractDict,
    fixed::AbstractDict;
    compile_jacobian::Bool=true,
    jacobian::AbstractJacobianMethod=ImplicitJacobian(),
)
```

By default (`ImplicitJacobian()`), the Jacobian is evaluated implicitly by solving the
numerical mass-matrix system at each steady state. Pass `jacobian=ADJacobian(AutoForwardDiff())`
(from `DifferentiationInterface`, with `ForwardDiff` loaded) to differentiate the harmonic
equations numerically instead. The symbolic rearranged Jacobian stored in `eom` is
not compiled by this constructor.
"""
mutable struct HomotopyContinuationProblem{ParType<:Number,Jac,Source,Spectrum} <:
               SteadyStateProblem
    "The harmonic variables to be solved for."
    variables::Vector{Num}
    "All symbols which are not the harmonic variables."
    parameters::Vector{Num}
    "The swept parameters in the homotopy."
    swept_parameters::OrderedDict{Num,Vector{ParType}}
    "The fixed parameters in the homotopy."
    fixed_parameters::OrderedDict{Num,ParType}
    "The input object for HomotopyContinuation.jl solver methods."
    system::HC.System
    """
    A compiled function evaluating the numerical Jacobian at a steady state.
    Its input contains the harmonic variables followed by the swept parameters.
    """
    jacobian::Jac
    """
    The system this `HomotopyContinuationProblem` was generated from, usually a
    `HarmonicEquation`, or `NoSource()` for a problem built from explicitly entered equations.
    Retrieve it with `QuestBase.source`.
    """
    source::Source
    "The spectrum that decides the stability of the steady states, see `stability_spectrum`."
    spectrum::Spectrum

    function HomotopyContinuationProblem(
        variables, parameters, swept::OrderedDict, fixed::OrderedDict{K,V}, system, jacobian
    ) where {K,V}
        spectrum = FirstOrderSpectrum(jacobian)
        return new{V,typeof(jacobian),NoSource,typeof(spectrum)}(
            variables, parameters, swept, fixed, system, jacobian, NoSource(), spectrum
        )
    end # without harmonic equations, for user-defined symbolic systems
    function HomotopyContinuationProblem(
        variables, parameters, swept::OrderedDict, fixed::OrderedDict{K,V}, system
    ) where {K,V}
        return new{V,JacobianFunction(ComplexF64),NoSource,NoSpectrum}(
            variables, parameters, swept, fixed, system
        )
    end # incomplete initialization, without a Jacobian
    function HomotopyContinuationProblem(
        variables,
        parameters,
        swept::OrderedDict,
        fixed::OrderedDict{K,V},
        system,
        jacobian,
        eom::T,
        spectrum,
    ) where {K,V,T}
        return new{V,typeof(jacobian),T,typeof(spectrum)}(
            variables, parameters, swept, fixed, system, jacobian, eom, spectrum
        )
    end
end

"""
The problem of the harmonic equations `eom` with its `jacobian`, whose steady states are
stable by the spectrum of `eom` at the fixed parameters.
"""
function HomotopyContinuationProblem(
    variables,
    parameters,
    swept::OrderedDict,
    fixed::OrderedDict,
    system,
    jacobian::Jac,
    eom::HarmonicEquation,
) where {Jac}
    spectrum = stability_spectrum(
        eom,
        jacobian,
        Num[variables; collect(keys(swept))],
        filter_duplicate_parameters(swept, fixed),
    )
    return HomotopyContinuationProblem(
        variables, parameters, swept, fixed, system, jacobian, eom, spectrum
    )
end

function build_problem(
    eom::HarmonicEquation,
    swept::OrderedDict{Num,Vector{T}},
    fixed::OrderedDict{Num,T},
    should_compile_jacobian::Bool,
    jacobian::AbstractJacobianMethod,
) where {T<:Number}
    S = HomotopyContinuation.System(eom)
    vars_new = declare_variables(eom)
    if should_compile_jacobian
        jac = compile_jacobian(eom, ComplexF64, swept, fixed, jacobian)
        return HomotopyContinuationProblem(
            vars_new, eom.parameters, swept, fixed, S, jac, eom
        )
    end
    return HomotopyContinuationProblem(vars_new, eom.parameters, swept, fixed, S)
end

@noinline function build_problem_non_float64(
    eom::HarmonicEquation,
    @nospecialize(T),
    raw_sw::OrderedDict{Num,Any},
    raw_fx::OrderedDict{Num,Any},
    compile_jacobian::Bool,
    jacobian::AbstractJacobianMethod,
)
    swept_p, fixed_p = promote_types_typed(T, raw_sw, raw_fx)
    return build_problem(eom, swept_p, fixed_p, compile_jacobian, jacobian)
end

"Constructor for the type `HomotopyContinuationProblem` (to be solved by HomotopyContinuation)
from a `HarmonicEquation`."
@noinline function HomotopyContinuationProblem(
    eom::HarmonicEquation,
    @nospecialize(swept::AbstractDict),
    @nospecialize(fixed::AbstractDict);
    compile_jacobian::Bool=true,
    jacobian::AbstractJacobianMethod=ImplicitJacobian(),
)
    raw_sw = to_ordered_dict(swept)
    raw_fx = to_ordered_dict(fixed)
    T = parameter_type(raw_sw, raw_fx)
    if T === Float64
        swept_p, fixed_p = promote_types_typed(Float64, raw_sw, raw_fx)
        return build_problem(eom, swept_p, fixed_p, compile_jacobian, jacobian)
    end
    return Base.invokelatest(
        build_problem_non_float64, eom, T, raw_sw, raw_fx, compile_jacobian, jacobian
    )
end

"A constructor for HomotopyContinuationProblem from explicitly entered equations, variables and parameters."
function HomotopyContinuationProblem(
    equations::Vector{Num},
    variables::Vector{Num},
    parameters::Vector{Num},
    swept::AbstractDict,
    fixed::AbstractDict,
)
    swept, fixed = promote_types(swept, fixed)
    vars_new = Num[declare_variable(string(var)) for var in variables]
    pars_new = Num[declare_variable(string(par)) for par in parameters]

    system = HomotopyContinuation.System(equations, vars_new, pars_new)
    J = build_slp_direct_jacobian(equations, vars_new, swept, fixed)
    return HomotopyContinuationProblem(vars_new, pars_new, swept, fixed, system, J)
end

Symbolics.get_variables(p::HomotopyContinuationProblem)::Vector{Num} = p.variables

function Base.show(io::IO, p::HomotopyContinuationProblem)
    println(io, length(HC.expressions(p.system)), " algebraic equations for steady states")
    println(io, "Variables: ", join(string.(p.variables), ", "))
    println(io, "Parameters: ", join(string.(p.parameters), ", "))
    return nothing
end

"""
$(TYPEDSIGNATURES)

Return the system `p` was generated from, usually a `HarmonicEquation`. Returns `NoSource()`
for problems built from explicitly entered equations, which carry no source system.
"""
QuestBase.source(p::HomotopyContinuationProblem) = p.source

"""
$(TYPEDSIGNATURES)

Return the type of the system `p` was generated from, or `NoSource` if it carries no source
system.
"""
function QuestBase.source_type(
    p::HomotopyContinuationProblem{P,J,Source}
) where {P,J,Source}
    return Source
end

"""
$(TYPEDSIGNATURES)

Return the `HarmonicEquation` behind `p`, or throw an informative error if `p` does not
retain one. `what` names the operation that needs it and is interpolated into the message.
"""
require_harmonic_equation(eom::HarmonicEquation, ::AbstractString) = eom
function require_harmonic_equation(::NoSource, what::AbstractString)
    return error(
        "Cannot $what: this problem was built out of explicitly entered equations, so it \
        does not retain the harmonic equations they describe."
    )
end
function require_harmonic_equation(p::SteadyStateProblem, what::AbstractString)
    return require_harmonic_equation(source(p), what)
end

"""
$(TYPEDSIGNATURES)

Return the lab frame `DifferentialEquation` `eom` was derived from, or throw an informative
error if `eom` was derived from something else. `what` names the operation that needs it and
is interpolated into the message.
"""
require_natural_equation(nat_eq::DifferentialEquation, ::AbstractString) = nat_eq
function require_natural_equation(nat_eq, what::AbstractString)
    return error(
        "Cannot $what: these harmonic equations were derived from a `$(typeof(nat_eq))` \
        rather than from a second order `DifferentialEquation` in the lab frame."
    )
end
function require_natural_equation(eom::HarmonicEquation, what::AbstractString)
    return require_natural_equation(source(eom), what)
end

# assume this order of variables in all compiled function (transform_solutions, Jacobians)
function free_symbols(p::HomotopyContinuationProblem)::Vector{Num}
    return cat(p.variables, collect(keys(p.swept_parameters)); dims=1)
end

function QuestBase.declare_variables(p::HomotopyContinuationProblem)
    out = Vector{Num}(undef, length(p.parameters) + length(p.variables))
    k = 0
    for x in p.parameters
        k += 1
        out[k] = declare_variable(string(x))
    end
    for x in p.variables
        k += 1
        out[k] = declare_variable(string(x))
    end
    return out
end

function check_fixed_and_sweep(
    eom::Union{HomotopyContinuationProblem,HarmonicEquation}, sweeps, fixed_parameters
)
    # Check if any of the variables are being fixed/swept
    var_by_name = Dict{String,Num}(var_name(v) => v for v in get_variables(eom))
    for dict in (fixed_parameters, sweeps), k in keys(dict)
        kname = var_name(k)
        if haskey(var_by_name, kname)
            var = var_by_name[kname]
            throw(
                ArgumentError(
                    "Parameter '$(var)' is a variable of the system and as such cannot be fixed
                nor swept. Please only provide system parameters.",
                ),
            )
        end
    end

    params = eom.parameters
    n_params = length(params)
    counts = zeros(Int, n_params)
    has_extra = false
    for dict in (sweeps, fixed_parameters), k in keys(dict)
        found = false
        for i in 1:n_params
            if isequal(k, params[i])
                counts[i] += 1
                found = true
                break
            end
        end
        found || (has_extra = true)
    end

    if any(==(0), counts)
        missing_params = [params[i] for i in 1:n_params if counts[i] == 0]
        throw(ArgumentError("Missing parameters: $(join(missing_params, ", "))"))
    end

    if any(>(1), counts)
        duplicate_params = [params[i] for i in 1:n_params if counts[i] > 1]
        throw(
            ArgumentError(
                "Parameters appear multiple times: $(join(duplicate_params, ", "))"
            ),
        )
    end

    if has_extra
        all_keys = Num[k for k in keys(sweeps)]
        for k in keys(fixed_parameters)
            push!(all_keys, k)
        end
        extra_params = setdiff(all_keys, params)
        throw(ArgumentError("Unknown parameters provided: $(join(extra_params, ", "))"))
    end

    return nothing
end

function unique_fixed_and_permutations(
    eom::Union{HomotopyContinuationProblem,HarmonicEquation}, sweeps, fixed_parameters
)
    check_fixed_and_sweep(eom, sweeps, fixed_parameters)

    # Create permutation for parameter ordering
    unique_fixed = filter_duplicate_parameters(sweeps, fixed_parameters)
    params = eom.parameters
    n_sweeps = length(sweeps)
    permutation = Vector{Int}(undef, length(params))
    for (pidx, par) in enumerate(params)
        pos = 0
        i = 0
        for k in keys(sweeps)
            i += 1
            if isequal(k, par)
                pos = i
                break
            end
        end
        if pos == 0
            i = n_sweeps
            for k in keys(fixed_parameters)
                i += 1
                if isequal(k, par)
                    pos = i
                    break
                end
            end
        end
        permutation[pidx] = pos
    end

    return unique_fixed, permutation
end
