"""
    get_steady_states(
        prob::HomotopyContinuationProblem,
        method::SteadyStateMethod=WarmUp();
        sorting::AbstractSorting=NearestSorting(),
        classification::AbstractClassification=DefaultClassification(),
    )
    get_steady_states(
        eom::HarmonicEquation,
        [method::SteadyStateMethod=WarmUp()],
        swept,
        fixed;
        sorting::AbstractSorting=NearestSorting(),
        classification::AbstractClassification=DefaultClassification(),
    )

Solve `prob` (or `eom` over `swept` with `fixed` parameters held constant) using `method`
([`WarmUp`](@ref), [`Pointwise`](@ref), [`ContractiveReduction`](@ref), or
[`AdaptiveSweep`](@ref)).

Solver execution and coordinate options (`coordinates`, `executor`, `seed`, `show_progress`,
`compile`, `verbose`, `storage`) live on `method`; Jacobian evaluation strategy
(`ImplicitJacobian()` or `ADJacobian(backend)`) lives on [`HomotopyContinuationProblem`](@ref).

### Keyword arguments
- `sorting`: branch-sorting strategy ([`NearestSorting()`](@ref), [`HilbertSorting()`](@ref),
  or [`NoSorting()`](@ref)).
- `classification`: solution classification strategy
  ([`DefaultClassification()`](@ref) or [`NoClassification()`](@ref)).
"""
function get_steady_states(
    prob::HomotopyContinuationProblem,
    method::SteadyStateMethod=WarmUp();
    sorting::AbstractSorting=NearestSorting(),
    classification::AbstractClassification=DefaultClassification(),
)
    return solve_steady_states_problem(prob, method, sorting, classification)
end

result_im_tol(c::DefaultClassification) = c.im_tol
result_im_tol(::AbstractClassification) = DEFAULT_IM_TOL
method_run_settings(m::SteadyStateMethod) = m.run
method_run_settings(m::AdaptiveSweep) = method_run_settings(m.method)
method_verbose(m::SteadyStateMethod) = m.verbose
method_verbose(m::AdaptiveSweep) = method_verbose(m.method)

function solve_steady_states_problem(
    prob::HomotopyContinuationProblem,
    method::SteadyStateMethod,
    sorting::AbstractSorting,
    classification::AbstractClassification,
)
    swept_parameters = prob.swept_parameters
    fixed_parameters = prob.fixed_parameters

    unique_fixed, input_array = prepare_input_parameters(
        prob, swept_parameters, fixed_parameters
    )
    im_tol = result_im_tol(classification)
    run = method_run_settings(method)
    verbose = method_verbose(method)
    verbose && @info "Find solutions"
    solutions, cert = solve_solutions(prob, method, input_array, im_tol)

    result = Result(
        solutions,
        swept_parameters,
        unique_fixed,
        prob,
        Dict{String,Array{BitVector,ndims(solutions)}}(),
        zeros(Int64, size(solutions)...),
        prob.jacobian,
        HC.seed(run),
        im_tol,
        cert,
    )

    verbose && @info "Sort solutions"
    sort_solution_array!(result, sorting, HC.show_progress(run))

    verbose && @info "Classify solutions"
    classify_solutions!(result, classification)

    return result
end

@noinline function solve_eom_steady_states(
    eom::HarmonicEquation,
    method::SteadyStateMethod,
    swept::OrderedDict{Num,Vector{T}},
    fixed::OrderedDict{Num,T},
    sorting::AbstractSorting,
    classification::AbstractClassification,
) where {T<:Number}
    prob = build_problem(eom, swept, fixed, true, ImplicitJacobian())
    return solve_steady_states_problem(prob, method, sorting, classification)
end

@noinline function solve_eom_non_float64(
    eom::HarmonicEquation,
    method::SteadyStateMethod,
    @nospecialize(T),
    raw_sw::OrderedDict{Num,Any},
    raw_fx::OrderedDict{Num,Any},
    sorting::AbstractSorting,
    classification::AbstractClassification,
)
    swept_p, fixed_p = promote_types_typed(T, raw_sw, raw_fx)
    return solve_eom_steady_states(eom, method, swept_p, fixed_p, sorting, classification)
end

@noinline function get_steady_states(
    eom::HarmonicEquation,
    method::SteadyStateMethod,
    @nospecialize(swept),
    @nospecialize(fixed);
    sorting::AbstractSorting=NearestSorting(),
    classification::AbstractClassification=DefaultClassification(),
)
    raw_sw = to_ordered_dict(swept)
    raw_fx = to_ordered_dict(fixed)
    T = parameter_type(raw_sw, raw_fx)
    if T === Float64
        swept_p, fixed_p = promote_types_typed(Float64, raw_sw, raw_fx)
        return solve_eom_steady_states(
            eom, method, swept_p, fixed_p, sorting, classification
        )
    end
    return Base.invokelatest(
        solve_eom_non_float64, eom, method, T, raw_sw, raw_fx, sorting, classification
    )
end

function split_parameter_pairs(pairs::Union{Dict,OrderedDict})
    return filter(x -> length(x[2]) > 1, pairs), filter(x -> length(x[2]) == 1, pairs)
end

@noinline function get_steady_states(
    eom::HarmonicEquation,
    pairs::Union{Dict,OrderedDict};
    sorting::AbstractSorting=NearestSorting(),
    classification::AbstractClassification=DefaultClassification(),
)
    return get_steady_states(eom, WarmUp(), pairs; sorting, classification)
end

@noinline function get_steady_states(
    eom::HarmonicEquation,
    method::SteadyStateMethod,
    pairs::Union{Dict,OrderedDict};
    sorting::AbstractSorting=NearestSorting(),
    classification::AbstractClassification=DefaultClassification(),
)
    swept, fixed = split_parameter_pairs(pairs)
    return get_steady_states(eom, method, swept, fixed; sorting, classification)
end

@noinline function get_steady_states(
    eom::HarmonicEquation,
    @nospecialize(swept),
    @nospecialize(fixed);
    sorting::AbstractSorting=NearestSorting(),
    classification::AbstractClassification=DefaultClassification(),
)
    return get_steady_states(eom, WarmUp(), swept, fixed; sorting, classification)
end

function solve_solutions(
    prob::HomotopyContinuationProblem,
    method::HomotopyContinuationMethod,
    input_array,
    im_tol::Float64=DEFAULT_IM_TOL,
)
    raw, cert = solve_sweep(prob, method, input_array, im_tol)
    if raw isa Array{PhysicalPointSolutions} || all(isempty, raw)
        return raw, cert
    end
    return pad_solutions(raw), cert
end

function solve_solutions(
    prob::HomotopyContinuationProblem,
    method::ContractiveReduction,
    input_array,
    ::Float64=DEFAULT_IM_TOL,
)
    return solve_contractive_sweep(prob, method, input_array)
end

function solve_solutions(
    prob::HomotopyContinuationProblem,
    method::AdaptiveSweep,
    input_array,
    im_tol::Float64=DEFAULT_IM_TOL,
)
    return solve_adaptive_sweep(prob, method, input_array, im_tol)
end
