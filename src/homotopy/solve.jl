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
    return _get_steady_states(prob, method, sorting, classification)
end

_result_im_tol(c::DefaultClassification) = c.im_tol
_result_im_tol(::AbstractClassification) = DEFAULT_IM_TOL
_method_run(m::SteadyStateMethod) = m.run
_method_run(m::AdaptiveSweep) = _method_run(m.method)
_method_verbose(m::SteadyStateMethod) = m.verbose
_method_verbose(m::AdaptiveSweep) = _method_verbose(m.method)

function _get_steady_states(
    prob::HomotopyContinuationProblem,
    method::SteadyStateMethod,
    sorting::AbstractSorting,
    classification::AbstractClassification,
)
    # make sure the variables are in our namespace to make them accessible later
    declare_variables(prob)

    swept_parameters = prob.swept_parameters
    fixed_parameters = prob.fixed_parameters

    unique_fixed, input_array = _prepare_input_params(
        prob, swept_parameters, fixed_parameters
    )
    im_tol = _result_im_tol(classification)
    run = _method_run(method)
    verbose = _method_verbose(method)
    verbose && @info "Find solutions"
    solutions, cert = _solve_solutions(prob, method, input_array, im_tol)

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
    _sort_solutions!(result, sorting, HC.show_progress(run))

    verbose && @info "Classify solutions"
    classify_solutions!(result, classification)

    return result
end

function _solve_eom_steady_states(
    eom::HarmonicEquation,
    method::SteadyStateMethod,
    swept::OrderedDict{Num,Vector{T}},
    fixed::OrderedDict{Num,T},
    sorting::AbstractSorting,
    classification::AbstractClassification,
) where {T<:Number}
    prob = _build_problem(eom, swept, fixed, true, ImplicitJacobian())
    return _get_steady_states(prob, method, sorting, classification)
end

function get_steady_states(
    eom::HarmonicEquation,
    method::SteadyStateMethod,
    @nospecialize(swept),
    @nospecialize(fixed);
    sorting::AbstractSorting=NearestSorting(),
    classification::AbstractClassification=DefaultClassification(),
)
    raw_sw = _to_ordered_dict(swept)
    raw_fx = _to_ordered_dict(fixed)
    T = parameter_type(raw_sw, raw_fx)
    if T === Float64
        swept_p, fixed_p = _promote_types_typed(Float64, raw_sw, raw_fx)
        return _solve_eom_steady_states(
            eom, method, swept_p, fixed_p, sorting, classification
        )
    elseif T === ComplexF64
        swept_p, fixed_p = _promote_types_typed(ComplexF64, raw_sw, raw_fx)
        return _solve_eom_steady_states(
            eom, method, swept_p, fixed_p, sorting, classification
        )
    else
        swept_p, fixed_p = _promote_types_typed(T, raw_sw, raw_fx)
        return _solve_eom_steady_states(
            eom, method, swept_p, fixed_p, sorting, classification
        )
    end
end

function get_steady_states(
    eom::HarmonicEquation,
    pairs::Union{Dict,OrderedDict};
    sorting::AbstractSorting=NearestSorting(),
    classification::AbstractClassification=DefaultClassification(),
)
    swept = filter(x -> length(x[2]) > 1, pairs)
    fixed = filter(x -> length(x[2]) == 1, pairs)
    return get_steady_states(eom, WarmUp(), swept, fixed; sorting, classification)
end

function get_steady_states(
    eom::HarmonicEquation,
    method::SteadyStateMethod,
    pairs::Union{Dict,OrderedDict};
    sorting::AbstractSorting=NearestSorting(),
    classification::AbstractClassification=DefaultClassification(),
)
    swept = filter(x -> length(x[2]) > 1, pairs)
    fixed = filter(x -> length(x[2]) == 1, pairs)
    return get_steady_states(eom, method, swept, fixed; sorting, classification)
end

function get_steady_states(
    eom::HarmonicEquation,
    @nospecialize(swept),
    @nospecialize(fixed);
    sorting::AbstractSorting=NearestSorting(),
    classification::AbstractClassification=DefaultClassification(),
)
    return get_steady_states(eom, WarmUp(), swept, fixed; sorting, classification)
end

function _solve_solutions(
    prob::HomotopyContinuationProblem,
    method::HomotopyContinuationMethod,
    input_array,
    im_tol::Float64=DEFAULT_IM_TOL,
)
    raw, cert = _solve_sweep(prob, method, input_array, im_tol)
    if raw isa Array{PhysicalPointSolutions} || all(isempty, raw)
        return raw, cert
    end
    return pad_solutions(raw), cert
end

function _solve_solutions(
    prob::HomotopyContinuationProblem,
    method::ContractiveReduction,
    input_array,
    ::Float64=DEFAULT_IM_TOL,
)
    return solve_contractive_sweep(prob, method, input_array)
end

function _solve_solutions(
    prob::HomotopyContinuationProblem,
    method::AdaptiveSweep,
    input_array,
    im_tol::Float64=DEFAULT_IM_TOL,
)
    return solve_adaptive_sweep(prob, method, input_array, im_tol)
end
