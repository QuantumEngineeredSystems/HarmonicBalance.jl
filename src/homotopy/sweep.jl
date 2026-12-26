"""
Reorder EACH ELEMENT of `a` to match the index permutation `order`.
If length(order) < length(array), the remaining positions are kept.
"""
function _reorder_nested(a::Array, order::Vector{Int})
    a[1] isa Union{Array,BitVector} || return a
    n = length(a[1])
    ord = if length(order) < n
        full = Vector{Int}(undef, n)
        copyto!(full, 1, order, 1, length(order))
        pos = length(order)
        for i in 1:n
            if !(i in order)
                pos += 1
                full[pos] = i
            end
        end
        full
    else
        order
    end
    is_id = true
    @inbounds for i in 1:n
        if ord[i] != i
            is_id = false
            break
        end
    end
    is_id && return a
    out = similar(a)
    @inbounds for i in eachindex(a, out)
        out[i] = a[i][ord]
    end
    return out
end

"""
prepares an input vector to be parsed to the 2D phase diagram with parameters
to sweep and kwargs
"""
function _prepare_input_params(
    prob::HomotopyContinuationProblem, sweeps::OrderedDict, fixed_parameters::OrderedDict
)
    unique_fixed, permutation = unique_fixed_and_permutations(
        prob, sweeps, fixed_parameters
    )
    input_array = _build_parameter_grid(sweeps, fixed_parameters, permutation)
    return unique_fixed, input_array
end

"""
Random complex start parameters for the warm-up, sampled in a full-dimensional complex
neighborhood around the sweep midpoint: each non-zero parameter is perturbed by a random
complex offset of relative magnitude `0.125` to `0.25`. This avoids every real discriminant
hypersurface with probability 1 while keeping the start system well-conditioned and close to
the target sweep. Parameters that are identically zero across the sweep stay zero so
homotopies remain on the exact subspace and avoid unnecessary paths to infinity.
"""
function random_start_parameters(
    parameter_values::AbstractArray{<:AbstractVector},
    rng::Random.AbstractRNG=Random.default_rng(),
)
    example = first(parameter_values)
    T = complex(eltype(example))
    out = Vector{T}(undef, length(example))
    mid = parameter_values[cld(length(parameter_values), 2)]
    for i in eachindex(example)
        magnitude = maximum(p -> abs(p[i]), parameter_values)
        if iszero(magnitude)
            out[i] = zero(T)
        else
            base = abs(mid[i]) < 0.1 * magnitude ? T(magnitude) : T(mid[i])
            out[i] = base * (1 + 0.25 * cis(2π * rand(rng)) * (0.5 + 0.5 * rand(rng)))
        end
    end
    return out
end

function _log_hc_diagnostics(res::HC.Result, stage::AbstractString)
    stats = HC.statistics(res)
    if stats.failed > 0 || stats.coincident_paths > 0
        @warn "$stage had tracking issues (failed=$(stats.failed), " *
            "coincident_paths=$(stats.coincident_paths), seed=$(stats.seed))."
    end
    return nothing
end

_worker_count(::HC.SerialExecutor, ::Int) = 1
_worker_count(exec::HC.ThreadedExecutor, n::Int) = min(exec.ntasks, n)
_worker_count(::HC.AbstractExecutor, n::Int) = min(Threads.nthreads(), n)

function _check_zero_chunk!(
    raw_solutions, sys::HC.System, parameter_values, lo::Int, hi::Int
)
    cache = HC.NewtonCache(sys)
    zero_x = zeros(ComplexF64, HC.nvariables(sys))
    for i in lo:hi
        sols = raw_solutions[i]
        has_zero = false
        for s in sols
            if !isempty(s) && maximum(abs, s) <= 1e-6
                has_zero = true
                break
            end
        end
        has_zero && continue

        p = parameter_values[i]
        r0 = HC.evaluate(sys, zero_x, p)
        maximum(abs, r0; init=0.0) <= 1e-6 || continue

        nr = HC.newton(cache, zero_x, p; atol=1e-12, rtol=1e-12, max_iters=5)
        if HC.is_success(nr)
            sol = HC.solution(nr)
            if !isempty(sol) && maximum(abs, sol) <= 1e-12
                c = cond(cache)
                if isfinite(c) && c < 1e12
                    push!(sols, sol)
                end
            end
        end
    end
    return nothing
end

function _check_zero!(
    raw_solutions, sys::HC.System, parameter_values, exec::HC.AbstractExecutor
)
    n = length(parameter_values)
    n == 0 && return nothing
    nt = _worker_count(exec, n)
    if nt <= 1
        _check_zero_chunk!(raw_solutions, sys, parameter_values, 1, n)
        return nothing
    end
    old_blas = BLAS.get_num_threads()
    BLAS.set_num_threads(1)
    try
        Threads.@threads for tid in 1:nt
            lo = div((tid - 1) * n, nt) + 1
            hi = div(tid * n, nt)
            _check_zero_chunk!(raw_solutions, sys, parameter_values, lo, hi)
        end
    finally
        BLAS.set_num_threads(old_blas)
    end
    return nothing
end

function _solve_start_system(
    problem::HomotopyContinuationProblem,
    sys::HC.System,
    method::Monodromy,
    start_parameters::Vector{ComplexF64},
    run::HC.RunSettings,
    ::HC.CompileMode.T,
    ::AbstractCoordinates,
)
    frozen_fixed, swept_transc = _transcendental_param_indices(problem)
    if !isempty(swept_transc)
        names = join(string.(problem.parameters[swept_transc]), ", ")
        @warn "Swept transcendental parameter(s) ($names) detected in Monodromy; " *
            "complex parameter loops can overflow `cos`/`sin`/`exp`. Consider " *
            "`Polyhedral()` or custom `parameter_sampler`."
    end
    sampler = _MaskedParameterSampler(method.parameter_sampler, frozen_fixed)

    p0 = if isempty(method.start_parameters)
        p = copy(start_parameters)
        # Keep fixed transcendental parameters at their exact real value to avoid overflow.
        for i in frozen_fixed
            par = problem.parameters[i]
            if haskey(problem.fixed_parameters, par)
                p[i] = ComplexF64(problem.fixed_parameters[par])
            end
        end
        p
    else
        method.start_parameters
    end

    rng = Random.MersenneTwister(HC.seed(run))
    seeds = if isempty(method.start_solutions)
        _find_monodromy_seeds(sys, p0, rng)
    else
        method.start_solutions
    end

    if !isempty(seeds)
        _validate_group_actions(sys, method.group_actions, seeds, p0)
        mono_res = _solve_monodromy_seeded(sys, method, seeds, p0, sampler, run)
    else
        mono_res = _solve_monodromy_unseeded(sys, method, sampler, run)
    end
    _log_monodromy_diagnostics(mono_res)

    p_used = ComplexF64.(HC.base_point(mono_res))
    sols = HC.solutions(mono_res)
    if !isempty(method.group_actions) && isempty(seeds)
        _validate_group_actions(sys, method.group_actions, sols, p_used)
    end
    if method.equivalence_classes && !isempty(method.group_actions)
        sols = _expand_group_orbits(sols, method.group_actions, HC.nvariables(sys))
    end
    return sols, p_used
end

function _solve_start_system(
    ::HomotopyContinuationProblem,
    sys::HC.System,
    alg::HC.TotalDegree,
    start_parameters::Vector{ComplexF64},
    run::HC.RunSettings,
    ::HC.CompileMode.T,
    ::AbstractCoordinates,
)
    fixed_sys = HC.FixedParameterSystem(sys, start_parameters)
    res = HC.solve(
        fixed_sys,
        alg;
        executor=HC.executor(run),
        seed=HC.seed(run),
        show_progress=HC.show_progress(run),
    )
    _log_hc_diagnostics(res, "WarmUp TotalDegree")
    return HC.solutions(res), start_parameters
end

function _solve_start_system(
    problem::HomotopyContinuationProblem,
    ::HC.System,
    alg::HC.Polyhedral,
    start_parameters::Vector{ComplexF64},
    run::HC.RunSettings,
    compile::HC.CompileMode.T,
    coordinates::AbstractCoordinates,
)
    fixed_sys = HC.fix_parameters(problem.system, start_parameters)
    wt = _wirtinger_transform(problem, coordinates)
    poly_sys, used_wirtinger = _apply_wirtinger(fixed_sys, wt, coordinates)
    compiled_poly = _compile_system(poly_sys, compile, HC.executor(run))
    res = HC.solve(
        compiled_poly,
        alg;
        executor=HC.executor(run),
        seed=HC.seed(run),
        show_progress=HC.show_progress(run),
    )
    _log_hc_diagnostics(res, "WarmUp Polyhedral")
    sols = HC.solutions(res)
    used_wirtinger && _from_wirtinger!(sols, wt)
    return sols, start_parameters
end

struct _SweepResultCollector
    failed::Threads.Atomic{Int}
    coincident::Threads.Atomic{Int}
end

function (c::_SweepResultCollector)(r::HC.Result, _)
    stats = HC.statistics(r)
    stats.failed > 0 && Threads.atomic_add!(c.failed, stats.failed)
    stats.coincident_paths > 0 && Threads.atomic_add!(c.coincident, stats.coincident_paths)
    return HC.solutions(r)
end

"Uses HomotopyContinuation to solve `problem` at specified `parameter_values`."
function _solve_sweep(
    problem::HomotopyContinuationProblem, method::WarmUp, parameter_values
)
    run = method.run
    compile = method.compile
    coordinates = method.coordinates
    exec = HC.executor(run)
    sys = _compile_system(problem.system, compile, exec)
    rng = Random.MersenneTwister(HC.seed(run))

    start_parameters = if isempty(method.start_parameters)
        p = ComplexF64.(random_start_parameters(parameter_values, rng))
        # Preserve equal parameter columns (e.g. symmetric site frequencies) when
        # monodromy uses symmetry group actions.
        if method.start_method isa Monodromy && !isempty(method.start_method.group_actions)
            for i in eachindex(p)
                for j in 1:(i - 1)
                    if all(pv -> pv[i] == pv[j], parameter_values)
                        p[i] = p[j]
                        break
                    end
                end
            end
        end
        p
    else
        method.start_parameters
    end

    start_sols, p_start = _solve_start_system(
        problem, sys, method.start_method, start_parameters, run, compile, coordinates
    )

    targets_vec = vec(parameter_values)
    collector = _SweepResultCollector(Threads.Atomic{Int}(0), Threads.Atomic{Int}(0))
    sweep_alg = HC.ParameterSweep(
        start_sols,
        p_start => targets_vec;
        transform_result=collector,
        tracker_options=tracker(method),
        endgame_options=endgame(method),
    )
    raw_vec = HC.solve(
        sys,
        sweep_alg;
        executor=exec,
        seed=HC.seed(run),
        show_progress=HC.show_progress(run),
    )
    if collector.failed[] > 0 || collector.coincident[] > 0
        @warn "ParameterSweep had tracking issues across targets " *
            "(failed=$(collector.failed[]), coincident_paths=$(collector.coincident[]), " *
            "seed=$(HC.seed(run)))."
    end

    raw_solutions = reshape(raw_vec, size(parameter_values)...)
    if method.check_zero
        _check_zero!(raw_solutions, sys, parameter_values, exec)
    end

    return raw_solutions
end

function _point_system(
    sys::HC.System, ::HC.TotalDegree, p, ::HC.CompileMode.T, ::HC.AbstractExecutor
)
    return HC.FixedParameterSystem(sys, p)
end
function _point_system(
    sys::HC.System,
    ::HC.AbstractStartSystemAlgorithm,
    p,
    compile::HC.CompileMode.T,
    exec::HC.AbstractExecutor,
)
    return _compile_system(HC.fix_parameters(sys, p), compile, exec)
end

"Uses HomotopyContinuation to solve `problem` pointwise at specified `parameter_values`."
function _solve_sweep(
    problem::HomotopyContinuationProblem, method::Pointwise, parameter_values
)
    alg = method.start_method
    run = method.run
    compile = method.compile
    coordinates = method.coordinates
    exec = HC.executor(run)
    sys = if alg isa HC.TotalDegree
        _compile_system(problem.system, compile, exec)
    else
        problem.system
    end
    wt = if alg isa HC.Polyhedral
        _wirtinger_transform(problem, coordinates)
    else
        WirtingerTransform(Tuple{Int,Int}[])
    end
    polish_cache = isempty(wt.pairs) ? nothing : HC.NewtonCache(problem.system)
    result_full = Vector{Vector{Vector{ComplexF64}}}(undef, length(parameter_values))
    bar = if HC.show_progress(run)
        Progress(
            length(parameter_values);
            dt=1,
            desc="Solving via $(nameof(typeof(alg))) homotopy ...",
            barlen=50,
        )
    else
        nothing
    end
    total_failed = 0
    total_coincident = 0
    for i in eachindex(parameter_values)
        p = parameter_values[i]
        isnothing(bar) || ProgressMeter.next!(bar)
        if alg isa HC.Polyhedral && !isempty(wt.pairs)
            fixed_sys = HC.fix_parameters(sys, p)
            poly_sys, used_wirtinger = _apply_wirtinger(fixed_sys, wt, coordinates)
            point_sys = _compile_system(poly_sys, compile, exec)
            res = HC.solve(
                point_sys, alg; executor=exec, seed=HC.seed(run), show_progress=false
            )
            stats = HC.statistics(res)
            total_failed += stats.failed
            total_coincident += stats.coincident_paths
            sols = HC.solutions(res)
            if used_wirtinger
                _from_wirtinger!(sols, wt)
                isnothing(polish_cache) || _polish_solutions!(sols, polish_cache, p)
            end
            result_full[i] = sols
        else
            point_sys = _point_system(sys, alg, p, compile, exec)
            res = HC.solve(
                point_sys, alg; executor=exec, seed=HC.seed(run), show_progress=false
            )
            stats = HC.statistics(res)
            total_failed += stats.failed
            total_coincident += stats.coincident_paths
            result_full[i] = HC.solutions(res)
        end
    end
    if total_failed > 0 || total_coincident > 0
        @warn "Pointwise $(nameof(typeof(alg))) sweep had tracking issues " *
            "(failed=$total_failed, coincident_paths=$total_coincident, seed=$(HC.seed(run)))."
    end

    return reshape(result_full, size(parameter_values)...)
end

"Add `padding_value` to `solutions` in case their number changes in parameter space."
function pad_solutions(solutions::Solutions(T); padding_value=NaN) where {T}
    max_N = maximum(length, solutions)
    all(s -> length(s) == max_N, solutions) && return solutions
    first_nonempty = findfirst(!isempty, solutions)
    nvars = length(solutions[first_nonempty][1])
    pad_vec = fill(convert(T, padding_value), nvars)
    padded_solutions = similar(solutions)
    for i in eachindex(solutions)
        s = solutions[i]
        if length(s) < max_N
            padded = Vector{Vector{T}}(undef, max_N)
            copyto!(padded, 1, s, 1, length(s))
            for k in (length(s) + 1):max_N
                padded[k] = copy(pad_vec)
            end
            padded_solutions[i] = padded
        else
            padded_solutions[i] = s
        end
    end
    return padded_solutions
end

function newton(prob::HomotopyContinuationProblem, soln::OrderedDict)
    vars = substitute_all(prob.variables, soln)
    pars = substitute_all(prob.parameters, soln)

    return HC.newton(prob.system, vars, pars)
end

"""
    newton(res::Result, soln::OrderedDict)
    newton(res::Result; branch, index)

Run a newton solver on `prob::HomotopyContinuationProblem` starting from the solution `soln` (indexable by `branch` and `index`).
Any variables/parameters not present in `soln` are set to zero.
"""
newton(res::Result, soln::OrderedDict) = newton(res.problem, soln)
newton(res::Result; branch, index) = newton(res, res[index][branch])
