"""
    get_steady_states(
        prob::HomotopyContinuationProblem,
        method=WarmUp();
        executor=HomotopyContinuation.ThreadedExecutor(),
        seed=0xd8e5d8df,
        compile=HomotopyContinuation.CompileMode.INTERPRETED,
        coordinates=AUTO_COORDINATES,
        show_progress=true,
        sorting=:nearest,
        classify_default=true,
        verbose=false,
    )

Solves `prob` with `method` (`WarmUp`, `TotalDegree`, or `Polyhedral`) over the ranges
specified by `swept_parameters`, keeping `fixed_parameters` constant.

### Keyword arguments
- `executor`: `HomotopyContinuation.AbstractExecutor` used for path tracking (default:
  `ThreadedExecutor()`).
- `seed`: integer seed in `0:typemax(UInt32)` passed to `HomotopyContinuation.RunSettings`
  and used for local random draws without mutating global RNG state.
- `compile`: `HomotopyContinuation.CompileMode.T` (`INTERPRETED`, `COMPILED`, or
  `COMPILED_ALL`). Ignored on `GPUExecutor`, which compiles device kernels directly.
- `coordinates`: [`CoordinateMode`](@ref) consulted by `Polyhedral` fiber solves (default:
  `AUTO_COORDINATES`).
- `show_progress`: indicate whether a progress bar should be displayed.
- `sorting`: branch-sorting strategy (`:nearest`, `:hilbert`, or `:none`).
- `classify_default`: if `true`, run the default solution classification.
- `jacobian_backend`: when constructing a problem from a `HarmonicEquation`, use an
  ADTypes backend such as `AutoForwardDiff()` to differentiate the harmonic equations.
"""
function get_steady_states(
    prob::HomotopyContinuationProblem,
    method::_SteadyStateSolver=WarmUp();
    executor::HC.AbstractExecutor=HC.ThreadedExecutor(),
    seed::Integer=DEFAULT_SEED,
    compile::HC.CompileMode.T=HC.CompileMode.INTERPRETED,
    coordinates::CoordinateMode=AUTO_COORDINATES,
    show_progress::Bool=true,
    sorting::Symbol=:nearest,
    classify_default::Bool=true,
    verbose::Bool=false,
)
    run = HC.RunSettings(; executor, seed, show_progress)
    return _get_steady_states(
        prob, method, run, compile, coordinates, sorting, classify_default, verbose
    )
end

function _get_steady_states(
    prob::HomotopyContinuationProblem,
    method::Monodromy,
    run::HC.RunSettings{E},
    compile::HC.CompileMode.T,
    coordinates::CoordinateMode,
    sorting::Symbol,
    classify_default::Bool,
    verbose::Bool,
) where {E<:HC.AbstractExecutor}
    return _get_steady_states(
        prob, WarmUp(method), run, compile, coordinates, sorting, classify_default, verbose
    )
end

function _get_steady_states(
    prob::HomotopyContinuationProblem,
    method::_SteadyStateSolver,
    run::HC.RunSettings{E},
    compile::HC.CompileMode.T,
    coordinates::CoordinateMode,
    sorting::Symbol,
    classify_default::Bool,
    verbose::Bool,
) where {E<:HC.AbstractExecutor}
    # make sure the variables are in our namespace to make them accessible later
    declare_variables(prob)

    swept_parameters = prob.swept_parameters
    fixed_parameters = prob.fixed_parameters

    unique_fixed, input_array = _prepare_input_params(
        prob, swept_parameters, fixed_parameters
    )
    verbose && @info "Find solutions"
    solutions = get_solutions(prob, method, input_array, run, compile, coordinates)

    result = Result(
        solutions,
        swept_parameters,
        unique_fixed,
        prob,
        Dict{String,Array{BitVector,ndims(solutions)}}(),
        zeros(Int64, size(solutions)...),
        prob.jacobian,
        HC.seed(run),
    )

    verbose && @info "Sort solutions"
    if sorting != :none
        _sort_solutions!(result, sorting, HC.show_progress(run))
    end

    verbose && @info "Classify solutions"
    classify_default ? _classify_default!(result) : nothing

    return result
end

function _solve_eom_steady_states(
    eom::HarmonicEquation,
    method::_SteadyStateSolver,
    swept::OrderedDict{Num,Vector{T}},
    fixed::OrderedDict{Num,T},
    jacobian_backend,
    run::HC.RunSettings{E},
    compile::HC.CompileMode.T,
    coordinates::CoordinateMode,
    sorting::Symbol,
    classify_default::Bool,
    verbose::Bool,
) where {T<:Number,E<:HC.AbstractExecutor}
    prob = _build_problem(eom, swept, fixed, true, jacobian_backend)
    return _get_steady_states(
        prob, method, run, compile, coordinates, sorting, classify_default, verbose
    )
end

function get_steady_states(
    eom::HarmonicEquation,
    method::_SteadyStateSolver,
    @nospecialize(swept),
    @nospecialize(fixed);
    jacobian_backend=nothing,
    executor::HC.AbstractExecutor=HC.ThreadedExecutor(),
    seed::Integer=DEFAULT_SEED,
    compile::HC.CompileMode.T=HC.CompileMode.INTERPRETED,
    coordinates::CoordinateMode=AUTO_COORDINATES,
    show_progress::Bool=true,
    sorting::Symbol=:nearest,
    classify_default::Bool=true,
    verbose::Bool=false,
)
    raw_sw = _to_ordered_dict(swept)
    raw_fx = _to_ordered_dict(fixed)
    T = parameter_type(raw_sw, raw_fx)
    run = HC.RunSettings(; executor, seed, show_progress)
    if T === Float64
        swept_p, fixed_p = _promote_types_typed(Float64, raw_sw, raw_fx)
        return _solve_eom_steady_states(
            eom,
            method,
            swept_p,
            fixed_p,
            jacobian_backend,
            run,
            compile,
            coordinates,
            sorting,
            classify_default,
            verbose,
        )
    elseif T === ComplexF64
        swept_p, fixed_p = _promote_types_typed(ComplexF64, raw_sw, raw_fx)
        return _solve_eom_steady_states(
            eom,
            method,
            swept_p,
            fixed_p,
            jacobian_backend,
            run,
            compile,
            coordinates,
            sorting,
            classify_default,
            verbose,
        )
    else
        swept_p, fixed_p = _promote_types_typed(T, raw_sw, raw_fx)
        return _solve_eom_steady_states(
            eom,
            method,
            swept_p,
            fixed_p,
            jacobian_backend,
            run,
            compile,
            coordinates,
            sorting,
            classify_default,
            verbose,
        )
    end
end
function get_steady_states(eom::HarmonicEquation, pairs::Union{Dict,OrderedDict}; kwargs...)
    swept = filter(x -> length(x[2]) > 1, pairs)
    fixed = filter(x -> length(x[2]) == 1, pairs)
    return get_steady_states(eom, swept, fixed; kwargs...)
end
function get_steady_states(
    eom::HarmonicEquation,
    method::_SteadyStateSolver,
    pairs::Union{Dict,OrderedDict};
    kwargs...,
)
    swept = filter(x -> length(x[2]) > 1, pairs)
    fixed = filter(x -> length(x[2]) == 1, pairs)
    return get_steady_states(eom, method, swept, fixed; kwargs...)
end
function get_steady_states(
    eom::HarmonicEquation,
    @nospecialize(swept),
    @nospecialize(fixed);
    jacobian_backend=nothing,
    executor::HC.AbstractExecutor=HC.ThreadedExecutor(),
    seed::Integer=DEFAULT_SEED,
    compile::HC.CompileMode.T=HC.CompileMode.INTERPRETED,
    coordinates::CoordinateMode=AUTO_COORDINATES,
    show_progress::Bool=true,
    sorting::Symbol=:nearest,
    classify_default::Bool=true,
    verbose::Bool=false,
)
    return get_steady_states(
        eom,
        WarmUp(),
        swept,
        fixed;
        jacobian_backend,
        executor,
        seed,
        compile,
        coordinates,
        show_progress,
        sorting,
        classify_default,
        verbose,
    )
end

function get_solutions(
    prob,
    method,
    input_array,
    run::HC.RunSettings,
    compile::HC.CompileMode.T,
    coordinates::CoordinateMode=AUTO_COORDINATES,
)
    raw = _solve_sweep(prob, method, input_array, run, compile, coordinates)

    if all(isempty, raw)
        @warn "No solutions found!"
        return raw
    else
        return pad_solutions(raw)
    end
end

function get_solutions(prob, method, input_array; show_progress::Bool=true)
    run = HC.RunSettings(; seed=DEFAULT_SEED, show_progress)
    return get_solutions(
        prob, method, input_array, run, HC.CompileMode.INTERPRETED, AUTO_COORDINATES
    )
end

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
hypersurface with probability 1 while keeping the start fiber well-conditioned and close to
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

function _wirtinger_transform(
    problem::HomotopyContinuationProblem, mode::CoordinateMode
)::WirtingerTransform
    mode == QUADRATURE_COORDINATES && return WirtingerTransform(Tuple{Int,Int}[])
    eom = source(problem)
    eom isa HarmonicEquation || return WirtingerTransform(Tuple{Int,Int}[])
    hvars = eom.variables
    length(hvars) == HC.nvariables(problem.system) ||
        return WirtingerTransform(Tuple{Int,Int}[])
    pairs = Tuple{Int,Int}[]
    for (i, hv) in enumerate(hvars)
        partner_kind = if hv.kind == CosineQuadrature
            SineQuadrature
        elseif hv.kind == RealPart
            ImaginaryPart
        else
            continue
        end
        j = findfirst(
            hv2 ->
                hv2.kind == partner_kind &&
                isequal(hv2.natural_variable, hv.natural_variable) &&
                isequal(hv2.ω, hv.ω),
            hvars,
        )
        isnothing(j) || push!(pairs, (i, j))
    end
    return WirtingerTransform(pairs)
end

function _total_monomials(
    exprs::AbstractVector{HC.Expression}, vars::Vector{HC.Expression}
)::Int
    total = 0
    for f in exprs
        total += length(HC.coefficients(f, vars))
    end
    return total
end

function _apply_wirtinger(
    fixed_sys::HC.System, wt::WirtingerTransform, mode::CoordinateMode
)::Tuple{HC.System,Bool}
    isempty(wt.pairs) && return fixed_sys, false
    vars_uv = collect(HC.variables(fixed_sys))
    exprs_uv = HC.expressions(fixed_sys)
    length(exprs_uv) == length(vars_uv) || return fixed_sys, false

    vars_zw = copy(vars_uv)
    subs_dict = Dict{HC.Expression,HC.Expression}()
    sizehint!(subs_dict, 2 * length(wt.pairs))
    paired = falses(length(vars_uv))
    for (k, (i, j)) in enumerate(wt.pairs)
        zk = HC.variable(Symbol(:__hss_z_, k))
        wk = HC.variable(Symbol(:__hss_w_, k))
        vars_zw[i] = zk
        vars_zw[j] = wk
        subs_dict[vars_uv[i]] = (zk + wk) / 2
        subs_dict[vars_uv[j]] = (zk - wk) / (2im)
        paired[i] = true
        paired[j] = true
    end

    subbed = HC.subs(exprs_uv, subs_dict)
    exprs_zw = Vector{HC.Expression}(undef, length(subbed))
    for (i, j) in wt.pairs
        ei, ej = subbed[i], subbed[j]
        exprs_zw[i] = HC.expand(ei + im * ej)
        exprs_zw[j] = HC.expand(ei - im * ej)
    end
    for k in eachindex(subbed)
        paired[k] || (exprs_zw[k] = HC.expand(subbed[k]))
    end

    if mode == AUTO_COORDINATES
        if _total_monomials(exprs_zw, vars_zw) > _total_monomials(exprs_uv, vars_uv)
            return fixed_sys, false
        end
    end
    return HC.System(exprs_zw; variables=vars_zw), true
end

function _from_wirtinger!(
    sols::Vector{Vector{ComplexF64}}, wt::WirtingerTransform
)::Vector{Vector{ComplexF64}}
    for s in sols
        @inbounds for (i, j) in wt.pairs
            zk, wk = s[i], s[j]
            s[i] = (zk + wk) / 2
            s[j] = (zk - wk) / (2im)
        end
    end
    return sols
end

function _polish_solutions!(
    sols::Vector{Vector{ComplexF64}}, cache::HC.NewtonCache, p::AbstractVector{<:Number}
)::Vector{Vector{ComplexF64}}
    for s in sols
        nr = HC.newton(cache, s, p; atol=1e-14, rtol=1e-14, max_iters=5)
        if HC.is_success(nr)
            sol = HC.solution(nr)
            all(isfinite, sol) && copyto!(s, sol)
        end
    end
    return sols
end

struct _MaskedParameterSampler{PS}
    inner::PS
    frozen::Vector{Int}
end

function (s::_MaskedParameterSampler)(rng::Random.AbstractRNG, p::AbstractVector)
    q = s.inner(rng, p)
    @inbounds for i in s.frozen
        q[i] = p[i]
    end
    return q
end

function _collect_transcendental_syms!(out::Set{Symbol}, expr, inside_transc::Bool)
    val = unwrap(expr)
    if !SymbolicUtils.iscall(val)
        inside_transc && !SymbolicUtils.isconst(val) && push!(out, Symbol(val))
        return nothing
    end
    op = SymbolicUtils.operation(val)
    is_transc =
        op === sin ||
        op === cos ||
        op === tan ||
        op === exp ||
        op === log ||
        op === sinh ||
        op === cosh ||
        op === tanh
    next_inside = inside_transc || is_transc
    for a in SymbolicUtils.arguments(val)
        _collect_transcendental_syms!(out, a, next_inside)
    end
    return nothing
end

function _transcendental_param_indices(
    problem::HomotopyContinuationProblem
)::Tuple{Vector{Int},Vector{Int}}
    eom = source(problem)
    eom isa HarmonicEquation || return Int[], Int[]
    transc_syms = Set{Symbol}()
    for eq in remove_brackets(eom)
        _collect_transcendental_syms!(transc_syms, eq, false)
    end
    isempty(transc_syms) && return Int[], Int[]
    swept_syms = Set{Symbol}(Symbol(var_name(k)) for k in keys(problem.swept_parameters))
    frozen_fixed = Int[]
    swept_transc = Int[]
    for (i, par) in enumerate(problem.parameters)
        s = Symbol(var_name(par))
        s in transc_syms || continue
        if s in swept_syms
            push!(swept_transc, i)
        else
            push!(frozen_fixed, i)
        end
    end
    return frozen_fixed, swept_transc
end

function _validate_group_actions(
    sys::HC.System,
    group_actions::Tuple,
    sols::Vector{Vector{ComplexF64}},
    p0::Vector{ComplexF64},
)
    isempty(group_actions) && return nothing
    isempty(sols) && return nothing
    n = HC.nvariables(sys)
    sample = first(sols)
    for g in group_actions
        y = ComplexF64.(g(sample))
        length(y) == n || throw(
            ArgumentError(
                "`group_actions` generator returned vector of length $(length(y)), " *
                "expected $n.",
            ),
        )
        res = maximum(abs, HC.evaluate(sys, y, p0); init=0.0)
        scale = max(1.0, maximum(abs, sample; init=0.0))
        if !(isfinite(res) && res <= 1e-6 * scale)
            throw(
                ArgumentError(
                    "A `group_actions` generator does not preserve roots of the system " *
                    "at `start_parameters` (residual = $res). Check that `group_actions` " *
                    "is an exact symmetry of the system.",
                ),
            )
        end
    end
    return nothing
end

function _expand_group_orbits(
    sols::Vector{Vector{ComplexF64}}, group_actions::Tuple, nvars::Int
)::Vector{Vector{ComplexF64}}
    isempty(group_actions) && return sols
    up = HC.UniquePoints(nvars)
    expanded = Vector{ComplexF64}[]
    sizehint!(expanded, length(sols))
    next_id = 1
    for s in sols
        for y in HC.orbit(s; group_actions, atol=1e-6)
            _, added = HC.add_point!(up, y, next_id; atol=1e-6, rtol=1e-6)
            if added
                push!(expanded, y)
                next_id += 1
            end
        end
    end
    return expanded
end

function _find_monodromy_seeds(
    sys::HC.System, p0::Vector{ComplexF64}, rng::Random.AbstractRNG; n_attempts::Int=30
)::Vector{Vector{ComplexF64}}
    n = HC.nvariables(sys)
    cache = HC.NewtonCache(sys)
    up = HC.UniquePoints(n)
    seeds = Vector{ComplexF64}[]
    next_id = 1

    # Retain nonsingular origin root if present so target_solutions_count matches full fiber.
    x = zeros(ComplexF64, n)
    r0 = HC.evaluate(sys, x, p0)
    if maximum(abs, r0; init=0.0) <= 1e-6
        nr0 = HC.newton(cache, x, p0; atol=1e-12, rtol=1e-12, max_iters=5)
        if HC.is_success(nr0)
            s0 = HC.solution(nr0)
            c0 = cond(cache)
            if all(isfinite, s0) && isfinite(c0) && c0 < 1e12
                _, added = HC.add_point!(up, s0, next_id; atol=1e-6, rtol=1e-6)
                if added
                    push!(seeds, s0)
                    next_id += 1
                end
            end
        end
    end

    scales = (0.5, 1.5, 3.0)
    per_scale = max(1, cld(n_attempts, length(scales)))
    for scale in scales, _ in 1:per_scale
        for i in 1:n
            x[i] = scale * randn(rng, ComplexF64)
        end
        for _ in 1:20
            u = HC.evaluate(sys, x, p0)
            sqrt(sum(abs2, u)) < 1e-8 && break
            U = HC.jacobian(sys, x, p0)
            F_lu = lu!(U; check=false)
            LinearAlgebra.issuccess(F_lu) || break
            dx = F_lu \ u
            all(isfinite, dx) || break
            dn = sqrt(sum(abs2, dx))
            x .-= (dn > 1.0 ? 1.0 / dn : 1.0) .* dx
        end
        all(isfinite, x) || continue
        nr = HC.newton(cache, x, p0; atol=1e-12, rtol=1e-12, max_iters=10)
        if HC.is_success(nr)
            s = HC.solution(nr)
            c = cond(cache)
            if all(isfinite, s) && isfinite(c) && c < 1e12
                _, added = HC.add_point!(up, s, next_id; atol=1e-6, rtol=1e-6)
                if added
                    push!(seeds, s)
                    next_id += 1
                end
            end
        end
    end
    return seeds
end

function _solve_monodromy_seeded(
    sys::HC.System,
    method::Monodromy,
    seeds::Vector{Vector{ComplexF64}},
    p0::Vector{ComplexF64},
    sampler::_MaskedParameterSampler,
    run::HC.RunSettings,
)
    alg = HC.Monodromy(
        seeds,
        p0;
        group_actions=method.group_actions,
        equivalence_classes=method.equivalence_classes,
        target_solutions_count=method.target_solutions_count,
        max_loops_no_progress=method.max_loops_no_progress,
        parameter_sampler=sampler,
        monodromy_options=method.monodromy_options,
        tracker_options=method.tracker_options,
        duplicate_check=method.duplicate_check,
    )
    return HC.solve(
        sys,
        alg;
        executor=HC.executor(run),
        seed=HC.seed(run),
        show_progress=HC.show_progress(run),
    )
end

function _solve_monodromy_unseeded(
    sys::HC.System, method::Monodromy, sampler::_MaskedParameterSampler, run::HC.RunSettings
)
    alg = HC.Monodromy(;
        group_actions=method.group_actions,
        equivalence_classes=method.equivalence_classes,
        target_solutions_count=method.target_solutions_count,
        max_loops_no_progress=method.max_loops_no_progress,
        parameter_sampler=sampler,
        monodromy_options=method.monodromy_options,
        tracker_options=method.tracker_options,
        duplicate_check=method.duplicate_check,
    )
    return HC.solve(
        sys,
        alg;
        executor=HC.executor(run),
        seed=HC.seed(run),
        show_progress=HC.show_progress(run),
    )
end

function _log_monodromy_diagnostics(mono_res::HC.MonodromyResult)
    rc = HC.return_code(mono_res)
    stats = HC.statistics(mono_res)
    if rc == HC.MonodromyCode.INVALID_STARTVALUE
        throw(
            ArgumentError(
                "Monodromy failed with INVALID_STARTVALUE: verify `start_solutions` " *
                "and `start_parameters`.",
            ),
        )
    end
    if rc in (
        HC.MonodromyCode.TIMEOUT, HC.MonodromyCode.INCOMPLETE, HC.MonodromyCode.INTERRUPTED
    ) || stats.tracking_failures > 0
        @warn "Monodromy finished with return_code=$rc " *
            "(solutions=$(HC.nsolutions(mono_res)), tracked_loops=$(stats.tracked_loops), " *
            "tracking_failures=$(stats.tracking_failures), " *
            "fruitless_bound=$(stats.fruitless_bound), seed=$(stats.seed))."
    end
    return nothing
end

function _solve_fiber(
    problem::HomotopyContinuationProblem,
    sys::HC.System,
    method::Monodromy,
    start_parameters::Vector{ComplexF64},
    run::HC.RunSettings,
    ::HC.CompileMode.T,
    ::CoordinateMode,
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

function _solve_fiber(
    ::HomotopyContinuationProblem,
    sys::HC.System,
    alg::HC.TotalDegree,
    start_parameters::Vector{ComplexF64},
    run::HC.RunSettings,
    ::HC.CompileMode.T,
    ::CoordinateMode,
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

function _solve_fiber(
    problem::HomotopyContinuationProblem,
    ::HC.System,
    alg::HC.Polyhedral,
    start_parameters::Vector{ComplexF64},
    run::HC.RunSettings,
    compile::HC.CompileMode.T,
    coordinates::CoordinateMode,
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
    problem::HomotopyContinuationProblem,
    method::WarmUp,
    parameter_values,
    run::HC.RunSettings,
    compile::HC.CompileMode.T,
    coordinates::CoordinateMode,
)
    exec = HC.executor(run)
    sys = _compile_system(problem.system, compile, exec)
    rng = Random.MersenneTwister(HC.seed(run))

    start_parameters = if isempty(method.start_parameters)
        p = ComplexF64.(random_start_parameters(parameter_values, rng))
        # Preserve equal parameter columns (e.g. symmetric site frequencies) when
        # monodromy uses symmetry group actions.
        if method.warm_up_method isa Monodromy &&
            !isempty(method.warm_up_method.group_actions)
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

    start_sols, p_start = _solve_fiber(
        problem, sys, method.warm_up_method, start_parameters, run, compile, coordinates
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
    problem::HomotopyContinuationProblem,
    alg::HC.AbstractStartSystemAlgorithm,
    parameter_values,
    run::HC.RunSettings,
    compile::HC.CompileMode.T,
    coordinates::CoordinateMode,
)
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
