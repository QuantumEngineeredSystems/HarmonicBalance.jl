"""
Reorder EACH ELEMENT of `a` to match the index permutation `order`.
If length(order) < length(array), the remaining positions are kept.
"""
function reorder_nested(a::Array, order::Vector{Int})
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
function prepare_input_parameters(
    prob::HomotopyContinuationProblem, sweeps::OrderedDict, fixed_parameters::OrderedDict
)
    unique_fixed, permutation = unique_fixed_and_permutations(
        prob, sweeps, fixed_parameters
    )
    input_array = build_parameter_grid(sweeps, fixed_parameters, permutation)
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

function log_homotopy_diagnostics(res::HC.Result, stage::AbstractString)
    stats = HC.statistics(res)
    if stats.failed > 0 || stats.coincident_paths > 0
        @warn "$stage had tracking issues (failed=$(stats.failed), " *
            "coincident_paths=$(stats.coincident_paths), seed=$(stats.seed))."
    end
    return nothing
end

worker_count(::HC.SerialExecutor, ::Int) = 1
worker_count(exec::HC.ThreadedExecutor, n::Int) = min(exec.ntasks, n)
worker_count(::HC.AbstractExecutor, n::Int) = min(Threads.nthreads(), n)

function append_zero_root!(
    raw_solutions::Array{PhysicalPointSolutions}, i::Int, sol::Vector{ComplexF64}
)
    ps = raw_solutions[i]
    nvars = length(sol)
    k = size(ps.data, 2)
    new_data = Matrix{Float64}(undef, nvars, k + 1)
    k > 0 && copyto!(view(new_data, :, 1:k), ps.data)
    @inbounds for r in 1:nvars
        new_data[r, k + 1] = real(sol[r])
    end
    new_bids = isempty(ps.branch_ids) ? Int[] : vcat(ps.branch_ids, max_branch_id(ps) + 1)
    new_orbs = isempty(ps.orbit_sizes) ? Int[] : vcat(ps.orbit_sizes, 1)
    raw_solutions[i] = PhysicalPointSolutions(new_data, new_bids, new_orbs)
    return nothing
end
function append_zero_root!(raw_solutions, i::Int, sol::Vector{ComplexF64})
    return push!(raw_solutions[i], sol)
end

function check_zero_chunk!(
    raw_solutions, sys::HC.System, parameter_values, lo::Int, hi::Int
)
    cache = HC.NewtonCache(sys)
    zero_x = zeros(ComplexF64, HC.nvariables(sys))
    for i in lo:hi
        sols = raw_solutions[i]
        any(s -> !isempty(s) && maximum(abs, s) <= 1e-6, sols) && continue
        p = parameter_values[i]
        maximum(abs, HC.evaluate(sys, zero_x, p); init=0.0) <= 1e-6 || continue
        nr = HC.newton(cache, zero_x, p; atol=1e-12, rtol=1e-12, max_iters=5)
        if HC.is_success(nr)
            sol = HC.solution(nr)
            if !isempty(sol) && maximum(abs, sol) <= 1e-12
                c = cond(cache)
                (isfinite(c) && c < 1e12) && append_zero_root!(raw_solutions, i, sol)
            end
        end
    end
    return nothing
end

function check_zero_roots!(
    raw_solutions, sys::HC.System, parameter_values, exec::HC.AbstractExecutor
)
    n = length(parameter_values)
    n == 0 && return nothing
    nt = worker_count(exec, n)
    run_chunks!(n; nt, single_thread_blas=true) do lo, hi
        return check_zero_chunk!(raw_solutions, sys, parameter_values, lo, hi)
    end
    return nothing
end

# ---------------------------------------------------------------------------
# Streaming foreach_path_view + CompactDigest + Newton Reality Verification
# ---------------------------------------------------------------------------

mutable struct StreamTaskState{DG}
    digests::Vector{DG}
    phys_sols::Vector{Vector{Float64}}
    uv_buf::Vector{ComplexF64}
    n_tracked::Int64
    n_finite::Int64
    n_inf::Int64
    n_failed::Int64
end

struct AllPaths end
run_path_stream(cb, make_state, it, ::AllPaths) = HC.foreach_path_view(cb, make_state, it)
function run_path_stream(cb, make_state, it, range::UnitRange{Int})
    return HC.foreach_path_view(cb, make_state, it, range)
end

struct NoPathMask end
apply_path_mask(it, ::NoPathMask) = it
apply_path_mask(it, mask::BitVector) = HC.restrict(it, mask)

function contains_near_real(
    sols::Vector{Vector{Float64}}, v::Vector{Float64}, tol_sq::Float64
)::Bool
    n2 = 0.0
    @inbounds for r in eachindex(v)
        n2 += v[r] * v[r]
    end
    thresh = tol_sq * max(1.0, n2)
    for existing in sols
        d2 = 0.0
        @inbounds for r in eachindex(v, existing)
            d = existing[r] - v[r]
            d2 += d * d
        end
        d2 <= thresh && return true
    end
    return false
end

function deduplicate_real_solutions!(
    sols::Vector{Vector{Float64}}; tol::Float64=1e-6
)::Vector{Vector{Float64}}
    length(sols) <= 1 && return sols
    if length(sols) > 64
        nvars = length(sols[1])
        up = HC.UniquePoints(nvars; distance=HC.EuclideanNorm())
        unique_sols = Vector{Float64}[]
        sizehint!(unique_sols, length(sols))
        next_id = 1
        for s in sols
            _, added = HC.add_point!(up, s, next_id; atol=tol, rtol=tol)
            if added
                push!(unique_sols, s)
                next_id += 1
            end
        end
        return unique_sols
    end
    unique_sols = Vector{Float64}[]
    sizehint!(unique_sols, length(sols))
    tol_sq = tol * tol
    for s in sols
        contains_near_real(unique_sols, s, tol_sq) || push!(unique_sols, s)
    end
    return unique_sols
end

function stream_physical_typed(
    ::Type{DG},
    it::HC.ResultIterator,
    sys_uv,
    p_target::AbstractVector,
    wt::WirtingerTransform,
    used_wirtinger::Bool,
    verify::Bool,
    im_tol::Float64,
    seed::UInt32,
    range::R,
)::Tuple{Vector{Vector{Float64}},Int64,Int64,Int64,Int64,Int64} where {DG,R}
    nvars = HC.nvariables(sys_uv)
    proj = HC.DigestProjection(nvars, seed)

    task_states = StreamTaskState{DG}[]
    state_lock = ReentrantLock()
    make_state =
        () -> begin
            st = StreamTaskState{DG}(
                DG[],
                Vector{Float64}[],
                Vector{ComplexF64}(undef, nvars),
                Int64(0),
                Int64(0),
                Int64(0),
                Int64(0),
            )
            lock(state_lock) do
                return push!(task_states, st)
            end
            return st
        end

    cb =
        (st::StreamTaskState{DG}, _, pv) -> begin
            st.n_tracked += 1
            if HC.is_at_infinity(pv)
                st.n_inf += 1
                return nothing
            end
            if !HC.is_success(pv)
                st.n_failed += 1
                return nothing
            end
            st.n_finite += 1
            x = HC.solution(pv)
            if verify
                push!(st.digests, HC.digest_point(DG, proj, x, HC.path_number(pv)))
            end
            uv = st.uv_buf
            @inbounds for r in 1:nvars
                uv[r] = x[r]
            end
            if used_wirtinger
                from_wirtinger_point!(uv, wt)
            end
            is_r = true
            @inbounds for r in 1:nvars
                if !(isfinite(uv[r]) && abs(imag(uv[r])) < im_tol)
                    is_r = false
                    break
                end
            end
            if is_r
                v = Vector{Float64}(undef, nvars)
                @inbounds for r in 1:nvars
                    v[r] = real(uv[r])
                end
                push!(st.phys_sols, v)
            end
            return nothing
        end
    run_path_stream(cb, make_state, it, range)

    total_tracked = Int64(0)
    total_finite = Int64(0)
    total_inf = Int64(0)
    total_failed = Int64(0)
    all_phys = Vector{Float64}[]
    digest_chunks = Vector{Vector{DG}}()
    for st in task_states
        total_tracked += st.n_tracked
        total_finite += st.n_finite
        total_inf += st.n_inf
        total_failed += st.n_failed
        append!(all_phys, st.phys_sols)
        verify && !isempty(st.digests) && push!(digest_chunks, st.digests)
    end

    unresolved_collisions = Int64(0)
    if verify && !isempty(digest_chunks)
        # Find adjacent projection collisions with Cauchy-Schwarz zero-false-negative tol.
        # Sort each shard in place and stream-merge via HC.merge_shards without copying.
        collisions = if length(digest_chunks) == 1
            HC.find_digest_collisions!(digest_chunks[1]; rtol=1e-5, atol=1e-5)
        else
            for ch in digest_chunks
                sort!(ch; by=d -> d.p1_re)
            end
            HC.merge_shards(digest_chunks; rtol=1e-5, atol=1e-5)
        end
        if !isempty(collisions)
            vc = HC.verify_collisions!(it, collisions)
            # Any verified real endpoint recovered from extended-precision retry is added
            for pr in values(vc.retracked)
                HC.is_success(pr) || continue
                x = copy(HC.solution(pr))
                used_wirtinger && from_wirtinger_point!(x, wt)
                if all(c -> isfinite(c) && abs(imag(c)) < im_tol, x)
                    push!(all_phys, Float64[real(c) for c in x])
                end
            end
            unresolved_collisions += Int64(length(vc.failed))
            for (a, b) in vc.confirmed
                pa = vc.retracked[a]
                pb = vc.retracked[b]
                if HC.is_success(pa) &&
                    HC.is_success(pb) &&
                    !HC.is_singular(pa) &&
                    !HC.is_singular(pb)
                    unresolved_collisions += Int64(1)
                end
            end
        end
    end

    # Stage-2 Newton reality verification & deduplication in canonical (u, v) coordinates
    deduped = deduplicate_real_solutions!(all_phys; tol=1e-5)
    if verify && !isempty(deduped)
        cache = HC.NewtonCache(sys_uv)
        verified_phys = Vector{Float64}[]
        sizehint!(verified_phys, length(deduped))
        cx = Vector{ComplexF64}(undef, nvars)
        for v in deduped
            @inbounds for r in 1:nvars
                cx[r] = ComplexF64(v[r], 0.0)
            end
            nr = HC.newton(cache, cx, p_target; atol=1e-13, rtol=1e-13, max_iters=6)
            if HC.is_success(nr)
                sol = HC.solution(nr)
                if all(c -> isfinite(c) && abs(imag(c)) < im_tol, sol)
                    push!(verified_phys, Float64[real(c) for c in sol])
                end
            else
                # Near a fold (singular Jacobian), accept if raw residual is tiny
                res_v = HC.evaluate(sys_uv, cx, p_target)
                scale = max(1.0, maximum(abs, v))
                if maximum(abs, res_v; init=0.0) <= 1e-7 * scale
                    push!(verified_phys, v)
                end
            end
        end
        deduped = deduplicate_real_solutions!(verified_phys; tol=1e-6)
    end
    # Deterministic ordering independent of worker completion order under ThreadedExecutor
    sort!(deduped)

    return deduped,
    total_tracked, total_finite, total_inf, total_failed,
    unresolved_collisions
end

"""
Stream a `HomotopyContinuation.ResultIterator` through `HC.foreach_path_view`, filtering
complex endpoints on the fly (zero `Vector{PathResult}` allocation), auditing collisions
with `CompactDigest32`/`64` + `verify_collisions!`, and polishing real roots in `(u, v)`.
"""
function stream_physical_from_iterator(
    it::HC.ResultIterator,
    sys_uv,
    p_target::AbstractVector,
    wt::WirtingerTransform,
    used_wirtinger::Bool,
    verify::Bool,
    im_tol::Float64,
    seed::UInt32;
    range=AllPaths(),
)::Tuple{Vector{Vector{Float64}},Int64,Int64,Int64,Int64,Int64}
    if HC.npaths(it) >= typemax(UInt32)
        return stream_physical_typed(
            HC.CompactDigest64,
            it,
            sys_uv,
            p_target,
            wt,
            used_wirtinger,
            verify,
            im_tol,
            seed,
            range,
        )
    end
    return stream_physical_typed(
        HC.CompactDigest32,
        it,
        sys_uv,
        p_target,
        wt,
        used_wirtinger,
        verify,
        im_tol,
        seed,
        range,
    )
end

function deduplicate_real_points(
    sols::Vector{Vector{ComplexF64}}, im_tol::Float64; tol::Float64=1e-6
)::Vector{Vector{Float64}}
    reals = Vector{Float64}[]
    for s in sols
        if all(c -> isfinite(c) && abs(imag(c)) < im_tol, s)
            push!(reals, Float64[real(c) for c in s])
        end
    end
    return deduplicate_real_solutions!(reals; tol)
end

# ---------------------------------------------------------------------------
# Atom-Contracted Tarjan SCC DAG Solver (Chiral / Cascaded / Decoupled)
# ---------------------------------------------------------------------------

function solve_scc_dag(
    problem::HomotopyContinuationProblem,
    sccs::Vector{AtomSCC},
    parameter_values,
    start_parameters::Vector{ComplexF64},
    alg::AutoStart,
    run::HC.RunSettings,
    compile::HC.CompileMode.T,
    storage::AbstractStoragePolicy,
    im_tol::Float64,
    tracker_opts::HC.TrackerOptions=HC.TrackerOptions(),
    endgame_opts::HC.EndgameOptions=HC.EndgameOptions(),
    check_zero::Bool=true,
)
    sys_uv = problem.system
    vars_uv = collect(HC.variables(sys_uv))
    pars_uv = collect(HC.parameters(sys_uv))
    exprs_uv = HC.expressions(sys_uv)
    nvars = length(vars_uv)
    n_pts = length(parameter_values)
    targets_vec = vec(parameter_values)
    exec = HC.executor(run)
    rng = Random.MersenneTwister(HC.seed(run))
    real_sweep = all(p -> all(x -> iszero(imag(x)), p), targets_vec)
    prune_real = (storage isa PhysicalOnly) && real_sweep

    # Precompute equation variable-incidence at generic start_parameters so each SCC only binds
    # upstream variables that actually appear in its equations.
    fixed_all_uv = HC.fix_parameters(sys_uv, start_parameters)
    all_supports, _ = SLP.support_coefficients(
        HC.expressions(fixed_all_uv), collect(HC.variables(fixed_all_uv))
    )

    # Maintain per-target list of partial solutions (full length nvars, populated incrementally)
    states = [[zeros(ComplexF64, nvars)] for _ in 1:n_pts]
    solved_vars = falses(nvars)
    total_paths = Int64(0)
    total_failed = Int64(0)
    total_col = Int64(0)

    for scc in sccs
        loc_v = scc.var_indices
        loc_e = scc.eq_indices
        n_loc = length(loc_v)

        # Find which previously solved upstream variables actually appear in loc_e
        sub_exprs = exprs_uv[loc_e]
        upstream_idx = Int[]
        for v in 1:nvars
            solved_vars[v] || continue
            appears = false
            for e in loc_e
                if any(!iszero, @view all_supports[e][v, :])
                    appears = true
                    break
                end
            end
            appears && push!(upstream_idx, v)
        end

        loc_var_exprs = vars_uv[loc_v]
        up_var_exprs = vars_uv[upstream_idx]
        sub_pars = vcat(pars_uv, up_var_exprs)
        sub_sys = HC.System(sub_exprs; variables=loc_var_exprs, parameters=sub_pars)

        # Build generic start parameters for this SCC: (p_start..., random complex upstream...)
        up_start = ComplexF64[complex(randn(rng), randn(rng)) for _ in upstream_idx]
        p_sub_start = vcat(start_parameters, up_start)
        fixed_sub = HC.fix_parameters(sub_sys, p_sub_start)

        # Apply Wirtinger inside this SCC (atom-contracted => exact conjugate pairs!)
        wt_loc = WirtingerTransform(scc.pair_indices)
        sub_zw, used_w = apply_wirtinger(fixed_sub, wt_loc, AutoCoordinates())

        # Choose start solver for this SCC (ProductStart if large, else safe only_torus Polyhedral)
        prod_res = if used_w
            try_build_product_start(
                sub_zw,
                scc.pair_indices,
                alg,
                rng;
                tracker_options=tracker_opts,
                endgame_options=endgame_opts,
            )
        else
            NoProductStart("", 0)
        end
        if prod_res isa NoProductStart && prod_res.reason == "exceeds_max_paths"
            @warn "AutoStart (SCC DAG block) estimated $(prod_res.estimated_paths) paths (> max_paths=$(alg.max_paths)). Returning INCOMPLETE."
            cert = CompletenessCertificate(;
                level=CompletenessLevel.INCOMPLETE,
                method="auto_scc_dag_exceeds_max_paths",
                paths_tracked=total_paths,
                failed=total_failed,
                unresolved_collisions=total_col,
            )
            return empty_solutions(storage, parameter_values, nvars), cert
        end
        starts_loc, npaths0, failed0, col0, _ = solve_autostart_system(
            sub_zw,
            wt_loc,
            used_w,
            prod_res,
            compile;
            executor=exec,
            seed=rand(rng, UInt32),
            tracker_options=tracker_opts,
            endgame_options=endgame_opts,
        )
        total_failed += failed0
        total_col += col0
        total_paths += npaths0

        # Build flat list of (pt_idx, state_idx, sweep_param_vec) across all surviving prefixes
        sweep_targets = Vector{ComplexF64}[]
        owners = Tuple{Int,Int}[]
        n_par_base = length(pars_uv)
        n_up = length(upstream_idx)
        for pt in 1:n_pts
            p_pt = targets_vec[pt]
            for (si, st) in enumerate(states[pt])
                pv = Vector{ComplexF64}(undef, n_par_base + n_up)
                @inbounds for j in 1:n_par_base
                    pv[j] = ComplexF64(p_pt[j])
                end
                @inbounds for j in 1:n_up
                    pv[n_par_base + j] = st[upstream_idx[j]]
                end
                push!(sweep_targets, pv)
                push!(owners, (pt, si))
            end
        end

        if isempty(sweep_targets) || isempty(starts_loc)
            for pt in 1:n_pts
                empty!(states[pt])
            end
            for v in loc_v
                solved_vars[v] = true
            end
            continue
        end

        check_all_solutions_budget(
            storage, length(sweep_targets), length(starts_loc), nvars
        )
        total_paths += length(starts_loc) * length(sweep_targets)
        compiled_sub = compile_homotopy_system(sub_sys, compile, exec)
        raw_sub, sweep_failed, sweep_col = run_parameter_sweep(
            compiled_sub,
            starts_loc,
            p_sub_start,
            sweep_targets;
            executor=exec,
            seed=rand(rng, UInt32),
            tracker_options=tracker_opts,
            endgame_options=endgame_opts,
        )
        total_failed += sweep_failed
        total_col += sweep_col

        z_loc = zeros(ComplexF64, n_loc)
        next_states = [Vector{ComplexF64}[] for _ in 1:n_pts]
        for (ti, (pt, si)) in enumerate(owners)
            parent_st = states[pt][si]
            has_zero_loc = false
            for loc_sol in raw_sub[ti]
                if prune_real
                    all(c -> isfinite(c) && abs(imag(c)) < im_tol, loc_sol) || continue
                end
                if maximum(abs, loc_sol; init=0.0) < 1e-8
                    has_zero_loc = true
                end
                child = copy(parent_st)
                @inbounds for (k, v) in enumerate(loc_v)
                    child[v] = prune_real ? ComplexF64(real(loc_sol[k]), 0.0) : loc_sol[k]
                end
                push!(next_states[pt], child)
            end
            if check_zero && !has_zero_loc
                res_z = HC.evaluate(compiled_sub, z_loc, sweep_targets[ti])
                if maximum(abs, res_z; init=0.0) < 1e-10
                    J_z = HC.jacobian(compiled_sub, z_loc, sweep_targets[ti])
                    sv = svdvals(J_z)
                    if !isempty(sv) && sv[end] > 1e-12 * max(1.0, sv[1])
                        child = copy(parent_st)
                        @inbounds for v in loc_v
                            child[v] = zero(ComplexF64)
                        end
                        push!(next_states[pt], child)
                    end
                end
            end
        end
        states = next_states
        for v in loc_v
            solved_vars[v] = true
        end
    end

    total_unique = Int64(0)
    out = if storage isa PhysicalOnly
        out_p = Array{PhysicalPointSolutions,ndims(parameter_values)}(
            undef, size(parameter_values)
        )
        for pt in 1:n_pts
            deduped = deduplicate_real_points(states[pt], im_tol)
            out_p[pt] = PhysicalPointSolutions(deduped, nvars)
            total_unique += length(deduped)
        end
        out_p
    else
        total_unique = Int64(sum(length, states))
        reshape(states, size(parameter_values)...)
    end
    cert = CompletenessCertificate(;
        level=homotopy_completeness_level(total_failed, total_col),
        method="auto_scc_dag_$(length(sccs))sccs",
        paths_tracked=total_paths,
        unique_finite=total_unique,
        failed=total_failed,
        unresolved_collisions=total_col,
    )
    return out, cert
end

# ---------------------------------------------------------------------------
# Start-System Solvers for WarmUp
# ---------------------------------------------------------------------------

function solve_start_system(
    problem::HomotopyContinuationProblem,
    sys::HC.System,
    method::Monodromy,
    start_parameters::Vector{ComplexF64},
    run::HC.RunSettings,
    ::HC.CompileMode.T,
    ::AbstractCoordinates,
)
    frozen_fixed, swept_transc = transcendental_parameter_indices(problem)
    if !isempty(swept_transc)
        names = join(string.(problem.parameters[swept_transc]), ", ")
        @warn "Swept transcendental parameter(s) ($names) detected in Monodromy; " *
            "complex parameter loops can overflow `cos`/`sin`/`exp`. Consider " *
            "`Polyhedral()` or custom `parameter_sampler`."
    end
    sampler = MaskedParameterSampler(method.parameter_sampler, frozen_fixed)

    p0 = if isempty(method.start_parameters)
        p = copy(start_parameters)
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
        find_monodromy_seeds(sys, p0, rng)
    else
        method.start_solutions
    end

    if !isempty(seeds)
        validate_group_actions(sys, method.group_actions, seeds, p0)
        mono_res = solve_monodromy(sys, method, seeds, p0, sampler, run)
    else
        mono_res = solve_monodromy(sys, method, sampler, run)
    end
    log_monodromy_diagnostics(mono_res)

    p_used = ComplexF64.(HC.base_point(mono_res))
    sols = HC.solutions(mono_res)
    if !isempty(method.group_actions) && isempty(seeds)
        validate_group_actions(sys, method.group_actions, sols, p_used)
    end
    if method.equivalence_classes && !isempty(method.group_actions)
        sols = expand_group_orbits(sols, method.group_actions, HC.nvariables(sys))
    end
    return sols, p_used, Int64(length(sols)), Int64(0), Int64(0), "monodromy"
end

function solve_start_system(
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
    log_homotopy_diagnostics(res, "WarmUp TotalDegree")
    st = HC.statistics(res)
    return HC.solutions(res),
    start_parameters,
    Int64(HC.npaths(res)),
    Int64(st.failed),
    Int64(st.coincident_paths),
    "total_degree"
end

function solve_start_system(
    problem::HomotopyContinuationProblem,
    ::HC.System,
    alg::HC.Polyhedral,
    start_parameters::Vector{ComplexF64},
    run::HC.RunSettings,
    compile::HC.CompileMode.T,
    coordinates::AbstractCoordinates,
)
    fixed_sys = HC.fix_parameters(problem.system, start_parameters)
    wt = wirtinger_transform(problem, coordinates)
    poly_sys, used_wirtinger = apply_wirtinger(fixed_sys, wt, coordinates)
    compiled_poly = compile_homotopy_system(poly_sys, compile, HC.executor(run))
    res = HC.solve(
        compiled_poly,
        alg;
        executor=HC.executor(run),
        seed=HC.seed(run),
        show_progress=HC.show_progress(run),
    )
    log_homotopy_diagnostics(res, "WarmUp Polyhedral")
    sols = HC.solutions(res)
    used_wirtinger && from_wirtinger!(sols, wt)
    st = HC.statistics(res)
    return sols,
    start_parameters,
    Int64(HC.npaths(res)),
    Int64(st.failed),
    Int64(st.coincident_paths),
    "polyhedral"
end

function generic_complex_parameters(
    problem::HomotopyContinuationProblem, parameter_values, rng::Random.AbstractRNG
)::Vector{ComplexF64}
    p = ComplexF64.(random_start_parameters(parameter_values, rng))
    # Keep fixed transcendental parameters exact real to avoid cos/sin/exp overflow
    frozen_fixed, _ = transcendental_parameter_indices(problem)
    for fi in frozen_fixed
        par = problem.parameters[fi]
        if haskey(problem.fixed_parameters, par)
            p[fi] = ComplexF64(problem.fixed_parameters[par])
        end
    end
    return p
end

function prepare_start_parameters(
    problem::HomotopyContinuationProblem,
    method::WarmUp,
    parameter_values,
    rng::Random.AbstractRNG,
)::Vector{ComplexF64}
    isempty(method.start_parameters) || return method.start_parameters
    p = generic_complex_parameters(problem, parameter_values, rng)
    # Preserve equal parameter columns when monodromy uses symmetry group actions
    if method.start_method isa Monodromy && !isempty(method.start_method.group_actions)
        for i in eachindex(p), j in 1:(i - 1)
            if all(pv -> pv[i] == pv[j], parameter_values)
                p[i] = p[j]
                break
            end
        end
    end
    return p
end

function structural_start_parameters(
    problem::HomotopyContinuationProblem,
    start_parameters::Vector{ComplexF64},
    parameter_values,
    rng::Random.AbstractRNG,
)::Vector{ComplexF64}
    # If user-supplied start_parameters zeros any parameter nonzero on the sweep,
    # draw an internal generic vector so structural detectors never drop active monomials.
    zeros_active = any(
        j -> iszero(start_parameters[j]) && any(p -> !iszero(p[j]), parameter_values),
        eachindex(start_parameters),
    )
    return if zeros_active
        generic_complex_parameters(problem, parameter_values, rng)
    else
        start_parameters
    end
end

function stream_product_start_targets!(
    out_phys::Array{PhysicalPointSolutions,D},
    compiled_zw_par::HC.System,
    sys::HC.System,
    targets_vec,
    prod_res::BuiltProductStart,
    wt::WirtingerTransform,
    used_t::Bool,
    verify::Bool,
    im_tol::Float64,
    run::HC.RunSettings,
    nvars::Int,
    path_mask::M,
    path_range::R,
) where {D,M,R}
    exec = HC.executor(run)
    seed = HC.seed(run)
    sym_mode = prod_res.sym_mode
    tot_tr = Int64(0)
    tot_fin = Int64(0)
    tot_inf = Int64(0)
    tot_fail = Int64(0)
    tot_col = Int64(0)
    tot_uniq = Int64(0)
    for ti in eachindex(targets_vec)
        target_t = HC.FixedParameterSystem(compiled_zw_par, targets_vec[ti])
        it = HC.init(
            target_t,
            prod_res.start;
            executor=exec,
            seed=seed,
            show_progress=HC.show_progress(run) && length(targets_vec) == 1,
        )
        it_use = apply_path_mask(it, path_mask)
        phys_vecs, ntr, nfin, ninf, nfail, ncol = stream_physical_from_iterator(
            it_use, sys, targets_vec[ti], wt, used_t, verify, im_tol, seed; range=path_range
        )
        if sym_mode == 1
            # Expand Z_2 partners -x for every nonzero physical solution
            expanded = Vector{Float64}[]
            sizehint!(expanded, 2 * length(phys_vecs))
            for v in phys_vecs
                push!(expanded, v)
                if maximum(abs, v; init=0.0) > 1e-9
                    push!(expanded, -v)
                end
            end
            phys_vecs = deduplicate_real_solutions!(expanded; tol=1e-6)
            sort!(phys_vecs)
        elseif sym_mode == 2
            # Expand C_N cyclic shifts so PhysicalOnly matches full physical steady states
            phys_vecs = expand_cyclic_orbits(phys_vecs, wt; tol=1e-6)
            sort!(phys_vecs)
        end
        out_phys[ti] = PhysicalPointSolutions(phys_vecs, nvars)
        tot_tr += ntr
        tot_fin += nfin
        tot_inf += ninf
        tot_fail += nfail
        tot_col += ncol
        tot_uniq += length(phys_vecs)
    end
    return tot_tr, tot_fin, tot_inf, tot_fail, tot_col, tot_uniq
end

"""
Universal Smart Homotopy (`WarmUp`) sweep driver supporting both `AllSolutions()` and
`PhysicalOnly()` storage, returning `(solutions, certificate)`.
"""
function solve_sweep(
    problem::HomotopyContinuationProblem,
    method::WarmUp,
    parameter_values,
    im_tol::Float64=DEFAULT_IM_TOL,
)
    run = method.run
    compile = method.compile
    coordinates = method.coordinates
    storage = method.storage
    exec = HC.executor(run)
    sys = compile_homotopy_system(problem.system, compile, exec)
    rng = Random.MersenneTwister(HC.seed(run))
    nvars = HC.nvariables(problem.system)
    targets_vec = vec(parameter_values)

    start_parameters = prepare_start_parameters(problem, method, parameter_values, rng)

    # --- AutoStart structural pipeline ---
    if method.start_method isa AutoStart
        alg = method.start_method
        p_struct = structural_start_parameters(
            problem, start_parameters, parameter_values, rng
        )
        wcache = build_wirtinger_cache(problem, coordinates, p_struct)
        if !isempty(wcache.u1_charges)
            @warn "Continuous U(1) phase symmetry detected (charge basis = $(wcache.u1_charges)); " *
                "system has positive-dimensional phase circles. For autonomous limit cycles, " *
                "use `get_limit_cycles` to fix the phase gauge."
        end

        # 1. Exact S_N and S_c x S_{N-c} twin-clique Cluster Collapse (for PhysicalOnly)
        if storage isa PhysicalOnly && wcache.used_wirtinger
            is_clique, core_oscs, clique_oscs, k_max = detect_clique_collapse(
                problem, wcache.transform, parameter_values, wcache.system_zw; sys
            )
            if is_clique
                phys_out, cert = solve_clique_collapse(
                    problem,
                    wcache.transform,
                    parameter_values,
                    p_struct,
                    core_oscs,
                    clique_oscs,
                    k_max,
                    run,
                    im_tol,
                    method.tracker_options,
                    method.endgame_options,
                )
                method.check_zero &&
                    check_zero_roots!(phys_out, sys, parameter_values, exec)
                return phys_out, cert
            end
        end

        # 2. Atom-contracted DM/Tarjan SCC DAG decomposition (exact real pruning for PhysicalOnly)
        if wcache.used_wirtinger
            sccs = atom_contracted_sccs(wcache.system_zw, wcache.transform)
            if length(sccs) > 1
                sols_dag, cert_dag = solve_scc_dag(
                    problem,
                    sccs,
                    parameter_values,
                    p_struct,
                    alg,
                    run,
                    compile,
                    storage,
                    im_tol,
                    method.tracker_options,
                    method.endgame_options,
                    method.check_zero,
                )
                method.check_zero &&
                    check_zero_roots!(sols_dag, sys, parameter_values, exec)
                return sols_dag, cert_dag
            end
        end

        # 3. Fill-Safe interface-checked Linear Schur pre-elimination
        schur_res = try_linear_schur_solve(
            problem,
            wcache.transform,
            parameter_values,
            p_struct,
            alg,
            run,
            compile,
            storage,
            im_tol,
            method.tracker_options,
            method.endgame_options;
            sys,
        )
        if schur_res isa SchurSolved
            method.check_zero &&
                check_zero_roots!(schur_res.solutions, sys, parameter_values, exec)
            return schur_res.solutions, schur_res.certificate
        end

        # 4. Single-SCC AutoStart: lazy ProductStart (5^N, 3^N Cross-Kerr, Tree-Cut DP BP,
        #    (4p+1)^N, plus C_N ring necklace & lazy Z_2 half-range equivariance!)
        allow_z2 =
            storage isa PhysicalOnly &&
            wcache.used_wirtinger &&
            detect_global_z2_symmetry(problem, parameter_values, p_struct; sys)
        allow_cn =
            storage isa PhysicalOnly &&
            wcache.used_wirtinger &&
            detect_cyclic_ring(problem, wcache.transform, parameter_values; sys)
        prod_res = if wcache.used_wirtinger
            try_build_product_start(
                wcache.system_zw,
                wcache.transform.pairs,
                alg,
                rng;
                allow_z2,
                allow_cn,
                tracker_options=tracker(method),
                endgame_options=endgame(method),
            )
        else
            NoProductStart("", 0)
        end

        if prod_res isa NoProductStart && prod_res.reason == "exceeds_max_paths"
            @warn "AutoStart estimated $(prod_res.estimated_paths) homotopy paths (> max_paths=$(alg.max_paths)). " *
                "Returning an INCOMPLETE certificate; consider `ContractiveReduction()` for " *
                "certified real solutions at large N, or raise `AutoStart(; max_paths=...)`."
            cert = CompletenessCertificate(;
                level=CompletenessLevel.INCOMPLETE,
                method="auto_exceeds_max_paths",
                paths_tracked=0,
            )
            return empty_solutions(storage, parameter_values, nvars), cert
        end

        # Streaming direct ProductStart -> target for PhysicalOnly when single point,
        # equivariant quotient (Z_2 or C_N), or huge n_prod_paths
        if prod_res isa BuiltProductStart &&
            storage isa PhysicalOnly &&
            (
                prod_res.sym_mode != 0 ||
                length(targets_vec) == 1 ||
                prod_res.n_paths > 50_000
            )
            out_phys = Array{PhysicalPointSolutions,ndims(parameter_values)}(
                undef, size(parameter_values)
            )
            # Transform and compile the parametric Wirtinger system once outside the sweep loop.
            sys_zw_par, used_t = apply_wirtinger(
                problem.system, wcache.transform, WirtingerCoordinates()
            )
            compiled_zw_par = compile_homotopy_system(sys_zw_par, compile, exec)
            tot_tr, _, tot_inf, tot_fail, tot_col, tot_uniq = if prod_res.sym_mode == 2
                n_osc_cn = length(wcache.transform.pairs)
                base_cn = size(prod_res.start.starts.block_roots[1], 2)
                cn_mask = cyclic_necklace_mask(n_osc_cn, base_cn)
                stream_product_start_targets!(
                    out_phys,
                    compiled_zw_par,
                    sys,
                    targets_vec,
                    prod_res,
                    wcache.transform,
                    used_t,
                    storage.verify,
                    im_tol,
                    run,
                    nvars,
                    cn_mask,
                    AllPaths(),
                )
            elseif prod_res.sym_mode == 1
                stream_product_start_targets!(
                    out_phys,
                    compiled_zw_par,
                    sys,
                    targets_vec,
                    prod_res,
                    wcache.transform,
                    used_t,
                    storage.verify,
                    im_tol,
                    run,
                    nvars,
                    NoPathMask(),
                    1:cld(prod_res.n_paths, 2),
                )
            else
                stream_product_start_targets!(
                    out_phys,
                    compiled_zw_par,
                    sys,
                    targets_vec,
                    prod_res,
                    wcache.transform,
                    used_t,
                    storage.verify,
                    im_tol,
                    run,
                    nvars,
                    NoPathMask(),
                    AllPaths(),
                )
            end
            method.check_zero && check_zero_roots!(out_phys, sys, parameter_values, exec)
            cert = CompletenessCertificate(;
                level=homotopy_completeness_level(tot_fail, tot_col),
                method=prod_res.label,
                paths_tracked=tot_tr,
                unique_finite=tot_uniq,
                at_infinity=tot_inf,
                failed=tot_fail,
                unresolved_collisions=tot_col,
            )
            return out_phys, cert
        end

        # Warm-up at p_struct using either ProductStart or safe only_torus Polyhedral
        start_sols, warmup_paths, warmup_failed, warmup_col, start_lbl = solve_autostart_system(
            wcache.system_zw,
            wcache.transform,
            wcache.used_wirtinger,
            prod_res,
            compile;
            executor=exec,
            seed=HC.seed(run),
            show_progress=HC.show_progress(run),
            tracker_options=tracker(method),
            endgame_options=endgame(method),
            log_diagnostics=true,
        )
        p_start = p_struct
    else
        start_sols, p_start, warmup_paths, warmup_failed, warmup_col, start_lbl = solve_start_system(
            problem, sys, method.start_method, start_parameters, run, compile, coordinates
        )
    end

    # Memory guard for AllSolutions
    check_all_solutions_budget(storage, length(targets_vec), length(start_sols), nvars)

    # ParameterSweep stage
    if storage isa PhysicalOnly
        # Stream each target via foreach_path_view (or ParameterSweep when small)
        out_phys = Array{PhysicalPointSolutions,ndims(parameter_values)}(
            undef, size(parameter_values)
        )
        tot_tr = warmup_paths
        tot_inf = Int64(0)
        tot_fail = warmup_failed
        tot_col = warmup_col
        tot_uniq = Int64(0)

        if length(start_sols) >= 256 || length(targets_vec) == 1
            wt_empty = WirtingerTransform(Tuple{Int,Int}[])
            for ti in eachindex(targets_vec)
                alg_p = HC.Continuation(
                    start_sols,
                    p_start => targets_vec[ti];
                    tracker_options=tracker(method),
                    endgame_options=endgame(method),
                )
                it = HC.init(
                    sys,
                    alg_p;
                    executor=exec,
                    seed=HC.seed(run),
                    show_progress=HC.show_progress(run) && length(targets_vec) == 1,
                )
                phys_vecs, ntr, _, ninf, nfail, ncol = stream_physical_from_iterator(
                    it,
                    sys,
                    targets_vec[ti],
                    wt_empty,
                    false,
                    storage.verify,
                    im_tol,
                    HC.seed(run),
                )
                out_phys[ti] = PhysicalPointSolutions(phys_vecs, nvars)
                tot_tr += ntr
                tot_inf += ninf
                tot_fail += nfail
                tot_col += ncol
                tot_uniq += length(phys_vecs)
            end
        else
            raw_vec, sweep_fail, sweep_col = run_parameter_sweep(
                sys,
                start_sols,
                p_start,
                targets_vec;
                executor=exec,
                seed=HC.seed(run),
                show_progress=HC.show_progress(run),
                tracker_options=tracker(method),
                endgame_options=endgame(method),
            )
            tot_tr += Int64(length(start_sols)) * Int64(length(targets_vec))
            tot_fail += sweep_fail
            tot_col += sweep_col
            for ti in eachindex(targets_vec)
                deduped = deduplicate_real_points(raw_vec[ti], im_tol)
                out_phys[ti] = PhysicalPointSolutions(deduped, nvars)
                tot_uniq += length(deduped)
            end
        end

        method.check_zero && check_zero_roots!(out_phys, sys, parameter_values, exec)
        cert = CompletenessCertificate(;
            level=homotopy_completeness_level(
                tot_fail, tot_col; heuristic=method.start_method isa Monodromy
            ),
            method=start_lbl,
            paths_tracked=tot_tr,
            unique_finite=tot_uniq,
            at_infinity=tot_inf,
            failed=tot_fail,
            unresolved_collisions=tot_col,
        )
        return out_phys, cert
    end

    # AllSolutions ParameterSweep
    raw_vec, sweep_fail, sweep_col = run_parameter_sweep(
        sys,
        start_sols,
        p_start,
        targets_vec;
        executor=exec,
        seed=HC.seed(run),
        show_progress=HC.show_progress(run),
        tracker_options=tracker(method),
        endgame_options=endgame(method),
    )
    if sweep_fail > 0 || sweep_col > 0
        @warn "ParameterSweep had tracking issues across targets " *
            "(failed=$sweep_fail, coincident_paths=$sweep_col, " *
            "seed=$(HC.seed(run)))."
    end

    raw_solutions = reshape(raw_vec, size(parameter_values)...)
    method.check_zero && check_zero_roots!(raw_solutions, sys, parameter_values, exec)

    tot_fail = warmup_failed + sweep_fail
    tot_col = warmup_col + sweep_col
    cert = CompletenessCertificate(;
        level=homotopy_completeness_level(
            tot_fail, tot_col; heuristic=method.start_method isa Monodromy
        ),
        method=start_lbl,
        paths_tracked=warmup_paths + Int64(length(start_sols)) * Int64(length(targets_vec)),
        unique_finite=Int64(sum(length, raw_solutions)),
        failed=tot_fail,
        unresolved_collisions=tot_col,
    )
    return raw_solutions, cert
end

function point_system(
    sys::HC.System, ::HC.TotalDegree, p, ::HC.CompileMode.T, ::HC.AbstractExecutor
)
    return HC.FixedParameterSystem(sys, p)
end
function point_system(
    sys::HC.System,
    ::HC.AbstractStartSystemAlgorithm,
    p,
    compile::HC.CompileMode.T,
    exec::HC.AbstractExecutor,
)
    return compile_homotopy_system(HC.fix_parameters(sys, p), compile, exec)
end

struct NoPointPolish end

struct WirtingerPointPolish{C}
    wt::WirtingerTransform
    cache::C
end

@inline postprocess_point_solutions!(sols, ::NoPointPolish, _) = sols
@inline function postprocess_point_solutions!(
    sols::Vector{Vector{ComplexF64}}, pp::WirtingerPointPolish, p
)
    from_wirtinger!(sols, pp.wt)
    polish_solutions!(sols, pp.cache, p)
    return sols
end

function run_pointwise_loop!(
    result_full::Vector{Vector{Vector{ComplexF64}}},
    sys::HC.System,
    alg::HC.AbstractStartSystemAlgorithm,
    parameter_values,
    compile::HC.CompileMode.T,
    exec::HC.AbstractExecutor,
    seed::UInt32,
    bar::Progress,
    postprocess,
)::Tuple{Int64,Int64,Int64}
    total_paths = Int64(0)
    total_failed = Int64(0)
    total_coincident = Int64(0)
    for i in eachindex(parameter_values)
        p = parameter_values[i]
        ProgressMeter.next!(bar)
        point_sys = point_system(sys, alg, p, compile, exec)
        res = HC.solve(point_sys, alg; executor=exec, seed, show_progress=false)
        stats = HC.statistics(res)
        total_paths += HC.npaths(res)
        total_failed += stats.failed
        total_coincident += stats.coincident_paths
        result_full[i] = postprocess_point_solutions!(HC.solutions(res), postprocess, p)
    end
    return total_paths, total_failed, total_coincident
end

"Uses HomotopyContinuation to solve `problem` pointwise at specified `parameter_values`."
function solve_sweep(
    problem::HomotopyContinuationProblem,
    method::Pointwise,
    parameter_values,
    ::Float64=DEFAULT_IM_TOL,
)
    alg = method.start_method
    run = method.run
    compile = method.compile
    coordinates = method.coordinates
    exec = HC.executor(run)
    sys = if alg isa HC.TotalDegree
        compile_homotopy_system(problem.system, compile, exec)
    else
        problem.system
    end
    wt = if alg isa HC.Polyhedral
        wirtinger_transform(problem, coordinates)
    else
        WirtingerTransform(Tuple{Int,Int}[])
    end
    used_wirtinger = false
    if alg isa HC.Polyhedral && !isempty(wt.pairs) && !isempty(parameter_values)
        use_w = if coordinates isa AutoCoordinates
            p_sample = generic_complex_parameters(
                problem, parameter_values, Random.MersenneTwister(HC.seed(run))
            )
            _, ok = apply_wirtinger(HC.fix_parameters(sys, p_sample), wt, coordinates)
            ok
        else
            true
        end
        if use_w
            sys, used_wirtinger = apply_wirtinger(sys, wt, WirtingerCoordinates())
        end
    end
    result_full = Vector{Vector{Vector{ComplexF64}}}(undef, length(parameter_values))
    bar = Progress(
        length(parameter_values);
        dt=1,
        desc="Solving via $(nameof(typeof(alg))) homotopy ...",
        barlen=50,
        enabled=HC.show_progress(run),
    )
    total_paths, total_failed, total_coincident = if used_wirtinger
        run_pointwise_loop!(
            result_full,
            sys,
            alg,
            parameter_values,
            compile,
            exec,
            HC.seed(run),
            bar,
            WirtingerPointPolish(wt, HC.NewtonCache(problem.system)),
        )
    else
        run_pointwise_loop!(
            result_full,
            sys,
            alg,
            parameter_values,
            compile,
            exec,
            HC.seed(run),
            bar,
            NoPointPolish(),
        )
    end
    if total_failed > 0 || total_coincident > 0
        @warn "Pointwise $(nameof(typeof(alg))) sweep had tracking issues " *
            "(failed=$total_failed, coincident_paths=$total_coincident, seed=$(HC.seed(run)))."
    end

    reshaped = reshape(result_full, size(parameter_values)...)
    cert = CompletenessCertificate(;
        level=homotopy_completeness_level(total_failed, total_coincident),
        method="pointwise_$(nameof(typeof(alg)))",
        paths_tracked=total_paths,
        unique_finite=Int64(sum(length, result_full)),
        failed=total_failed,
        unresolved_collisions=total_coincident,
    )
    return reshaped, cert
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
newton(res::Result; branch, index) = newton(res, get_single_solution(res; branch, index))
