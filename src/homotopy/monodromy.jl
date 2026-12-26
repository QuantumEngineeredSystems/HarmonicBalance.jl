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

    # Retain nonsingular origin root if present so target_solutions_count matches all start solutions.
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
