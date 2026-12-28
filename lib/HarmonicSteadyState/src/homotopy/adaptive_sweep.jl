# Adaptive 1D binary-tree / 2D quadtree continuous-slab-skipping continuation
# (`AdaptiveSweep(method; param_tol=1e-3, check_stability=false)`).

# Polish a predicted root at `p_pt` and verify it remains inside its certified tube `x_pred + K_z`.
function polish_solution_in_tube!(
    out::Vector{F},
    ws::SlabWorkspace{F,IV,RW},
    x_pred::Vector{F},
    p_pt::Vector{Float64},
    K_z::Vector{IV},
    n::Int,
    d::Int,
)::Bool where {F,IV,RW}
    @inbounds for i in 1:n
        ws.xp_pt[i] = x_pred[i]
    end
    @inbounds for k in 1:d
        ws.xp_pt[n + k] = F(p_pt[k])
    end
    slab_newton_refine!(ws, n; max_iter=4, tol=1e-13, require_conv=true) || return false
    @inbounds for i in 1:n
        v = ws.xp_pt[i]
        box_i = IV(x_pred[i]) + K_z[i]
        if IV === IntervalF64
            (v in box_i) || return false
        else
            (real(v) in real(box_i) && imag(v) in imag(box_i)) || return false
        end
        out[i] = v
    end
    return true
end

function try_certify_adaptive_slab!(
    ws::SlabWorkspace{F,IV,RW},
    stability_ws::AbstractStabilityWorkspace,
    jac,
    guesses::Vector{Vector{F}},
    P::Vector{IntervalF64},
    n::Int,
    d::Int,
    is_real_sys::Bool,
)::Tuple{Bool,Vector{Vector{F}},Vector{Matrix{F}},Vector{Vector{IV}}} where {F,IV,RW}
    m = length(guesses)
    m == 0 && return (false, Vector{F}[], Matrix{F}[], Vector{IV}[])
    x_mids = Vector{Vector{F}}(undef, m)
    V_list = Vector{Matrix{F}}(undef, m)
    K_list = Vector{Vector{IV}}(undef, m)
    tubes = Vector{Vector{IV}}(undef, m)
    for b in 1:m
        load_vector!(ws.xp_pt, guesses[b], n) ||
            return (false, Vector{F}[], Matrix{F}[], Vector{IV}[])
        ok, _ = certify_branch_slab!(ws, P, n, d)
        ok || return (false, Vector{F}[], Matrix{F}[], Vector{IV}[])
        check_branch_stability!(
            stability_ws, jac, @view(ws.xp_box_iv[1:n]), P, n, is_real_sys
        ) || return (false, Vector{F}[], Matrix{F}[], Vector{IV}[])
        x_mids[b] = copy(@view ws.xp_pt[1:n])
        V_list[b] = copy(ws.V)
        K_list[b] = copy(ws.K_z)
        tubes[b] = copy(@view ws.xp_box_iv[1:n])
    end
    tubes_are_disjoint(tubes) || return (false, Vector{F}[], Matrix{F}[], Vector{IV}[])
    return (true, x_mids, V_list, K_list)
end

extract_point_guesses(::Type{ComplexF64}, pt::Vector{Vector{ComplexF64}}) = pt
function extract_point_guesses(::Type{Float64}, ps::PhysicalPointSolutions)
    return [Vector{Float64}(@view ps.data[:, k]) for k in 1:size(ps.data, 2)]
end
function store_point_solutions!(
    solutions::Array{Vector{Vector{ComplexF64}},D},
    ci::CartesianIndex{D},
    cols::Vector{Vector{ComplexF64}},
    ::Int,
) where {D}
    solutions[ci] = cols
    return nothing
end
function store_point_solutions!(
    solutions::Array{PhysicalPointSolutions,D},
    ci::CartesianIndex{D},
    cols::Vector{Vector{Float64}},
    n::Int,
) where {D}
    solutions[ci] = PhysicalPointSolutions(cols, n)
    return nothing
end

# Compute all missing points in `[lo..hi]` atomically before committing `filled[ci] = true`.
function fill_certified_cell!(
    solutions::Array{S,D},
    filled::Array{Bool,D},
    ws::SlabWorkspace{F,IV,RW},
    lo::NTuple{D,Int},
    hi::NTuple{D,Int},
    pars::Vector{Vector{Float64}},
    p_mid::Vector{Float64},
    x_mids::Vector{Vector{F}},
    V_list::Vector{Matrix{F}},
    K_list::Vector{Vector{IV}},
    n::Int,
)::Bool where {S,D,F,IV,RW}
    m = length(x_mids)
    x_pred = Vector{F}(undef, n)
    p_pt = Vector{Float64}(undef, D)
    staged = Tuple{CartesianIndex{D},Vector{Vector{F}}}[]
    for ci in CartesianIndices(ntuple(k -> lo[k]:hi[k], D))
        filled[ci] && continue
        for k in 1:D
            p_pt[k] = pars[k][ci[k]]
        end
        cols = Vector{Vector{F}}(undef, m)
        for b in 1:m
            xm, Vb = x_mids[b], V_list[b]
            @inbounds for i in 1:n
                acc = xm[i]
                for k in 1:D
                    acc += Vb[i, k] * (p_pt[k] - p_mid[k])
                end
                x_pred[i] = acc
            end
            sol = Vector{F}(undef, n)
            polish_solution_in_tube!(sol, ws, x_pred, p_pt, K_list[b], n, D) || return false
            cols[b] = sol
        end
        push!(staged, (ci, cols))
    end
    for (ci, cols) in staged
        store_point_solutions!(solutions, ci, cols, n)
        filled[ci] = true
    end
    return true
end

function corners_match(
    solutions::Array{S,D},
    filled::Array{Bool,D},
    lo::NTuple{D,Int},
    hi::NTuple{D,Int},
    n_branches::Int,
)::Bool where {S,D}
    for mask in 0:((1 << D) - 1)
        ci = CartesianIndex(ntuple(k -> ((mask >> (k - 1)) & 1) == 0 ? lo[k] : hi[k], D))
        if filled[ci] && length(solutions[ci]) != n_branches
            return false
        end
    end
    return true
end

function pick_corner_guesses(
    ::Type{F},
    solutions::Array{S,D},
    filled::Array{Bool,D},
    lo::NTuple{D,Int},
    hi::NTuple{D,Int},
    fallback::Vector{Vector{F}},
)::Vector{Vector{F}} where {F,S,D}
    for mask in 0:((1 << D) - 1)
        ci = CartesianIndex(ntuple(k -> ((mask >> (k - 1)) & 1) == 0 ? lo[k] : hi[k], D))
        if filled[ci] && !isempty(solutions[ci])
            return extract_point_guesses(F, solutions[ci])
        end
    end
    return fallback
end

# Unified D-dimensional (D in 1, 2) binary-tree / quadtree slab subdivision (zero Core.Box).
function adaptive_subdivide!(
    ws::SlabWorkspace{F,IV,RW},
    solutions::Array{S,D},
    filled::Array{Bool,D},
    leaf_cis::Vector{CartesianIndex{D}},
    slab_slp::JointSlabSLP,
    jac,
    pars::Vector{Vector{Float64}},
    init_guesses::Vector{Vector{F}},
    param_tol::Float64,
    stability_ws::AbstractStabilityWorkspace,
)::Int where {F<:PointFloat,IV<:IntervalScalar,RW<:RumpWorkspaceUnion,S,D}
    n = slab_slp.n
    sz = size(solutions)
    queue = Tuple{NTuple{D,Int},NTuple{D,Int},Vector{Vector{F}}}[(
        ntuple(_ -> 1, D), sz, init_guesses
    )]
    P = Vector{IntervalF64}(undef, D)
    p_mid = Vector{Float64}(undef, D)
    n_skipped = 0

    while !isempty(queue)
        lo, hi, guesses = pop!(queue)
        for k in 1:D
            pa, pb = pars[k][lo[k]], pars[k][hi[k]]
            P[k] = IntervalF64(min(pa, pb), max(pa, pb))
            p_mid[k] = mid(P[k])
        end
        if !isempty(guesses) && corners_match(solutions, filled, lo, hi, length(guesses))
            ok_slab, x_mids, V_list, K_list = try_certify_adaptive_slab!(
                ws, stability_ws, jac, guesses, P, n, D, slab_slp.is_real
            )
            if ok_slab
                n_before = count(
                    ci -> !filled[ci], CartesianIndices(ntuple(k -> lo[k]:hi[k], D))
                )
                if fill_certified_cell!(
                    solutions, filled, ws, lo, hi, pars, p_mid, x_mids, V_list, K_list, n
                )
                    n_skipped += n_before
                    continue
                end
            end
        end

        can_split = ntuple(
            k -> (hi[k] - lo[k] > 1) && (abs(pars[k][hi[k]] - pars[k][lo[k]]) > param_tol),
            D,
        )
        if any(can_split)
            mids = ntuple(k -> div(lo[k] + hi[k], 2), D)
            n_ch_1 = can_split[1] ? 2 : 1
            n_ch_2 = (D == 2 && can_split[2]) ? 2 : 1
            for c2 in 1:n_ch_2, c1 in 1:n_ch_1
                child_idx = (c1, c2)
                c_lo = ntuple(
                    k -> can_split[k] ? (child_idx[k] == 1 ? lo[k] : mids[k]) : lo[k], D
                )
                c_hi = ntuple(
                    k -> can_split[k] ? (child_idx[k] == 1 ? mids[k] : hi[k]) : hi[k], D
                )
                cg = pick_corner_guesses(F, solutions, filled, c_lo, c_hi, guesses)
                push!(queue, (c_lo, c_hi, cg))
            end
        else
            for ci in CartesianIndices(ntuple(k -> lo[k]:hi[k], D))
                filled[ci] || push!(leaf_cis, ci)
            end
        end
    end
    return n_skipped
end

function solve_adaptive_sweep(
    prob::HomotopyContinuationProblem,
    method::AdaptiveSweep,
    input_array::AbstractArray{<:AbstractVector,D},
    im_tol::Float64=DEFAULT_IM_TOL,
) where {D}
    if !(D in (1, 2)) || length(input_array) <= 4
        return _solve_solutions(prob, method.method, input_array, im_tol)
    end
    # Require real, finite, monotone swept parameter grids for sound slab containment
    swept_vals = collect(values(prob.swept_parameters))
    if !all(v -> all(x -> isreal(x) && isfinite(real(x)), v), swept_vals)
        return _solve_solutions(prob, method.method, input_array, im_tol)
    end
    pars = [Float64.(real.(v)) for v in swept_vals]
    if !all(p -> issorted(p) || issorted(p; rev=true), pars)
        return _solve_solutions(prob, method.method, input_array, im_tol)
    end

    slab_slp = build_joint_slab_slp(prob, prob.swept_parameters, prob.fixed_parameters)
    sz = size(input_array)
    mid_ci = if D == 1
        CartesianIndex(cld(sz[1], 2))
    else
        CartesianIndex(cld(sz[1], 2), cld(sz[2], 2))
    end
    anchor_cis = if D == 1
        unique(CartesianIndex{1}[CartesianIndex(1), mid_ci, CartesianIndex(sz[1])])
    else
        unique(
            CartesianIndex{2}[
                CartesianIndex(1, 1),
                CartesianIndex(sz[1], 1),
                CartesianIndex(1, sz[2]),
                CartesianIndex(sz[1], sz[2]),
                mid_ci,
            ],
        )
    end

    anchor_inputs = [input_array[ci] for ci in anchor_cis]
    anchor_sols, anchor_cert = _solve_solutions(prob, method.method, anchor_inputs, im_tol)
    is_phys = anchor_sols isa Array{PhysicalPointSolutions}
    has_orbits = is_phys && any(ps -> !isempty(ps.orbit_sizes), anchor_sols)
    # Fall back to direct solve if anchor tracking had infinity/failures, symmetry orbit
    # multiplicities, or complex coefficients under PhysicalOnly.
    if has_orbits ||
        (is_phys && !slab_slp.is_real) ||
        anchor_cert.at_infinity > 0 ||
        anchor_cert.failed > 0 ||
        anchor_cert.unresolved_collisions > 0
        return _solve_solutions(prob, method.method, input_array, im_tol)
    end

    jac = prob.jacobian
    do_stab =
        method.check_stability &&
        slab_slp.is_real &&
        jac isa CompiledImplicitJacobian &&
        !jac.is_complex &&
        jac.n == slab_slp.n
    stability_ws = do_stab ? LyapunovStabilityWorkspace(jac) : NoStabilityCheck()

    filled = fill(false, sz)
    leaf_cis = CartesianIndex{D}[]
    n_skipped = 0

    if is_phys
        solutions = Array{PhysicalPointSolutions,D}(undef, sz)
        for (idx, ci) in enumerate(anchor_cis)
            solutions[ci] = anchor_sols[idx]
            filled[ci] = true
        end
        n_skipped = adaptive_subdivide!(
            SlabWorkspace(Float64, slab_slp),
            solutions,
            filled,
            leaf_cis,
            slab_slp,
            jac,
            pars,
            extract_point_guesses(Float64, solutions[mid_ci]),
            method.param_tol,
            stability_ws,
        )
        unique!(leaf_cis)
        leaf_cert = anchor_cert
        if !isempty(leaf_cis)
            leaf_sols, leaf_cert = _solve_solutions(
                prob, method.method, [input_array[ci] for ci in leaf_cis], im_tol
            )
            for (idx, ci) in enumerate(leaf_cis)
                solutions[ci] = leaf_sols[idx]
            end
        end
        out_sols = solutions
    else
        solutions = Array{Vector{Vector{ComplexF64}},D}(undef, sz)
        for (idx, ci) in enumerate(anchor_cis)
            solutions[ci] = [ComplexF64.(s) for s in anchor_sols[idx] if all(isfinite, s)]
            filled[ci] = true
        end
        n_skipped = adaptive_subdivide!(
            SlabWorkspace(ComplexF64, slab_slp),
            solutions,
            filled,
            leaf_cis,
            slab_slp,
            jac,
            pars,
            solutions[mid_ci],
            method.param_tol,
            stability_ws,
        )
        unique!(leaf_cis)
        leaf_cert = anchor_cert
        if !isempty(leaf_cis)
            leaf_sols, leaf_cert = _solve_solutions(
                prob, method.method, [input_array[ci] for ci in leaf_cis], im_tol
            )
            for (idx, ci) in enumerate(leaf_cis)
                solutions[ci] = [ComplexF64.(s) for s in leaf_sols[idx] if all(isfinite, s)]
            end
        end
        out_sols = pad_solutions(solutions)
    end

    n_solved = length(anchor_cis) + length(leaf_cis)
    # Real-only tube skipping cannot rule out detached isolas born inside an interior slab,
    # so downgrade to HEURISTIC whenever real-only interior points were skipped.
    combined_level =
        if anchor_cert.level == CompletenessLevel.INCOMPLETE ||
            leaf_cert.level == CompletenessLevel.INCOMPLETE
            CompletenessLevel.INCOMPLETE
        elseif is_phys && n_skipped > 0
            CompletenessLevel.HEURISTIC
        else
            leaf_cert.level
        end
    cert = CompletenessCertificate(;
        level=combined_level,
        method="AdaptiveSweep($(anchor_cert.method); solved=$(n_solved)/$(length(input_array)))",
        paths_tracked=anchor_cert.paths_tracked +
                      (isempty(leaf_cis) ? 0 : leaf_cert.paths_tracked),
        unique_finite=max(anchor_cert.unique_finite, leaf_cert.unique_finite),
        at_infinity=anchor_cert.at_infinity +
                    (isempty(leaf_cis) ? 0 : leaf_cert.at_infinity),
        failed=anchor_cert.failed + (isempty(leaf_cis) ? 0 : leaf_cert.failed),
        unresolved_collisions=anchor_cert.unresolved_collisions +
                              (isempty(leaf_cis) ? 0 : leaf_cert.unresolved_collisions),
        boxes_unverified=anchor_cert.boxes_unverified +
                         (isempty(leaf_cis) ? 0 : leaf_cert.boxes_unverified),
        margin=min(anchor_cert.margin, leaf_cert.margin),
    )
    return out_sols, cert
end
