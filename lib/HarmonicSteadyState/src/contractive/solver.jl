# Multithreaded SLP-backed Krawczyk branch-and-bound + nonlinear Schur solver for
# `ContractiveReduction`, reusing `AlgebraicCertifierRealWorkspace`, `certify_krawczyk!`,
# `record_distinct_box!`, and `enclose_inverse!` from `Certification/algebraic_krawczyk.jl`.

struct ContractiveTaskWorkspace
    alg::AlgebraicCertifierRealWorkspace
    coeff_f64::SLP.Interpreter{Vector{Float64}}
    coeff_buf::Vector{Float64}
    x0_buf::Vector{Float64}
end

function ContractiveTaskWorkspace(model::ContractiveSLPModel)
    return ContractiveTaskWorkspace(
        AlgebraicCertifierWorkspace(
            Float64, model.seq_eval, model.seq_jac, model.nvars, model.npars
        ),
        SLP.Interpreter(Vector{Float64}, model.coeff_seq),
        Vector{Float64}(undef, model.n_nl_coeffs),
        Vector{Float64}(undef, model.nvars),
    )
end

# Preallocated Schur-reduction scratch buffers (only allocated when `dA > 0`).
struct SchurEvalContext
    nvars::Int
    dA::Int
    dU::Int
    idx_A::Vector{Int}
    idx_U::Vector{Int}
    x_u_guess::Vector{Float64}
    r_u_f64::Vector{Float64}
    J_uu_f64::Matrix{Float64}
    R_uu::Matrix{Float64}
    ipiv_u::Vector{BlasInt}
    X_U_box::Vector{IntervalF64}
    r_u_iv::Vector{IntervalF64}
    du_iv::Vector{IntervalF64}
    dx_u_iv::Vector{IntervalF64}
    J_uu_iv::Matrix{IntervalF64}
    E_uu_iv::Matrix{IntervalF64}
    J_uu_inv_iv::Matrix{IntervalF64}
    J_au_iv::Matrix{IntervalF64}
    J_ua_iv::Matrix{IntervalF64}
    tmp_ua_iv::Matrix{IntervalF64}
    corr_aa_iv::Matrix{IntervalF64}
    J_red_iv::Matrix{IntervalF64}
    J_red_f64::Matrix{Float64}
    Y_A::Matrix{Float64}
    YJ_A::Matrix{IntervalF64}
    M_A::Matrix{IntervalF64}
    r_c_iv::Vector{IntervalF64}
    dx0_iv::Vector{IntervalF64}
    dx_a_iv::Vector{IntervalF64}
    m_dx_iv::Vector{IntervalF64}
    ipiv_a::Vector{BlasInt}
    rump_u::RumpRealWorkspace
    rump_a::RumpRealWorkspace
end

function SchurEvalContext(
    nvars::Int, idx_A::Vector{Int}, idx_U::Vector{Int}, box_full::Vector{IntervalF64}
)
    dA, dU = length(idx_A), length(idx_U)
    x_u = Float64[mid(box_full[v]) for v in idx_U]
    return SchurEvalContext(
        nvars,
        dA,
        dU,
        idx_A,
        idx_U,
        x_u,
        Vector{Float64}(undef, dU),
        Matrix{Float64}(undef, dU, dU),
        Matrix{Float64}(undef, dU, dU),
        Vector{BlasInt}(undef, dU),
        Vector{IntervalF64}(undef, dU),
        Vector{IntervalF64}(undef, dU),
        Vector{IntervalF64}(undef, dU),
        Vector{IntervalF64}(undef, dU),
        Matrix{IntervalF64}(undef, dU, dU),
        Matrix{IntervalF64}(undef, dU, dU),
        Matrix{IntervalF64}(undef, dU, dU),
        Matrix{IntervalF64}(undef, dA, dU),
        Matrix{IntervalF64}(undef, dU, dA),
        Matrix{IntervalF64}(undef, dU, dA),
        Matrix{IntervalF64}(undef, dA, dA),
        Matrix{IntervalF64}(undef, dA, dA),
        Matrix{Float64}(undef, dA, dA),
        Matrix{Float64}(undef, dA, dA),
        Matrix{IntervalF64}(undef, dA, dA),
        Matrix{IntervalF64}(undef, dA, dA),
        Vector{IntervalF64}(undef, dA),
        Vector{IntervalF64}(undef, dA),
        Vector{IntervalF64}(undef, dA),
        Vector{IntervalF64}(undef, dA),
        Vector{BlasInt}(undef, dA),
        RumpRealWorkspace(dU),
        RumpRealWorkspace(dA),
    )
end

# Solve `F_U(x_A, x_U) = 0` for `x_U*(x_A)` via damped SLP Newton.
function solve_bath_newton!(
    ctx::SchurEvalContext, ws::ContractiveTaskWorkspace, x_A::Vector{Float64}
)::Bool
    dU, dA = ctx.dU, ctx.dA
    dU == 0 && return true
    alg = ws.alg
    @inbounds for i in 1:dA
        alg.x_tilde[ctx.idx_A[i]] = x_A[i]
    end
    for attempt in 1:2
        attempt == 2 && fill!(ctx.x_u_guess, 0.0)
        for _ in 1:25
            @inbounds for i in 1:dU
                alg.x_tilde[ctx.idx_U[i]] = ctx.x_u_guess[i]
            end
            eval_slp_jacobian!(alg.r_pt, alg.J_pt, alg.jac_pt_interp, alg.x_tilde, alg.p_pt)
            r_max = 0.0
            @inbounds for i in 1:dU
                rv = alg.r_pt[ctx.idx_U[i]]
                ctx.r_u_f64[i] = rv
                r_max = max(r_max, abs(rv))
            end
            isfinite(r_max) || break
            r_max <= 1e-13 && return true
            @inbounds for j in 1:dU, i in 1:dU
                ctx.J_uu_f64[i, j] = alg.J_pt[ctx.idx_U[i], ctx.idx_U[j]]
            end
            _, _, info = LAPACK.getrf!(ctx.J_uu_f64, ctx.ipiv_u; check=false)
            info == 0 || break
            LAPACK.getrs!('N', ctx.J_uu_f64, ctx.ipiv_u, ctx.r_u_f64)
            s_max = maximum(abs, ctx.r_u_f64; init=0.0)
            isfinite(s_max) || break
            damp = s_max > 2.0 ? (2.0 / s_max) : 1.0
            @inbounds for i in 1:dU
                ctx.x_u_guess[i] -= damp * ctx.r_u_f64[i]
            end
            s_max <= 1e-13 * max(1.0, maximum(abs, ctx.x_u_guess; init=0.0)) && return true
        end
    end
    return false
end

# Enclose `x_U*(X_A)` via parametric bath Krawczyk and `J_UU(X_A, X_U)^{-1}` via `enclose_inverse!`.
function enclose_bath_and_inverse!(
    ctx::SchurEvalContext,
    ws::ContractiveTaskWorkspace,
    X_A::Vector{IntervalF64},
    x_A_mid::Vector{Float64},
)::Bool
    dU, dA = ctx.dU, ctx.dA
    dU == 0 && return true
    solve_bath_newton!(ctx, ws, x_A_mid) || return false
    alg = ws.alg
    @inbounds for i in 1:dA
        alg.x_tilde[ctx.idx_A[i]] = x_A_mid[i]
        alg.x0[ctx.idx_A[i]] = X_A[i]
    end
    @inbounds for i in 1:dU
        alg.x_tilde[ctx.idx_U[i]] = ctx.x_u_guess[i]
        alg.x0[ctx.idx_U[i]] = IntervalF64(ctx.x_u_guess[i])
    end
    eval_slp_jacobian!(alg.r_pt, alg.J_pt, alg.jac_pt_interp, alg.x_tilde, alg.p_pt)
    @inbounds for j in 1:dU, i in 1:dU
        ctx.J_uu_f64[i, j] = alg.J_pt[ctx.idx_U[i], ctx.idx_U[j]]
    end
    invert_lu!(ctx.R_uu, ctx.J_uu_f64, ctx.ipiv_u) || return false

    eval_slp!(alg.r0, alg.eval_interp, alg.x0, alg.ip)
    @inbounds for i in 1:dU
        ctx.r_u_iv[i] = alg.r0[ctx.idx_U[i]]
    end
    all(isbounded, ctx.r_u_iv) || return false
    sqr_mul!(ctx.du_iv, ctx.R_uu, ctx.r_u_iv)
    all(isbounded, ctx.du_iv) || return false

    for scale in (4.0, 16.0)
        @inbounds for i in 1:dU
            r_i = max(scale * mag(ctx.du_iv[i]), 1e-11)
            um = ctx.x_u_guess[i]
            ctx.X_U_box[i] = symmetric_box(um, r_i)
            alg.x0[ctx.idx_U[i]] = ctx.X_U_box[i]
        end
        eval_slp_jacobian!(alg.u_scratch, alg.J_box, alg.jac_interp, alg.x0, alg.ip)
        @inbounds for j in 1:dU, i in 1:dU
            ctx.J_uu_iv[i, j] = alg.J_box[ctx.idx_U[i], ctx.idx_U[j]]
        end
        all(isbounded, ctx.J_uu_iv) || continue
        enclose_inverse!(ctx.J_uu_inv_iv, ctx.R_uu, ctx.J_uu_iv, ctx.E_uu_iv, ctx.rump_u) ||
            continue
        @inbounds for i in 1:dU
            ctx.dx_u_iv[i] = ctx.X_U_box[i] - ctx.x_u_guess[i]
        end
        sqr_mul!(ctx.r_u_iv, ctx.E_uu_iv, ctx.dx_u_iv)
        ok_u = true
        @inbounds for i in 1:dU
            ku = (ctx.x_u_guess[i] - ctx.du_iv[i]) + ctx.r_u_iv[i]
            ok_u &= isbounded(ku) && (ku ⊆ ctx.X_U_box[i])
            ctx.X_U_box[i] = ku
        end
        ok_u && return true
    end
    return false
end

# Extended interval division `[a] / [b]` intersected with `x`, splitting when `0 in b`.
@inline function extended_interval_division_intersect(
    x::IntervalF64, a::IntervalF64, b::IntervalF64
)::Tuple{Bool,IntervalF64,Bool,IntervalF64}
    if !(0.0 in b)
        r = intersect(x, a / b)
        return isempty(r), r, false, IntervalF64(NaN)
    end
    (0.0 in a) && return false, x, false, IntervalF64(NaN)
    lo_hi, hi_lo = if a.lo > 0.0
        (b.lo < 0.0 ? round_up(a.lo / b.lo) : -Inf, b.hi > 0.0 ? round_down(a.lo / b.hi) : Inf)
    else
        (b.hi > 0.0 ? round_up(a.hi / b.hi) : -Inf, b.lo < 0.0 ? round_down(a.hi / b.lo) : Inf)
    end
    r1 = lo_hi >= x.lo ? intersect(x, IntervalF64(-Inf, lo_hi)) : IntervalF64(NaN)
    r2 = hi_lo <= x.hi ? intersect(x, IntervalF64(hi_lo, Inf)) : IntervalF64(NaN)
    e1, e2 = isempty(r1), isempty(r2)
    e1 && e2 && return true, IntervalF64(NaN), false, IntervalF64(NaN)
    !e1 && e2 && return false, r1, false, IntervalF64(NaN)
    e1 && !e2 && return false, r2, false, IntervalF64(NaN)
    return false, r1, true, r2
end

function extended_interval_gauss_seidel!(
    X::Vector{IntervalF64},
    c::Vector{Float64},
    dx0::Vector{IntervalF64},
    YJ::Matrix{IntervalF64},
)::Tuple{Bool,Bool,Vector{IntervalF64}}
    d = length(X)
    @inbounds for i in 1:d
        rhs = -dx0[i]
        for j in 1:d
            j == i && continue
            rhs = rhs - YJ[i, j] * (X[j] - c[j])
        end
        emp, r1, has2, r2 = extended_interval_division_intersect(X[i] - c[i], rhs, YJ[i, i])
        emp && return true, false, IntervalF64[]
        if has2
            b2 = copy(X)
            X[i] = intersect(X[i], r1 + c[i])
            b2[i] = intersect(b2[i], r2 + c[i])
            isempty(X[i]) && isempty(b2[i]) && return true, false, IntervalF64[]
            isempty(X[i]) && (X[i]=b2[i]; return false, false, IntervalF64[])
            isempty(b2[i]) && return false, false, IntervalF64[]
            return false, true, b2
        end
        ni = intersect(X[i], r1 + c[i])
        isempty(ni) && return true, false, IntervalF64[]
        X[i] = ni
    end
    return false, false, IntervalF64[]
end

function krawczyk_step_active!(
    ctx::SchurEvalContext, ws::ContractiveTaskWorkspace, X_A::Vector{IntervalF64}
)::Tuple{KrawczykStatus.T,Vector{IntervalF64},Bool,Vector{IntervalF64}}
    dA, dU = ctx.dA, ctx.dU
    alg = ws.alg
    c_A = Float64[mid(X_A[i]) for i in 1:dA]

    if dU == 0
        @inbounds for i in 1:dA
            alg.x_tilde[ctx.idx_A[i]] = c_A[i]
            alg.x0[ctx.idx_A[i]] = X_A[i]
        end
        eval_slp!(alg.r0, alg.eval_interp, alg.x0, alg.ip)
        for i in 1:dA
            fi = alg.r0[ctx.idx_A[i]]
            isbounded(fi) &&
                !(0.0 in fi) &&
                return KrawczykStatus.EXCLUDED, X_A, false, IntervalF64[]
        end
        @inbounds for i in 1:dA
            alg.ix[ctx.idx_A[i]] = IntervalF64(c_A[i])
        end
        eval_slp!(alg.r0, alg.eval_interp, alg.ix, alg.ip)
        @inbounds for i in 1:dA
            ctx.r_c_iv[i] = alg.r0[ctx.idx_A[i]]
        end
        all(isbounded, ctx.r_c_iv) ||
            return KrawczykStatus.UNDECIDED, X_A, false, IntervalF64[]

        eval_slp_jacobian!(alg.r_pt, alg.J_pt, alg.jac_pt_interp, alg.x_tilde, alg.p_pt)
        @inbounds for j in 1:dA, i in 1:dA
            ctx.J_red_f64[i, j] = alg.J_pt[ctx.idx_A[i], ctx.idx_A[j]]
        end
        invert_lu!(ctx.Y_A, ctx.J_red_f64, ctx.ipiv_a) ||
            return KrawczykStatus.UNDECIDED, X_A, false, IntervalF64[]

        eval_slp_jacobian!(alg.u_scratch, alg.J_box, alg.jac_interp, alg.x0, alg.ip)
        @inbounds for j in 1:dA, i in 1:dA
            ctx.J_red_iv[i, j] = alg.J_box[ctx.idx_A[i], ctx.idx_A[j]]
        end
        all(isbounded, ctx.J_red_iv) ||
            return KrawczykStatus.UNDECIDED, X_A, false, IntervalF64[]
    else
        enclose_bath_and_inverse!(ctx, ws, X_A, c_A) ||
            return KrawczykStatus.UNDECIDED, X_A, false, IntervalF64[]
        @inbounds for i in 1:dA
            alg.ix[ctx.idx_A[i]] = IntervalF64(c_A[i])
        end
        @inbounds for i in 1:dU
            alg.ix[ctx.idx_U[i]] = IntervalF64(ctx.x_u_guess[i])
        end
        eval_slp!(alg.r0, alg.eval_interp, alg.ix, alg.ip)
        @inbounds for i in 1:dU
            ctx.r_u_iv[i] = alg.r0[ctx.idx_U[i]]
        end
        sqr_mul!(ctx.du_iv, ctx.J_uu_inv_iv, ctx.r_u_iv)
        @inbounds for i in 1:dU
            alg.ix[ctx.idx_U[i]] = IntervalF64(ctx.x_u_guess[i]) - ctx.du_iv[i]
        end
        eval_slp!(alg.r0, alg.eval_interp, alg.ix, alg.ip)
        @inbounds for i in 1:dA
            ctx.r_c_iv[i] = alg.r0[ctx.idx_A[i]]
        end
        all(isbounded, ctx.r_c_iv) ||
            return KrawczykStatus.UNDECIDED, X_A, false, IntervalF64[]

        @inbounds for i in 1:dA
            alg.x0[ctx.idx_A[i]] = X_A[i]
        end
        @inbounds for i in 1:dU
            alg.x0[ctx.idx_U[i]] = ctx.X_U_box[i]
        end
        eval_slp_jacobian!(alg.u_scratch, alg.J_box, alg.jac_interp, alg.x0, alg.ip)
        @inbounds for j in 1:dA, i in 1:dA
            ctx.J_red_iv[i, j] = alg.J_box[ctx.idx_A[i], ctx.idx_A[j]]
        end
        @inbounds for j in 1:dU, i in 1:dA
            ctx.J_au_iv[i, j] = alg.J_box[ctx.idx_A[i], ctx.idx_U[j]]
        end
        @inbounds for j in 1:dA, i in 1:dU
            ctx.J_ua_iv[i, j] = alg.J_box[ctx.idx_U[i], ctx.idx_A[j]]
        end
        sqr_mul!(ctx.tmp_ua_iv, ctx.J_uu_inv_iv, ctx.J_ua_iv)
        sqr_mul!(ctx.corr_aa_iv, ctx.J_au_iv, ctx.tmp_ua_iv)
        @inbounds for j in 1:dA, i in 1:dA
            ctx.J_red_iv[i, j] = ctx.J_red_iv[i, j] - ctx.corr_aa_iv[i, j]
            ctx.J_red_f64[i, j] = mid(ctx.J_red_iv[i, j])
        end
        all(isbounded, ctx.J_red_iv) ||
            return KrawczykStatus.UNDECIDED, X_A, false, IntervalF64[]
        invert_lu!(ctx.Y_A, ctx.J_red_f64, ctx.ipiv_a) ||
            return KrawczykStatus.UNDECIDED, X_A, false, IntervalF64[]
    end

    sqr_mul_rump!(ctx.YJ_A, ctx.Y_A, ctx.J_red_iv, ctx.rump_a)
    sqr_mul!(ctx.dx0_iv, ctx.Y_A, ctx.r_c_iv)
    @inbounds for j in 1:dA, i in 1:dA
        ctx.M_A[i, j] = i == j ? (IntervalF64(1.0) - ctx.YJ_A[i, i]) : -ctx.YJ_A[i, j]
    end
    @inbounds for i in 1:dA
        ctx.dx_a_iv[i] = X_A[i] - c_A[i]
    end
    sqr_mul!(ctx.m_dx_iv, ctx.M_A, ctx.dx_a_iv)

    K_box = Vector{IntervalF64}(undef, dA)
    all_int = true
    @inbounds for i in 1:dA
        ki = (c_A[i] - ctx.dx0_iv[i]) + ctx.m_dx_iv[i]
        K_box[i] = ki
        isbounded(ki) || return KrawczykStatus.UNDECIDED, X_A, false, IntervalF64[]
        isempty(intersect(X_A[i], ki)) &&
            return KrawczykStatus.EXCLUDED, X_A, false, IntervalF64[]
        all_int &= isinterior(ki, X_A[i])
    end
    if all_int && inf_norm_bound(ctx.M_A) < 1.0
        return KrawczykStatus.CERTIFIED, K_box, false, IntervalF64[]
    end
    X_new = IntervalF64[intersect(X_A[i], K_box[i]) for i in 1:dA]
    excl, did_split, split_box = extended_interval_gauss_seidel!(
        X_new, c_A, ctx.dx0_iv, ctx.YJ_A
    )
    excl && return KrawczykStatus.EXCLUDED, X_new, false, IntervalF64[]
    return KrawczykStatus.UNDECIDED, X_new, did_split, split_box
end

# Lift active midpoint of `I_A` to full R^n and run full-space Krawczyk certification.
function lift_active_midpoint_root!(
    ctx::SchurEvalContext,
    ws::ContractiveTaskWorkspace,
    I_A::Vector{IntervalF64},
    tol::Float64,
)::Bool
    dA, dU = ctx.dA, ctx.dU
    alg = ws.alg
    x_A_m = Float64[mid(I_A[i]) for i in 1:dA]
    dU > 0 && solve_bath_newton!(ctx, ws, x_A_m)
    @inbounds for i in 1:dA
        alg.x_tilde[ctx.idx_A[i]] = x_A_m[i]
    end
    @inbounds for i in 1:dU
        alg.x_tilde[ctx.idx_U[i]] = ctx.x_u_guess[i]
    end
    return certify_krawczyk!(alg; eps_floor=max(tol, 1e-12))
end

# Lift a Krawczyk-certified active box `(I_A, U_A)` and record its full-space uniqueness box.
function lift_and_certify_full_root!(
    records::Vector{Tuple{Vector{IntervalF64},Vector{IntervalF64}}},
    ctx::SchurEvalContext,
    ws::ContractiveTaskWorkspace,
    I_A::Vector{IntervalF64},
    U_A::Vector{IntervalF64},
    tol::Float64,
)::Bool
    lift_active_midpoint_root!(ctx, ws, I_A, tol) || return false
    alg = ws.alg
    I_full = copy(alg.x1)
    U_full = copy(alg.x0)
    @inbounds for i in 1:ctx.dA
        U_full[ctx.idx_A[i]] = hull(U_full[ctx.idx_A[i]], U_A[i])
    end
    record_distinct_box!(records, I_full, U_full, alg)
    return true
end

# Seam-box fallback: only clears `X_cur` when the full-space uniqueness box covers `X_cur`.
function certify_seam_box!(
    records::Vector{Tuple{Vector{IntervalF64},Vector{IntervalF64}}},
    ctx::SchurEvalContext,
    ws::ContractiveTaskWorkspace,
    X_cur::Vector{IntervalF64},
    tol::Float64,
)::Bool
    lift_active_midpoint_root!(ctx, ws, X_cur, tol) || return false
    alg = ws.alg
    I_full = copy(alg.x1)
    U_full = copy(alg.x0)
    all(i -> X_cur[i] ⊆ U_full[ctx.idx_A[i]], 1:ctx.dA) || return false
    record_distinct_box!(records, I_full, U_full, alg)
    return true
end

function solve_contractive_point!(
    model::ContractiveSLPModel,
    ws::ContractiveTaskWorkspace,
    p_vec::AbstractVector,
    method::ContractiveReduction,
)::Tuple{PhysicalPointSolutions,CompletenessLevel.T,Int,Float64}
    n, np = model.nvars, model.npars
    alg = ws.alg
    @inbounds for j in 1:np
        pj = Float64(real(p_vec[j]))
        alg.p_pt[j] = pj
        alg.ip[j] = IntervalF64(pj)
    end
    net = extract_point_network(
        model,
        alg.p_pt,
        ws.coeff_f64,
        ws.coeff_buf,
        alg.jac_pt_interp,
        ws.x0_buf,
        alg.r_pt,
        alg.J_pt,
    )
    is_box_mode = model.has_user_box
    if is_box_mode && any(i -> !isbounded(model.user_box[i]), 1:n)
        return PhysicalPointSolutions(n), CompletenessLevel.INCOMPLETE, 1, NaN
    end

    lmi = auto_partition_lmi(net, method.max_active, HC.seed(method.run))
    lmi.certified || return PhysicalPointSolutions(n), CompletenessLevel.INCOMPLETE, 1, NaN

    target_level =
        is_box_mode ? CompletenessLevel.CERTIFIED_BOX : CompletenessLevel.CERTIFIED_CAP
    box_full = if is_box_mode
        copy(model.user_box)
    else
        ok_b, b_glob = compute_global_bounding_box(net, lmi.A, lmi.U, lmi.w_U, lmi.μ_cert)
        ok_b || return PhysicalPointSolutions(n),
        CompletenessLevel.INCOMPLETE, 1,
        lmi.μ_cert
        b_glob
    end

    idx_A = Int[v for s in lmi.A for v in net.sites[s].var_indices]
    idx_U = Int[v for s in lmi.U for v in net.sites[s].var_indices]

    # Fast path m = 0 (global unique contraction): zero Schur allocation, single Newton + Krawczyk
    if isempty(idx_A)
        @inbounds for i in 1:n
            alg.x_tilde[i] = mid(box_full[i])
        end
        for _ in 1:25
            eval_slp_jacobian!(alg.r_pt, alg.J_pt, alg.jac_pt_interp, alg.x_tilde, alg.p_pt)
            all(isfinite, alg.r_pt) && all(isfinite, alg.J_pt) || break
            maximum(abs, alg.r_pt; init=0.0) <= 1e-13 && break
            _, _, info = LAPACK.getrf!(alg.J_pt, alg.ipiv; check=false)
            info == 0 || break
            copyto!(alg.x_step, alg.r_pt)
            LAPACK.getrs!('N', alg.J_pt, alg.ipiv, alg.x_step)
            snrm = maximum(abs, alg.x_step; init=0.0)
            isfinite(snrm) || break
            damp = snrm > 2.0 ? (2.0 / snrm) : 1.0
            @inbounds for i in 1:n
                alg.x_tilde[i] -= damp * alg.x_step[i]
            end
            snrm <= 1e-13 * max(1.0, maximum(abs, alg.x_tilde; init=0.0)) && break
        end
        if certify_krawczyk!(alg; eps_floor=max(method.tol, 1e-12))
            if is_box_mode && any(i -> isdisjoint(alg.x1[i], box_full[i]), 1:n)
                return PhysicalPointSolutions(n), target_level, 0, lmi.μ_cert
            end
            mat = Matrix{Float64}(undef, n, 1)
            @inbounds for i in 1:n
                mat[i, 1] = mid(alg.x1[i])
            end
            return PhysicalPointSolutions(mat), target_level, 0, lmi.μ_cert
        end
        return PhysicalPointSolutions(n), CompletenessLevel.INCOMPLETE, 1, lmi.μ_cert
    end

    # Depth-first Krawczyk branch-and-bound over active box B_A (preserves bath warm-start)
    ctx = SchurEvalContext(n, idx_A, idx_U, box_full)
    dA = ctx.dA
    stack = Vector{IntervalF64}[IntervalF64[box_full[v] for v in idx_A]]
    records = Tuple{Vector{IntervalF64},Vector{IntervalF64}}[]
    boxes_processed = 0
    unverified = 0

    while !isempty(stack)
        if boxes_processed >= method.max_boxes
            unverified += length(stack)
            break
        end
        X = pop!(stack)
        boxes_processed += 1

        covered = any(records) do (_, U_full)
            return all(i -> X[i] ⊆ U_full[idx_A[i]], 1:dA)
        end
        covered && continue

        status = KrawczykStatus.UNDECIDED
        X_cur = X
        for _ in 1:3
            st, K_or_X, did_split, split_box = krawczyk_step_active!(ctx, ws, X_cur)
            if st == KrawczykStatus.EXCLUDED
                status = KrawczykStatus.EXCLUDED
                break
            elseif st == KrawczykStatus.CERTIFIED
                if lift_and_certify_full_root!(records, ctx, ws, K_or_X, X_cur, method.tol)
                    status = KrawczykStatus.CERTIFIED
                    break
                end
                X_cur = K_or_X
            else
                did_split && push!(stack, split_box)
                old_w = maximum(diam, X_cur; init=0.0)
                X_cur = K_or_X
                maximum(diam, X_cur; init=0.0) > 0.5 * old_w && break
            end
        end
        (status == KrawczykStatus.EXCLUDED || status == KrawczykStatus.CERTIFIED) &&
            continue

        best_dim = 1
        max_w = diam(X_cur[1])
        for i in 2:dA
            wi = diam(X_cur[i])
            wi > max_w && ((max_w, best_dim) = (wi, i))
        end
        if max_w <= method.tol
            if !certify_seam_box!(records, ctx, ws, X_cur, method.tol)
                unverified += 1
            end
            continue
        end
        m_val = mid(X_cur[best_dim])
        left, right = copy(X_cur), copy(X_cur)
        left[best_dim] = IntervalF64(X_cur[best_dim].lo, m_val)
        right[best_dim] = IntervalF64(m_val, X_cur[best_dim].hi)
        push!(stack, right, left)
    end

    kept = if is_box_mode
        [I_box for (I_box, _) in records if all(i -> !isdisjoint(I_box[i], box_full[i]), 1:n)]
    else
        [I_box for (I_box, _) in records]
    end
    mat = Matrix{Float64}(undef, n, length(kept))
    for (k, I_box) in enumerate(kept)
        @inbounds for i in 1:n
            mat[i, k] = mid(I_box[i])
        end
    end
    final_level = unverified == 0 ? target_level : CompletenessLevel.INCOMPLETE
    return PhysicalPointSolutions(mat), final_level, unverified, lmi.μ_cert
end

function solve_contractive_sweep(
    prob::HomotopyContinuationProblem,
    method::ContractiveReduction,
    input_array::AbstractArray{<:AbstractVector,D},
)::Tuple{Array{PhysicalPointSolutions,D},CompletenessCertificate} where {D}
    model = build_contractive_slp_model(prob, method)
    model.is_real_system || throw(
        ArgumentError(
            "`ContractiveReduction` requires a polynomial/smooth system with real coefficients.",
        ),
    )
    sz = size(input_array)
    n_pts = length(input_array)
    sols = Array{PhysicalPointSolutions,D}(undef, sz)
    levels = fill(CompletenessLevel.CERTIFIED_CAP, n_pts)
    unver = zeros(Int, n_pts)
    margins = fill(Inf, n_pts)

    nt = _worker_count(HC.executor(method.run), n_pts)
    _run_chunks!(n_pts; nt, single_thread_blas=true) do lo, hi
        ws = ContractiveTaskWorkspace(model)
        for idx in lo:hi
            ps, lv, uv, mg = solve_contractive_point!(model, ws, input_array[idx], method)
            sols[idx] = ps
            levels[idx] = lv
            unver[idx] = uv
            margins[idx] = mg
        end
    end

    total_unver = sum(unver)
    min_margin = minimum(m -> isfinite(m) ? m : Inf, margins; init=Inf)
    worst_level = if total_unver > 0 || any(==(CompletenessLevel.INCOMPLETE), levels)
        CompletenessLevel.INCOMPLETE
    elseif any(==(CompletenessLevel.CERTIFIED_BOX), levels)
        CompletenessLevel.CERTIFIED_BOX
    else
        CompletenessLevel.CERTIFIED_CAP
    end
    cert = CompletenessCertificate(;
        level=worst_level,
        method=model.has_user_box ? "ContractiveReduction(box)" : "ContractiveReduction",
        paths_tracked=0,
        unique_finite=maximum(length, sols; init=0),
        at_infinity=0,
        failed=0,
        unresolved_collisions=0,
        boxes_unverified=total_unver,
        margin=isfinite(min_margin) ? min_margin : NaN,
    )
    return sols, cert
end
