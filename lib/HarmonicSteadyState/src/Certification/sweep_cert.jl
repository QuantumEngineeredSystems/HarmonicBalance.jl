# Universal 1st-order Mean-Value Continuous-Parameter-Slab Krawczyk (`certify_sweep!`)
# with branch-swap detection/repair and outward-rounded modal Ostrowski-Schneider
# interval Lyapunov stability invariance.

"""
    SlabStatus

Per-slab certification verdict returned inside [`HarmonicSteadyState.SweepCertificate`](@ref):
- `SlabStatus.CERTIFIED_COMPLETE`: all generic real and complex-conjugate branches certified
  disjointly across the continuous parameter slab (constant real count, zero hidden isolas).
- `SlabStatus.CERTIFIED_BRANCHES`: tracked real branches are smooth, fold-free, and
  non-swapping across the slab (e.g. `PhysicalOnly`; detached isolas not ruled out).
- `SlabStatus.BIFURCATION_OR_UNCERTIFIED`: slab straddles a fold, pitchfork, Hopf crossing,
  or hits the Float64 conditioning floor.
"""
module SlabStatus
@enum T::UInt8 begin
    CERTIFIED_COMPLETE = 0
    CERTIFIED_BRANCHES = 1
    BIFURCATION_OR_UNCERTIFIED = 2
end
end

"""
    SweepCertificate{D}

Continuous-parameter-slab certification result returned by [`certify_sweep!`](@ref) for a
`D`-dimensional sweep (`D == 1` intervals or `D == 2` cells).

# Fields
$(TYPEDFIELDS)
"""
struct SweepCertificate{D}
    """Per-slab certification status (`size(res.solutions) .- 1`)."""
    status::Array{SlabStatus.T,D}
    """True on slabs where outward-rounded interval Lyapunov proves no Hopf crossing."""
    stability_certified::Array{Bool,D}
    """Number of `NearestSorting` branch swaps repaired by certified tube matching."""
    swaps_repaired::Int
    """Worst-case certified `L_inf` tube half-width across certified slabs (`0.0` if none)."""
    max_tube_radius::Float64
end

function Base.show(io::IO, sc::SweepCertificate{D}) where {D}
    n_tot = length(sc.status)
    n_comp = count(==(SlabStatus.CERTIFIED_COMPLETE), sc.status)
    n_br = count(==(SlabStatus.CERTIFIED_BRANCHES), sc.status)
    return print(
        io,
        "SweepCertificate{",
        D,
        "}(complete=",
        n_comp,
        "/",
        n_tot,
        ", branches=",
        n_br,
        ", uncertified=",
        n_tot - n_comp - n_br,
        ", swaps_repaired=",
        sc.swaps_repaired,
        ")",
    )
end

struct JointSlabSLP
    spec::SLP.SystemSpec
    n::Int
    d::Int
    n_fixed::Int
    fixed_vals_f64::Vector{Float64}
    fixed_vals_c64::Vector{ComplexF64}
    is_real::Bool
end

function build_joint_slab_slp(
    prob::HomotopyContinuationProblem, swept::OrderedDict, fixed::OrderedDict
)::JointSlabSLP
    sys = prob.system
    x_vars = collect(HC.variables(sys))
    all_pars = collect(HC.parameters(sys))
    exprs = collect(HC.expressions(sys))
    n = length(x_vars)

    swept_syms = Symbol[_slp_var_symbol(k) for k in keys(swept)]
    fixed_map = Dict{Symbol,ComplexF64}()
    for (k, v) in pairs(fixed)
        fixed_map[_slp_var_symbol(k)] = ComplexF64(v)
    end
    for (k, v) in pairs(prob.fixed_parameters)
        sk = _slp_var_symbol(k)
        haskey(fixed_map, sk) || (fixed_map[sk] = ComplexF64(v))
    end

    par_by_sym = Dict{Symbol,SLP.Expression}(Symbol(p) => p for p in all_pars)
    p_swept = SLP.Expression[]
    swept_set = Set{Symbol}()
    for s in swept_syms
        push!(swept_set, s)
        push!(p_swept, get(par_by_sym, s, SLP.variable(s)))
    end
    p_fixed = SLP.Expression[]
    fixed_c64 = ComplexF64[]
    for p in all_pars
        sp = Symbol(p)
        sp in swept_set && continue
        push!(p_fixed, p)
        push!(fixed_c64, get(fixed_map, sp, 0.0 + 0.0im))
    end

    spec = SLP.SystemSpec(exprs, vcat(x_vars, p_swept), p_fixed)
    is_real_sys =
        SLP.has_real_coefficients(exprs) &&
        all(v -> iszero(imag(v)) && isfinite(real(v)), fixed_c64) &&
        all(vs -> all(v -> isreal(v) && isfinite(real(v)), vs), values(swept))
    return JointSlabSLP(
        spec,
        n,
        length(p_swept),
        length(p_fixed),
        Float64[real(v) for v in fixed_c64],
        fixed_c64,
        is_real_sys,
    )
end

struct SlabWorkspace{F<:PointFloat,IV<:IntervalScalar,RW<:RumpWorkspaceUnion}
    eval_interp::SLP.Interpreter{Vector{IV}}
    jac_interp::SLP.Interpreter{Vector{IV}}
    jac_pt_interp::SLP.Interpreter{Vector{F}}
    xp_pt::Vector{F}
    r_pt::Vector{F}
    J_all_pt::Matrix{F}
    Jx_pt::Matrix{F}
    Jp_pt::Matrix{F}
    Y::Matrix{F}
    V::Matrix{F}
    x_step::Vector{F}
    ipiv::Vector{BlasInt}
    p_fix_pt::Vector{F}
    p_fix_iv::Vector{IV}
    xp_mid_iv::Vector{IV}
    xp_box_iv::Vector{IV}
    r0::Vector{IV}
    dx0::Vector{IV}
    u_scratch::Vector{IV}
    J_all_iv::Matrix{IV}
    YJ_all::Matrix{IV}
    M::Matrix{IV}
    MV::Matrix{IV}
    Tp::Matrix{IV}
    Z_box::Vector{IV}
    K_z::Vector{IV}
    tmp_z::Vector{IV}
    tmp_p::Vector{IV}
    dP::Vector{IV}
    rump_ws::RW
end

const SlabRealWorkspace = SlabWorkspace{Float64,IntervalF64,RumpRealWorkspace}
const SlabComplexWorkspace = SlabWorkspace{ComplexF64,IComplexF64,RumpComplexWorkspace}

function build_slab_workspace(
    p_fix::Vector{F}, p_fix_iv::Vector{IV}, rw::RW, slab_slp::JointSlabSLP
) where {F<:PointFloat,IV<:IntervalScalar,RW<:RumpWorkspaceUnion}
    n, d = slab_slp.n, slab_slp.d
    return SlabWorkspace{F,IV,RW}(
        SLP.Interpreter(Vector{IV}, slab_slp.spec.eval_sequence),
        SLP.Interpreter(Vector{IV}, slab_slp.spec.jacobian_sequence),
        SLP.Interpreter(Vector{F}, slab_slp.spec.jacobian_sequence),
        Vector{F}(undef, n + d),
        Vector{F}(undef, n),
        Matrix{F}(undef, n, n + d),
        Matrix{F}(undef, n, n),
        Matrix{F}(undef, n, d),
        Matrix{F}(undef, n, n),
        Matrix{F}(undef, n, d),
        Vector{F}(undef, n),
        Vector{BlasInt}(undef, n),
        p_fix,
        p_fix_iv,
        Vector{IV}(undef, n + d),
        Vector{IV}(undef, n + d),
        Vector{IV}(undef, n),
        Vector{IV}(undef, n),
        Vector{IV}(undef, n),
        Matrix{IV}(undef, n, n + d),
        Matrix{IV}(undef, n, n + d),
        Matrix{IV}(undef, n, n),
        Matrix{IV}(undef, n, d),
        Matrix{IV}(undef, n, d),
        Vector{IV}(undef, n),
        Vector{IV}(undef, n),
        Vector{IV}(undef, n),
        Vector{IV}(undef, n),
        Vector{IV}(undef, d),
        rw,
    )
end

function SlabWorkspace(::Type{Float64}, slab_slp::JointSlabSLP)
    p_fix = copy(slab_slp.fixed_vals_f64)
    p_fix_iv = IntervalF64[IntervalF64(v) for v in p_fix]
    return build_slab_workspace(
        p_fix, p_fix_iv, RumpRealWorkspace(slab_slp.n, slab_slp.n + slab_slp.d), slab_slp
    )
end
function SlabWorkspace(::Type{ComplexF64}, slab_slp::JointSlabSLP)
    p_fix = copy(slab_slp.fixed_vals_c64)
    p_fix_iv = IComplexF64[IComplexF64(v) for v in p_fix]
    return build_slab_workspace(
        p_fix, p_fix_iv, RumpComplexWorkspace(slab_slp.n, slab_slp.n + slab_slp.d), slab_slp
    )
end

# Shared joint-SLP Newton polish on preloaded `ws.xp_pt` (used by `sweep_cert` & `adaptive_sweep`).
function slab_newton_refine!(
    ws::SlabWorkspace{F,IV,RW},
    n::Int;
    max_iter::Int=5,
    tol::Float64=1e-13,
    require_conv::Bool=false,
)::Bool where {F,IV,RW}
    converged = false
    for _ in 1:max_iter
        eval_slp_jacobian!(ws.r_pt, ws.J_all_pt, ws.jac_pt_interp, ws.xp_pt, ws.p_fix_pt)
        all(isfinite, ws.r_pt) && all(isfinite, ws.J_all_pt) || return false
        if maximum(abs, ws.r_pt; init=0.0) <= tol
            converged = true
            break
        end
        @inbounds for j in 1:n, i in 1:n
            ws.Jx_pt[i, j] = ws.J_all_pt[i, j]
        end
        _, _, info = LAPACK.getrf!(ws.Jx_pt, ws.ipiv; check=false)
        info == 0 || return false
        copyto!(ws.x_step, ws.r_pt)
        LAPACK.getrs!('N', ws.Jx_pt, ws.ipiv, ws.x_step)
        step_norm = maximum(abs, ws.x_step; init=0.0)
        isfinite(step_norm) || return false
        @inbounds for i in 1:n
            ws.xp_pt[i] -= ws.x_step[i]
        end
        if step_norm <= 1e-14 * max(1.0, maximum(abs, @view(ws.xp_pt[1:n]); init=0.0))
            converged = true
            break
        end
    end
    if require_conv && !converged
        eval_slp_jacobian!(ws.r_pt, ws.J_all_pt, ws.jac_pt_interp, ws.xp_pt, ws.p_fix_pt)
        return all(isfinite, ws.r_pt) && maximum(abs, ws.r_pt; init=0.0) <= 10.0 * tol
    end
    return true
end

function init_tube_box!(
    Z_box::Vector{IntervalF64}, dx0::Vector{IntervalF64}, base_z::Float64
)
    @inbounds for i in eachindex(Z_box)
        r_i = max(base_z, 32.0 * mag(dx0[i]))
        Z_box[i] = IntervalF64(-r_i, r_i)
    end
    return nothing
end
function init_tube_box!(
    Z_box::Vector{IComplexF64}, dx0::Vector{IComplexF64}, base_z::Float64
)
    @inbounds for i in eachindex(Z_box)
        r_re = max(base_z, 32.0 * mag(real(dx0[i])))
        r_im = max(1e-10, 32.0 * mag(imag(dx0[i])), 0.1 * base_z)
        Z_box[i] = IComplexF64(IntervalF64(-r_re, r_re), IntervalF64(-r_im, r_im))
    end
    return nothing
end

function resize_tube_box!(
    Z_box::Vector{IntervalF64},
    dx0::Vector{IntervalF64},
    tmp_p::Vector{IntervalF64},
    inv_1mq::Float64,
)::Bool
    @inbounds for i in eachindex(Z_box)
        est = inv_1mq * (mag(dx0[i]) + mag(tmp_p[i])) + 1e-12
        isfinite(est) || return false
        Z_box[i] = IntervalF64(-est, est)
    end
    return true
end
function resize_tube_box!(
    Z_box::Vector{IComplexF64},
    dx0::Vector{IComplexF64},
    tmp_p::Vector{IComplexF64},
    inv_1mq::Float64,
)::Bool
    @inbounds for i in eachindex(Z_box)
        est_re = inv_1mq * (mag(real(dx0[i])) + mag(real(tmp_p[i]))) + 1e-12
        est_im = inv_1mq * (mag(imag(dx0[i])) + mag(imag(tmp_p[i]))) + 1e-12
        (isfinite(est_re) && isfinite(est_im)) || return false
        Z_box[i] = IComplexF64(IntervalF64(-est_re, est_re), IntervalF64(-est_im, est_im))
    end
    return true
end

# Certify one linear-tube branch on continuous parameter slab `P` from preloaded `ws.xp_pt[1:n]`.
# On success: `ws.xp_pt[1:n]` = x_m, `ws.V` = slope, `ws.K_z` = certified residual box,
# `ws.xp_box_iv[1:n]` = enclosing tube `X_box`.
function certify_branch_slab!(
    ws::SlabWorkspace{F,IV,RW}, P::Vector{IntervalF64}, n::Int, d::Int
)::Tuple{Bool,Float64} where {F,IV,RW}
    @inbounds for k in 1:d
        pm = mid(P[k])
        ws.xp_pt[n + k] = F(pm)
        ws.dP[k] = IV(P[k] - pm)
    end
    slab_newton_refine!(ws, n; max_iter=5, tol=1e-13) || return (false, Inf)

    eval_slp_jacobian!(ws.r_pt, ws.J_all_pt, ws.jac_pt_interp, ws.xp_pt, ws.p_fix_pt)
    all(isfinite, ws.J_all_pt) || return (false, Inf)
    @inbounds for j in 1:n, i in 1:n
        ws.Jx_pt[i, j] = ws.J_all_pt[i, j]
    end
    @inbounds for k in 1:d, i in 1:n
        ws.Jp_pt[i, k] = ws.J_all_pt[i, n + k]
    end
    invert_lu!(ws.Y, ws.Jx_pt, ws.ipiv) || return (false, Inf)
    mul!(ws.V, ws.Y, ws.Jp_pt)
    @inbounds for idx in eachindex(ws.V)
        ws.V[idx] = -ws.V[idx]
    end
    all(isfinite, ws.V) || return (false, Inf)

    @inbounds for i in 1:(n + d)
        ws.xp_mid_iv[i] = IV(ws.xp_pt[i])
    end
    eval_slp!(ws.r0, ws.eval_interp, ws.xp_mid_iv, ws.p_fix_iv)
    all(isbounded, ws.r0) || return (false, Inf)
    sqr_mul!(ws.dx0, ws.Y, ws.r0)
    all(isbounded, ws.dx0) || return (false, Inf)

    dp_max = maximum(mag, ws.dP; init=0.0)
    v_norm = maximum(abs, ws.V; init=0.0)
    base_z = max(1e-9, 0.5 * dp_max * dp_max * max(1.0, v_norm))
    init_tube_box!(ws.Z_box, ws.dx0, base_z)

    for attempt in 1:3
        @inbounds for i in 1:n
            lin_term = IV(ws.xp_pt[i])
            for k in 1:d
                lin_term = muladd(ws.V[i, k], ws.dP[k], lin_term)
            end
            ws.xp_box_iv[i] = lin_term + ws.Z_box[i]
        end
        @inbounds for k in 1:d
            ws.xp_box_iv[n + k] = IV(P[k])
        end
        all(isbounded, ws.xp_box_iv) || return (false, Inf)

        eval_slp_jacobian!(
            ws.u_scratch, ws.J_all_iv, ws.jac_interp, ws.xp_box_iv, ws.p_fix_iv
        )
        all(isbounded, ws.J_all_iv) || return (false, Inf)
        sqr_mul_rump!(ws.YJ_all, ws.Y, ws.J_all_iv, ws.rump_ws)

        @inbounds for j in 1:n, i in 1:n
            ws.M[i, j] = i == j ? (one(IV) - ws.YJ_all[i, i]) : -ws.YJ_all[i, j]
        end
        # `inf_norm_bound` on `IComplexF64` already applies the `sqrt(2)` factor.
        q = inf_norm_bound(ws.M)
        (isfinite(q) && q < 0.99) || return (false, Inf)

        sqr_mul!(ws.MV, ws.M, ws.V)
        @inbounds for k in 1:d, i in 1:n
            ws.Tp[i, k] = (ws.V[i, k] + ws.YJ_all[i, n + k]) - ws.MV[i, k]
        end
        sqr_mul!(ws.tmp_z, ws.M, ws.Z_box)
        sqr_mul!(ws.tmp_p, ws.Tp, ws.dP)

        ok = true
        max_r = 0.0
        @inbounds for i in 1:n
            ki = (ws.tmp_z[i] - ws.dx0[i]) - ws.tmp_p[i]
            ws.K_z[i] = ki
            ok &= isbounded(ki) && isinterior(ki, ws.Z_box[i])
            max_r = max(max_r, mag(ki))
        end
        ok && return (true, max_r)
        attempt == 3 && return (false, Inf)
        inv_1mq = 1.25 / max(0.01, 1.0 - q)
        resize_tube_box!(ws.Z_box, ws.dx0, ws.tmp_p, inv_1mq) || return (false, Inf)
    end
    return (false, Inf)
end

abstract type AbstractStabilityWorkspace end

struct NoStabilityCheck <: AbstractStabilityWorkspace end

# Preallocated per-worker workspace for `certify_slab_lyapunov!`.
struct LyapunovStabilityWorkspace <: AbstractStabilityWorkspace
    interp::SLP.Interpreter{Vector{IntervalF64}}
    x_buf::Vector{IntervalF64}
    p_buf::Vector{IntervalF64}
    r_buf::Vector{IntervalF64}
    J_all::Matrix{IntervalF64}
    J0_iv::Matrix{IntervalF64}
    J1_iv::Matrix{IntervalF64}
    J0_m::Matrix{Float64}
    J1_m::Matrix{Float64}
    R::Matrix{Float64}
    J_m::Matrix{Float64}
    V::Matrix{Float64}
    W::Matrix{Float64}
    tmp_f64::Matrix{Float64}
    d_s::Vector{Float64}
    M_mid::Matrix{Float64}
    ipiv::Vector{BlasInt}
    E_iv::Matrix{IntervalF64}
    J1_inv_iv::Matrix{IntervalF64}
    T1_iv::Matrix{IntervalF64}
    T2_iv::Matrix{IntervalF64}
    T3_iv::Matrix{IntervalF64}
    J_tilde_iv::Matrix{IntervalF64}
    WV_iv::Matrix{IntervalF64}
    L_iv::Matrix{IntervalF64}
    xr_buf::Vector{IntervalF64}
    rump_ws::RumpRealWorkspace
end

function LyapunovStabilityWorkspace(jac::CompiledImplicitJacobian)
    n = jac.n
    return LyapunovStabilityWorkspace(
        SLP.Interpreter(Vector{IntervalF64}, jac.seq),
        Vector{IntervalF64}(undef, 2n),
        Vector{IntervalF64}(undef, length(jac.param_idx)),
        Vector{IntervalF64}(undef, n),
        Matrix{IntervalF64}(undef, n, 2n),
        Matrix{IntervalF64}(undef, n, n),
        Matrix{IntervalF64}(undef, n, n),
        Matrix{Float64}(undef, n, n),
        Matrix{Float64}(undef, n, n),
        Matrix{Float64}(undef, n, n),
        Matrix{Float64}(undef, n, n),
        Matrix{Float64}(undef, n, n),
        Matrix{Float64}(undef, n, n),
        Matrix{Float64}(undef, n, n),
        Vector{Float64}(undef, n),
        Matrix{Float64}(undef, n, n),
        Vector{BlasInt}(undef, n),
        Matrix{IntervalF64}(undef, n, n),
        Matrix{IntervalF64}(undef, n, n),
        Matrix{IntervalF64}(undef, n, n),
        Matrix{IntervalF64}(undef, n, n),
        Matrix{IntervalF64}(undef, n, n),
        Matrix{IntervalF64}(undef, n, n),
        Matrix{IntervalF64}(undef, n, n),
        Matrix{IntervalF64}(undef, n, n),
        Vector{IntervalF64}(undef, n),
        RumpRealWorkspace(n),
    )
end

@inline stability_enabled(::NoStabilityCheck)::Bool = false
@inline stability_enabled(::LyapunovStabilityWorkspace)::Bool = true

# Outward-rounded modal-congruence Ostrowski-Schneider / Lyapunov stability invariance:
# proves `V' * (-(J(X, P)' Q + Q J(X, P))) * V > 0` for fixed real symmetric
# `Q = W' diag(d_s) W` via Rump Cholesky => zero imaginary-axis eigenvalues on `X_box x P`.
function certify_slab_lyapunov!(
    lyap_ws::LyapunovStabilityWorkspace,
    jac::CompiledImplicitJacobian,
    X_box::AbstractVector{IntervalF64},
    P::Vector{IntervalF64},
    swept_offset::Int,
)::Bool
    jac.is_complex && return false
    n = jac.n
    @inbounds for i in 1:n
        idx = jac.var_idx[i]
        lyap_ws.x_buf[i] = idx > 0 ? X_box[idx] : IntervalF64(jac.var_const_real[i])
        lyap_ws.x_buf[n + i] = IntervalF64(0.0)
    end
    @inbounds for i in eachindex(jac.param_idx)
        pidx = jac.param_idx[i]
        lyap_ws.p_buf[i] = pidx > swept_offset ? P[pidx - swept_offset] : X_box[pidx]
    end
    eval_slp_jacobian!(
        lyap_ws.r_buf, lyap_ws.J_all, lyap_ws.interp, lyap_ws.x_buf, lyap_ws.p_buf
    )
    all(isbounded, lyap_ws.J_all) || return false

    @inbounds for j in 1:n, i in 1:n
        lyap_ws.J0_iv[i, j] = lyap_ws.J_all[i, j]
        lyap_ws.J1_iv[i, j] = lyap_ws.J_all[i, n + j]
        lyap_ws.J0_m[i, j] = mid(lyap_ws.J_all[i, j])
        lyap_ws.J1_m[i, j] = mid(lyap_ws.J_all[i, n + j])
    end

    copyto!(lyap_ws.tmp_f64, lyap_ws.J1_m)
    invert_lu!(lyap_ws.R, lyap_ws.tmp_f64, lyap_ws.ipiv) || return false
    enclose_inverse!(
        lyap_ws.J1_inv_iv, lyap_ws.R, lyap_ws.J1_iv, lyap_ws.E_iv, lyap_ws.rump_ws
    ) || return false

    mul!(lyap_ws.J_m, lyap_ws.R, lyap_ws.J0_m)
    @inbounds for idx in eachindex(lyap_ws.J_m)
        lyap_ws.J_m[idx] = -lyap_ws.J_m[idx]
    end
    all(isfinite, lyap_ws.J_m) || return false
    F_eig = try
        eigen(lyap_ws.J_m)
    catch
        return false
    end
    vals, vecs = F_eig.values, F_eig.vectors
    all(e -> isfinite(real(e)) && isfinite(imag(e)) && abs(real(e)) > 1e-8, vals) ||
        return false

    k = 1
    while k <= n
        λ = vals[k]
        re_λ = real(λ)
        ds_k = -copysign(1.0 / (2.0 * abs(re_λ)), re_λ)
        if imag(λ) == 0.0 || k == n
            nrm = 0.0
            @inbounds for i in 1:n
                v_i = real(vecs[i, k])
                nrm += v_i * v_i
            end
            nrm = sqrt(nrm)
            nrm > 0.0 || return false
            inv_nrm = 1.0 / nrm
            @inbounds for i in 1:n
                lyap_ws.V[i, k] = real(vecs[i, k]) * inv_nrm
            end
            lyap_ws.d_s[k] = ds_k
            k += 1
        else
            nrm_r = 0.0
            nrm_i = 0.0
            @inbounds for i in 1:n
                vr = real(vecs[i, k])
                vi = imag(vecs[i, k])
                nrm_r += vr * vr
                nrm_i += vi * vi
            end
            s = max(sqrt(nrm_r), sqrt(nrm_i))
            s > 0.0 || return false
            inv_s = 1.0 / s
            @inbounds for i in 1:n
                lyap_ws.V[i, k] = real(vecs[i, k]) * inv_s
                lyap_ws.V[i, k + 1] = imag(vecs[i, k]) * inv_s
            end
            lyap_ws.d_s[k] = ds_k
            lyap_ws.d_s[k + 1] = ds_k
            k += 2
        end
    end

    copyto!(lyap_ws.tmp_f64, lyap_ws.V)
    invert_lu!(lyap_ws.W, lyap_ws.tmp_f64, lyap_ws.ipiv) || return false

    # Centered modal enclosure: J_tilde = W * J_m * V - (W * J1_inv) * ((J0 + J1 * J_m) * V)
    sqr_mul!(lyap_ws.T1_iv, lyap_ws.J1_iv, lyap_ws.J_m)
    @inbounds for idx in eachindex(lyap_ws.T1_iv)
        lyap_ws.T1_iv[idx] = lyap_ws.J0_iv[idx] + lyap_ws.T1_iv[idx]
    end
    sqr_mul!(lyap_ws.T2_iv, lyap_ws.T1_iv, lyap_ws.V)
    sqr_mul!(lyap_ws.T1_iv, lyap_ws.W, lyap_ws.J1_inv_iv)
    sqr_mul!(lyap_ws.T3_iv, lyap_ws.T1_iv, lyap_ws.T2_iv)

    @inbounds for idx in eachindex(lyap_ws.T1_iv)
        lyap_ws.T1_iv[idx] = IntervalF64(lyap_ws.J_m[idx])
    end
    sqr_mul!(lyap_ws.T2_iv, lyap_ws.W, lyap_ws.T1_iv)
    sqr_mul!(lyap_ws.J_tilde_iv, lyap_ws.T2_iv, lyap_ws.V)
    @inbounds for idx in eachindex(lyap_ws.J_tilde_iv)
        lyap_ws.J_tilde_iv[idx] = lyap_ws.J_tilde_iv[idx] - lyap_ws.T3_iv[idx]
    end

    @inbounds for idx in eachindex(lyap_ws.T1_iv)
        lyap_ws.T1_iv[idx] = IntervalF64(lyap_ws.V[idx])
    end
    sqr_mul!(lyap_ws.WV_iv, lyap_ws.W, lyap_ws.T1_iv)

    @inbounds for j in 1:n, i in 1:n
        acc = IntervalF64(0.0)
        for m in 1:n
            acc = muladd(
                lyap_ws.WV_iv[m, i] * lyap_ws.d_s[m], lyap_ws.J_tilde_iv[m, j], acc
            )
        end
        lyap_ws.T1_iv[i, j] = acc
    end

    rad1_hi = 0.0
    tr_pos = 0.0
    @inbounds for j in 1:n
        col_sum = 0.0
        for i in 1:n
            v = -(lyap_ws.T1_iv[i, j] + lyap_ws.T1_iv[j, i])
            isbounded(v) || return false
            m = mid(v)
            r = rad(v)
            lyap_ws.M_mid[i, j] = m
            col_sum = nextfloat(col_sum + r)
            i == j && (tr_pos = nextfloat(tr_pos + max(0.0, m)))
        end
        col_sum > rad1_hi && (rad1_hi = col_sum)
    end
    return verify_rump_cholesky_spd!(lyap_ws.M_mid, rad1_hi, tr_pos)
end

@inline function check_branch_stability!(
    ::NoStabilityCheck, jac, x_box, P::Vector{IntervalF64}, n::Int, is_real_sys::Bool
)::Bool
    return true
end
@inline function check_branch_stability!(
    lyap_ws::LyapunovStabilityWorkspace,
    jac::CompiledImplicitJacobian,
    x_box::AbstractVector{IntervalF64},
    P::Vector{IntervalF64},
    n::Int,
    is_real_sys::Bool,
)::Bool
    return is_real_sys && certify_slab_lyapunov!(lyap_ws, jac, x_box, P, n)
end
@inline function check_branch_stability!(
    lyap_ws::LyapunovStabilityWorkspace,
    jac::CompiledImplicitJacobian,
    x_box::AbstractVector{IComplexF64},
    P::Vector{IntervalF64},
    n::Int,
    is_real_sys::Bool,
)::Bool
    is_real_sys || return false
    # Sound real-branch test on disjoint conjugate tubes: real iff tube straddles Im = 0.
    all(i -> 0.0 in imag(x_box[i]), 1:n) || return true
    @inbounds for i in 1:n
        lyap_ws.xr_buf[i] = real(x_box[i])
    end
    return certify_slab_lyapunov!(lyap_ws, jac, lyap_ws.xr_buf, P, n)
end

function tubes_are_disjoint(boxes::Vector{Vector{IV}})::Bool where {IV<:IntervalScalar}
    m = length(boxes)
    for i in 1:m, j in (i + 1):m
        box_overlaps(boxes[i], boxes[j]) && return false
    end
    return true
end

function evaluate_endpoint_box(
    x_m::AbstractVector{F},
    V::Matrix{F},
    K_z::Vector{IV},
    p_end::Vector{Float64},
    p_m::Vector{Float64},
)::Vector{IV} where {F<:PointFloat,IV<:IntervalScalar}
    n, d = length(K_z), length(p_m)
    out = Vector{IV}(undef, n)
    @inbounds for i in 1:n
        acc = IV(x_m[i])
        for k in 1:d
            dp = IV(IntervalF64(p_end[k]) - IntervalF64(p_m[k]))
            acc = muladd(V[i, k], dp, acc)
        end
        out[i] = acc + K_z[i]
    end
    return out
end

abstract type AbstractSwapAnchor end

struct NoSwapAnchor <: AbstractSwapAnchor end

struct SwapAnchor <: AbstractSwapAnchor
    p_left::Vector{Float64}
    p_right::Vector{Float64}
    p_mid::Vector{Float64}
end

@inline verify_left_anchor(::NoSwapAnchor, ws, sol, n::Int)::Bool = true
@inline function verify_left_anchor(
    anchor::SwapAnchor, ws::SlabWorkspace{F,IV,RW}, sol, n::Int
)::Bool where {F,IV,RW}
    left_box = evaluate_endpoint_box(
        @view(ws.xp_pt[1:n]), ws.V, ws.K_z, anchor.p_left, anchor.p_mid
    )
    return interval_box_contains_point(left_box, sol)
end

@inline record_right_endpoint!(::NoSwapAnchor, endpoint_boxes, branch::Int, ws, n::Int) =
    nothing
@inline function record_right_endpoint!(
    anchor::SwapAnchor,
    endpoint_boxes::Vector{Tuple{Int,Vector{IV}}},
    branch::Int,
    ws::SlabWorkspace{F,IV,RW},
    n::Int,
) where {F,IV,RW}
    push!(
        endpoint_boxes,
        (
            branch,
            evaluate_endpoint_box(
                @view(ws.xp_pt[1:n]), ws.V, ws.K_z, anchor.p_right, anchor.p_mid
            ),
        ),
    )
    return nothing
end

# Repair 1D branch swaps at index `idx_next` and keep `res.classes` in sync.
function repair_1d_swap!(
    sols_next::Vector{Vector{T}},
    endpoint_boxes::Vector{Tuple{Int,Vector{IV}}},
    classes::Dict{String,Array{BitVector,1}},
    idx_next::Int,
)::Int where {T<:Number,IV<:IntervalScalar}
    isempty(endpoint_boxes) && return 0
    m = length(sols_next)
    perm = zeros(Int, m)
    used = falses(m)
    matched_src = falses(m)
    swaps = 0
    for (b_src, ebox) in endpoint_boxes
        b_src <= m || continue
        for b_dst in 1:m
            used[b_dst] && continue
            s = sols_next[b_dst]
            if all(isfinite, s) && interval_box_contains_point(ebox, s)
                perm[b_src] = b_dst
                used[b_dst] = true
                matched_src[b_src] = true
                b_dst != b_src && (swaps += 1)
                break
            end
        end
    end
    swaps == 0 && return 0
    # Complete partial bijection cleanly for any unmatched slots
    rpos = 1
    for b in 1:m
        matched_src[b] && continue
        while rpos <= m && used[rpos]
            rpos += 1
        end
        rpos <= m || return 0
        perm[b] = rpos
        used[rpos] = true
    end
    sols_next .= sols_next[perm]
    for arr in values(classes)
        if idx_next <= length(arr) && length(arr[idx_next]) == m
            arr[idx_next] .= arr[idx_next][perm]
        end
    end
    return 1
end

# Single per-slab certification kernel shared by 1D sequential repair and parallel chunk workers.
function certify_one_slab!(
    ws::SlabWorkspace{F,IV,RW},
    stability_ws::AbstractStabilityWorkspace,
    jac,
    pt,
    P::Vector{IntervalF64},
    n::Int,
    d::Int,
    is_real_sys::Bool,
    anchor::AbstractSwapAnchor,
    endpoint_boxes::Vector{Tuple{Int,Vector{IV}}},
)::Tuple{Bool,Bool,Bool,Float64} where {F,IV,RW}
    empty!(endpoint_boxes)
    tubes = Vector{IV}[]
    all_slots_finite = !isempty(pt)
    any_fin = false
    max_r = 0.0
    stab_ok = stability_enabled(stability_ws)
    for b in eachindex(pt)
        sl = pt[b]
        if !all(isfinite, sl)
            all_slots_finite = false
            continue
        end
        any_fin = true
        load_vector!(ws.xp_pt, sl, n) || return (false, false, false, 0.0)
        ok, r = certify_branch_slab!(ws, P, n, d)
        ok && verify_left_anchor(anchor, ws, sl, n) || return (false, false, false, 0.0)
        max_r = max(max_r, r)
        push!(tubes, copy(@view ws.xp_box_iv[1:n]))
        record_right_endpoint!(anchor, endpoint_boxes, b, ws, n)
        if stab_ok
            stab_ok &= check_branch_stability!(
                stability_ws, jac, @view(ws.xp_box_iv[1:n]), P, n, is_real_sys
            )
        end
    end
    cert_ok = any_fin && tubes_are_disjoint(tubes)
    return (cert_ok, all_slots_finite, stab_ok, max_r)
end

function certify_sweep_chunk!(
    ws::SlabWorkspace{F,IV,RW},
    status::Array{SlabStatus.T,D},
    stab_cert::Array{Bool,D},
    max_r_arr::Array{Float64,D},
    sols,
    pars::Vector{Vector{Float64}},
    slab_slp::JointSlabSLP,
    jac,
    can_prove_complete::Bool,
    stability_ws::AbstractStabilityWorkspace,
    cart::CartesianIndices{D},
    lo::Int,
    hi::Int,
) where {F<:PointFloat,IV<:IntervalScalar,RW<:RumpWorkspaceUnion,D}
    n, d = slab_slp.n, slab_slp.d
    endpoint_boxes = Tuple{Int,Vector{IV}}[]
    anchor = NoSwapAnchor()
    P = Vector{IntervalF64}(undef, d)
    for lin in lo:hi
        ci = cart[lin]
        for dim in 1:d
            pa, pb = pars[dim][ci[dim]], pars[dim][ci[dim] + 1]
            P[dim] = IntervalF64(min(pa, pb), max(pa, pb))
        end
        ok, all_fin, stab_ok, max_r = certify_one_slab!(
            ws,
            stability_ws,
            jac,
            sols[ci],
            P,
            n,
            d,
            slab_slp.is_real,
            anchor,
            endpoint_boxes,
        )
        if ok
            status[ci] = if (can_prove_complete && all_fin)
                SlabStatus.CERTIFIED_COMPLETE
            else
                SlabStatus.CERTIFIED_BRANCHES
            end
            max_r_arr[ci] = max_r
            stab_cert[ci] = stab_ok
        end
    end
    return nothing
end

function certify_sweep_1d_with_repair!(
    ws::SlabWorkspace{F,IV,RW},
    res::Result{1},
    status::Vector{SlabStatus.T},
    stab_cert::Vector{Bool},
    max_r_arr::Vector{Float64},
    pars::Vector{Vector{Float64}},
    slab_slp::JointSlabSLP,
    jac,
    can_prove_complete::Bool,
    stability_ws::AbstractStabilityWorkspace,
)::Int where {F<:PointFloat,IV<:IntervalScalar,RW<:RumpWorkspaceUnion}
    n, d = slab_slp.n, slab_slp.d
    endpoint_boxes = Tuple{Int,Vector{IV}}[]
    sols = res.solutions
    swaps_repaired = 0
    for k in eachindex(status)
        p1, p2 = pars[1][k], pars[1][k + 1]
        P = IntervalF64[IntervalF64(min(p1, p2), max(p1, p2))]
        anchor = SwapAnchor(Float64[p1], Float64[p2], Float64[mid(P[1])])
        ok, all_fin, stab_ok, max_r = certify_one_slab!(
            ws,
            stability_ws,
            jac,
            sols[k],
            P,
            n,
            d,
            slab_slp.is_real,
            anchor,
            endpoint_boxes,
        )
        if ok
            status[k] = if (can_prove_complete && all_fin)
                SlabStatus.CERTIFIED_COMPLETE
            else
                SlabStatus.CERTIFIED_BRANCHES
            end
            max_r_arr[k] = max_r
            stab_cert[k] = stab_ok
            swaps_repaired += repair_1d_swap!(
                sols[k + 1], endpoint_boxes, res.classes, k + 1
            )
        end
    end
    if swaps_repaired > 0 &&
        haskey(res.classes, "stable") &&
        haskey(res.classes, "physical")
        classify_binaries!(res)
    end
    return swaps_repaired
end

"""
    certify_sweep!(res::Result{D}; check_stability=false, repair_sorting=true,
                   executor=HomotopyContinuation.ThreadedExecutor()) -> SweepCertificate{D}

Certify smooth, fold-free continuation of steady-state branches in `res` across continuous
parameter slabs (1D intervals `[p_k, p_{k+1}]` or 2D grid cells) using 1st-order Mean-Value
Parametric Krawczyk in outward-rounded Float64 interval arithmetic.

- Returns `SlabStatus.CERTIFIED_COMPLETE` on real-coefficient sweeps where all generic real
  and complex-conjugate branches certify disjointly with zero padded gaps (proving constant
  real count and zero hidden isolas).
- Returns `SlabStatus.CERTIFIED_BRANCHES` on `PhysicalOnly` results or partial real subsets
  where tracked real branches certify smooth, fold-free, and pairwise disjoint.
- When `repair_sorting=true` (1D dense sweeps), detects and repairs `NearestSorting` branch
  swaps using left-endpoint-anchored tube containment, updating `res.classes` in lockstep.
- When `check_stability=true`, proves Hopf-free stability invariance via outward-rounded
  modal-congruence Ostrowski-Schneider interval Lyapunov bounds over `CompiledImplicitJacobian`.
"""
function certify_sweep!(
    res::Result{D};
    check_stability::Bool=false,
    repair_sorting::Bool=true,
    executor::HC.AbstractExecutor=HC.ThreadedExecutor(),
)::SweepCertificate{D} where {D}
    D in (1, 2) ||
        throw(ArgumentError("`certify_sweep!` supports 1D and 2D sweeps, got D=$D."))
    sz = size(res.solutions)
    slab_sz = ntuple(k -> max(0, sz[k] - 1), D)
    status = fill(SlabStatus.BIFURCATION_OR_UNCERTIFIED, slab_sz)
    stab_cert = fill(false, slab_sz)
    any(==(0), slab_sz) && return SweepCertificate{D}(status, stab_cert, 0, 0.0)

    all(vs -> all(v -> isreal(v) && isfinite(real(v)), vs), values(res.swept_parameters)) ||
        throw(
            ArgumentError("`certify_sweep!` requires real finite swept parameter values.")
        )

    slab_slp = build_joint_slab_slp(res.problem, res.swept_parameters, res.fixed_parameters)
    pars = [Float64.(real.(v)) for v in values(res.swept_parameters)]
    sols = res.solutions
    is_phys_store = sols isa Array{PhysicalPointSolutions}
    use_real =
        slab_slp.is_real && (is_phys_store || sols isa Array{Vector{Vector{Float64}}})
    can_prove_complete =
        !use_real &&
        slab_slp.is_real &&
        res.certificate.at_infinity == 0 &&
        res.certificate.failed == 0 &&
        res.certificate.unresolved_collisions == 0 &&
        (
            res.certificate.level == CompletenessLevel.PROVEN_HOMOTOPY ||
            res.certificate.level == CompletenessLevel.CERTIFIED_CAP
        )

    jac = res.jacobian
    do_stab =
        check_stability &&
        slab_slp.is_real &&
        jac isa CompiledImplicitJacobian &&
        !jac.is_complex &&
        jac.n == slab_slp.n
    max_r_arr = zeros(Float64, slab_sz)

    if D == 1 && repair_sorting && !is_phys_store
        repair_stab_ws = do_stab ? LyapunovStabilityWorkspace(jac) : NoStabilityCheck()
        swaps = if use_real
            certify_sweep_1d_with_repair!(
                SlabWorkspace(Float64, slab_slp),
                res,
                status,
                stab_cert,
                max_r_arr,
                pars,
                slab_slp,
                jac,
                false,
                repair_stab_ws,
            )
        else
            certify_sweep_1d_with_repair!(
                SlabWorkspace(ComplexF64, slab_slp),
                res,
                status,
                stab_cert,
                max_r_arr,
                pars,
                slab_slp,
                jac,
                can_prove_complete,
                repair_stab_ws,
            )
        end
        return SweepCertificate{D}(status, stab_cert, swaps, maximum(max_r_arr; init=0.0))
    end

    cart = CartesianIndices(slab_sz)
    n_slabs = length(cart)
    nt = _worker_count(executor, n_slabs)
    if use_real
        _run_chunks!(n_slabs; nt, single_thread_blas=true) do lo, hi
            chunk_stab_ws = do_stab ? LyapunovStabilityWorkspace(jac) : NoStabilityCheck()
            return certify_sweep_chunk!(
                SlabWorkspace(Float64, slab_slp),
                status,
                stab_cert,
                max_r_arr,
                sols,
                pars,
                slab_slp,
                jac,
                false,
                chunk_stab_ws,
                cart,
                lo,
                hi,
            )
        end
    else
        _run_chunks!(n_slabs; nt, single_thread_blas=true) do lo, hi
            chunk_stab_ws = do_stab ? LyapunovStabilityWorkspace(jac) : NoStabilityCheck()
            return certify_sweep_chunk!(
                SlabWorkspace(ComplexF64, slab_slp),
                status,
                stab_cert,
                max_r_arr,
                sols,
                pars,
                slab_slp,
                jac,
                can_prove_complete,
                chunk_stab_ws,
                cart,
                lo,
                hi,
            )
        end
    end
    return SweepCertificate{D}(status, stab_cert, 0, maximum(max_r_arr; init=0.0))
end
