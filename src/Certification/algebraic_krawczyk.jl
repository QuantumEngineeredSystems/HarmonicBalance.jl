# Zero-Arblib outward-rounded Float64 Krawczyk a-posteriori certifier for algebraic
# steady-state solutions (`certify_solutions!(res, AlgebraicKrawczyk())`), plus shared
# SLP / interval linear-algebra primitives reused by `sweep_cert.jl`, `adaptive_sweep.jl`,
# and `contractive/`.

const PointFloat = Union{Float64,ComplexF64}
const IntervalScalar = Union{IntervalF64,IComplexF64}
const RumpWorkspaceUnion = Union{RumpRealWorkspace,RumpComplexWorkspace}

interval_type(::Type{Float64}) = IntervalF64
interval_type(::Type{ComplexF64}) = IComplexF64
rump_workspace(::Type{Float64}, n::Int, ncols::Int=n) = RumpRealWorkspace(n, ncols)
rump_workspace(::Type{ComplexF64}, n::Int, ncols::Int=n) = RumpComplexWorkspace(n, ncols)

@inline cast_scalar(::Type{Float64}, x)::Float64 = Float64(real(x))
@inline cast_scalar(::Type{ComplexF64}, x)::ComplexF64 = ComplexF64(x)
@inline to_interval(x::Float64)::IntervalF64 = IntervalF64(x)
@inline to_interval(x::ComplexF64)::IComplexF64 = IComplexF64(x)
@inline interval_isempty(x::IntervalF64)::Bool = isempty(x)
@inline interval_isempty(x::IComplexF64)::Bool = isempty(real(x)) || isempty(imag(x))

@inline function symmetric_box(center::Float64, radius::Float64)::IntervalF64
    return IntervalF64(prevfloat(center - radius), nextfloat(center + radius))
end
@inline function symmetric_box(center::ComplexF64, radius::Float64)::IComplexF64
    return IComplexF64(
        IntervalF64(prevfloat(real(center) - radius), nextfloat(real(center) + radius)),
        IntervalF64(prevfloat(imag(center) - radius), nextfloat(imag(center) + radius)),
    )
end

@inline function load_vector!(
    dst::AbstractVector{F}, src::AbstractVector, n::Int=length(dst)
)::Bool where {F<:PointFloat}
    @inbounds for i in 1:n
        v = cast_scalar(F, src[i])
        isfinite(v) || return false
        dst[i] = v
    end
    return true
end

@inline function interval_box_contains_point(
    box::AbstractVector{IntervalF64}, point::AbstractVector
)::Bool
    @inbounds for i in eachindex(box, point)
        (real(point[i]) in box[i]) || return false
    end
    return true
end
@inline function interval_box_contains_point(
    box::AbstractVector{IComplexF64}, point::AbstractVector
)::Bool
    @inbounds for i in eachindex(box, point)
        pi = point[i]
        (real(pi) in real(box[i]) && imag(pi) in imag(box[i])) || return false
    end
    return true
end

@inline function eval_slp!(out, interp, x, params)
    return if isempty(params)
        SLP.execute!(out, interp, x)
    else
        SLP.execute!(out, interp, x, params)
    end
end
@inline function eval_slp_jacobian!(out, jacobian, interp, x, params)
    return if isempty(params)
        SLP.execute!(out, jacobian, interp, x)
    else
        SLP.execute!(out, jacobian, interp, x, params)
    end
end

# Dense LAPACK LU inversion into preallocated `inv_mat` (overwrites `lu_buf`).
function invert_lu!(
    inv_mat::Matrix{T}, lu_buf::Matrix{T}, ipiv::Vector{BlasInt}
)::Bool where {T<:PointFloat}
    n = size(lu_buf, 1)
    _, _, info = LAPACK.getrf!(lu_buf, ipiv; check=false)
    info == 0 || return false
    fill!(inv_mat, zero(T))
    @inbounds for i in 1:n
        inv_mat[i, i] = one(T)
    end
    LAPACK.getrs!('N', lu_buf, ipiv, inv_mat)
    return all(isfinite, inv_mat)
end

# Outward-rounded Rump Cholesky SPD check on a symmetric float midpoint matrix `mid_mat`
# with certified 1-norm perturbation bound `rad1_hi` and positive diagonal trace `tr_pos`.
function verify_rump_cholesky_spd!(
    mid_mat::Matrix{Float64}, rad1_hi::Float64, tr_pos::Float64
)::Bool
    n = size(mid_mat, 1)
    c_n = nextfloat((2.0 * n + 2.0) * eps(Float64) / (1.0 - (2.0 * n + 2.0) * eps(Float64)))
    shift = nextfloat(nextfloat(rad1_hi + nextfloat(c_n * tr_pos)) + 1e-300)
    @inbounds for k in 1:n
        mid_mat[k, k] = prevfloat(mid_mat[k, k] - shift)
    end
    factor = LinearAlgebra.cholesky!(LinearAlgebra.Symmetric(mid_mat); check=false)
    return LinearAlgebra.issuccess(factor)
end

function finish_inverse_enclosure!(
    inv_box::Matrix{IntervalF64},
    approx_inv::Matrix{Float64},
    defect_iv::Matrix{IntervalF64},
)::Bool
    n = size(approx_inv, 1)
    @inbounds for j in 1:n, i in 1:n
        defect_iv[i, j] = i == j ? (IntervalF64(1.0) - defect_iv[i, i]) : -defect_iv[i, j]
    end
    q = inf_norm_bound(defect_iv)
    (isfinite(q) && q < 0.99) || return false
    r_norm = 0.0
    @inbounds for i in 1:n
        row_sum = 0.0
        for j in 1:n
            row_sum = nextfloat(row_sum + abs(approx_inv[i, j]))
        end
        row_sum > r_norm && (r_norm = row_sum)
    end
    err = nextfloat(nextfloat(r_norm * q) / prevfloat(1.0 - q))
    isfinite(err) || return false
    @inbounds for j in 1:n, i in 1:n
        inv_box[i, j] = IntervalF64(
            prevfloat(approx_inv[i, j] - err), nextfloat(approx_inv[i, j] + err)
        )
    end
    return true
end

# Rigorous Neumann enclosure of `J_iv^{-1}` around `approx_inv ≈ inv(mid(J_iv))`.
function enclose_inverse!(
    inv_box::Matrix{IntervalF64},
    approx_inv::Matrix{Float64},
    jac_iv::Matrix{IntervalF64},
    defect_iv::Matrix{IntervalF64},
)::Bool
    sqr_mul!(defect_iv, approx_inv, jac_iv)
    return finish_inverse_enclosure!(inv_box, approx_inv, defect_iv)
end

function enclose_inverse!(
    inv_box::Matrix{IntervalF64},
    approx_inv::Matrix{Float64},
    jac_iv::Matrix{IntervalF64},
    defect_iv::Matrix{IntervalF64},
    rump_ws::RumpRealWorkspace,
)::Bool
    sqr_mul_rump!(defect_iv, approx_inv, jac_iv, rump_ws)
    return finish_inverse_enclosure!(inv_box, approx_inv, defect_iv)
end

struct AlgebraicCertifierWorkspace{F<:PointFloat,IV<:IntervalScalar,RW<:RumpWorkspaceUnion}
    eval_interp::SLP.Interpreter{Vector{IV}}
    jac_interp::SLP.Interpreter{Vector{IV}}
    jac_pt_interp::SLP.Interpreter{Vector{F}}
    x_tilde::Vector{F}
    x_step::Vector{F}
    r_pt::Vector{F}
    J_pt::Matrix{F}
    Y::Matrix{F}
    ipiv::Vector{BlasInt}
    p_pt::Vector{F}
    ip::Vector{IV}
    ix::Vector{IV}
    r0::Vector{IV}
    dx0::Vector{IV}
    x0::Vector{IV}
    x1::Vector{IV}
    dx_box::Vector{IV}
    u_scratch::Vector{IV}
    J_box::Matrix{IV}
    M::Matrix{IV}
    rump_ws::RW
end

const AlgebraicCertifierRealWorkspace = AlgebraicCertifierWorkspace{
    Float64,IntervalF64,RumpRealWorkspace
}
const AlgebraicCertifierComplexWorkspace = AlgebraicCertifierWorkspace{
    ComplexF64,IComplexF64,RumpComplexWorkspace
}

function AlgebraicCertifierWorkspace(
    ::Type{F},
    seq_eval::SLP.InstructionSequence,
    seq_jac::SLP.InstructionSequence,
    n::Int,
    n_params::Int,
) where {F<:PointFloat}
    IV = interval_type(F)
    rw = rump_workspace(F, n)
    return AlgebraicCertifierWorkspace{F,IV,typeof(rw)}(
        SLP.Interpreter(Vector{IV}, seq_eval),
        SLP.Interpreter(Vector{IV}, seq_jac),
        SLP.Interpreter(Vector{F}, seq_jac),
        Vector{F}(undef, n),
        Vector{F}(undef, n),
        Vector{F}(undef, n),
        Matrix{F}(undef, n, n),
        Matrix{F}(undef, n, n),
        Vector{BlasInt}(undef, n),
        Vector{F}(undef, n_params),
        Vector{IV}(undef, n_params),
        Vector{IV}(undef, n),
        Vector{IV}(undef, n),
        Vector{IV}(undef, n),
        Vector{IV}(undef, n),
        Vector{IV}(undef, n),
        Vector{IV}(undef, n),
        Vector{IV}(undef, n),
        Matrix{IV}(undef, n, n),
        Matrix{IV}(undef, n, n),
        rw,
    )
end

# Refine preloaded `ws.x_tilde` by up to 4 SLP Newton steps and invert J(x_tilde) -> `ws.Y`.
function refine_and_invert!(ws::AlgebraicCertifierWorkspace{F,IV,RW})::Bool where {F,IV,RW}
    n = length(ws.x_tilde)
    for _ in 1:4
        eval_slp_jacobian!(ws.r_pt, ws.J_pt, ws.jac_pt_interp, ws.x_tilde, ws.p_pt)
        all(isfinite, ws.r_pt) && all(isfinite, ws.J_pt) || return false
        maximum(abs, ws.r_pt; init=0.0) <= 1e-14 && break
        _, _, info = LAPACK.getrf!(ws.J_pt, ws.ipiv; check=false)
        info == 0 || break
        copyto!(ws.x_step, ws.r_pt)
        LAPACK.getrs!('N', ws.J_pt, ws.ipiv, ws.x_step)
        step_norm = maximum(abs, ws.x_step; init=0.0)
        isfinite(step_norm) || break
        @inbounds for i in 1:n
            ws.x_tilde[i] -= ws.x_step[i]
        end
        step_norm <= 1e-14 * max(1.0, maximum(abs, ws.x_tilde; init=0.0)) && break
    end
    eval_slp_jacobian!(ws.r_pt, ws.J_pt, ws.jac_pt_interp, ws.x_tilde, ws.p_pt)
    all(isfinite, ws.J_pt) || return false
    return invert_lu!(ws.Y, ws.J_pt, ws.ipiv)
end

# Outward-rounded Krawczyk certification around preloaded `ws.x_tilde`.
# On success: `ws.x1` = certified enclosure `I`, `ws.x0` = proven uniqueness box `U`.
function certify_krawczyk!(
    ws::AlgebraicCertifierWorkspace{F,IV,RW}; eps_floor::Float64=0.0
)::Bool where {F,IV,RW}
    refine_and_invert!(ws) || return false
    n = length(ws.x_tilde)
    @inbounds for i in 1:n
        ws.ix[i] = IV(ws.x_tilde[i])
    end
    eval_slp!(ws.r0, ws.eval_interp, ws.ix, ws.ip)
    all(isbounded, ws.r0) || return false
    sqr_mul!(ws.dx0, ws.Y, ws.r0)
    all(isbounded, ws.dx0) || return false

    for scale in (512.0, 32.0)
        @inbounds for i in 1:n
            xm = ws.x_tilde[i]
            ε = max(scale * mag(ws.dx0[i]), 64.0 * eps(max(1.0, abs(xm))), eps_floor)
            ws.x0[i] = symmetric_box(xm, ε)
        end
        all(isbounded, ws.x0) || continue
        eval_slp_jacobian!(ws.u_scratch, ws.J_box, ws.jac_interp, ws.x0, ws.ip)
        all(isbounded, ws.J_box) || continue
        sqr_mul_rump!(ws.M, ws.Y, ws.J_box, ws.rump_ws)
        @inbounds for i in 1:n
            ws.M[i, i] = ws.M[i, i] - 1.0
        end
        # `inf_norm_bound` on `IComplexF64` already applies the `sqrt(2)` rectangular factor.
        q = inf_norm_bound(ws.M)
        (isfinite(q) && q < 1.0) || continue
        @inbounds for i in 1:n
            ws.dx_box[i] = ws.x0[i] - ws.x_tilde[i]
        end
        sqr_mul!(ws.x1, ws.M, ws.dx_box)
        ok = true
        @inbounds for i in 1:n
            xi = (ws.x_tilde[i] - ws.dx0[i]) - ws.x1[i]
            ws.x1[i] = xi
            ok &= isbounded(xi) && isinterior(xi, ws.x0[i])
        end
        ok && return true
    end
    return false
end

# Tighten an already-certified enclosure `enclosure` via 2 Krawczyk steps (atomic commit).
function tighten_enclosure!(
    ws::AlgebraicCertifierWorkspace{F,IV,RW}, enclosure::Vector{IV}
)::Bool where {F,IV,RW}
    n = length(enclosure)
    for _ in 1:2
        @inbounds for i in 1:n
            xm = mid(enclosure[i])
            ws.x_tilde[i] = xm
            ws.ix[i] = IV(xm)
        end
        eval_slp_jacobian!(ws.r_pt, ws.J_pt, ws.jac_pt_interp, ws.x_tilde, ws.p_pt)
        all(isfinite, ws.J_pt) && invert_lu!(ws.Y, ws.J_pt, ws.ipiv) || return false
        eval_slp!(ws.r0, ws.eval_interp, ws.ix, ws.ip)
        all(isbounded, ws.r0) || return false
        sqr_mul!(ws.dx0, ws.Y, ws.r0)
        all(isbounded, ws.dx0) || return false
        eval_slp_jacobian!(ws.u_scratch, ws.J_box, ws.jac_interp, enclosure, ws.ip)
        all(isbounded, ws.J_box) || return false
        sqr_mul_rump!(ws.M, ws.Y, ws.J_box, ws.rump_ws)
        @inbounds for i in 1:n
            ws.M[i, i] = ws.M[i, i] - 1.0
            ws.dx_box[i] = enclosure[i] - ws.x_tilde[i]
        end
        sqr_mul!(ws.x1, ws.M, ws.dx_box)
        @inbounds for i in 1:n
            ki = (ws.x_tilde[i] - ws.dx0[i]) - ws.x1[i]
            isbounded(ki) || return false
            ni = intersect(enclosure[i], ki)
            interval_isempty(ni) && return false
            ws.x0[i] = ni
        end
        copyto!(enclosure, ws.x0)
    end
    return true
end

# Sound `(I, U)` uniqueness-box deduplication; returns true iff `(I_new, U_new)` is a new distinct root.
function record_distinct_box!(
    records::Vector{Tuple{Vector{IV},Vector{IV}}},
    I_new::Vector{IV},
    U_new::Vector{IV},
    ws::AlgebraicCertifierWorkspace{F,IV,RW},
)::Bool where {F,IV,RW}
    for (I_old, U_old) in records
        rel = box_relation(I_new, U_new, I_old, U_old)
        if rel == SolutionRelation.SAME
            return false
        elseif rel == SolutionRelation.UNRESOLVED
            tighten_enclosure!(ws, I_new)
            tighten_enclosure!(ws, I_old)
            box_relation(I_new, U_new, I_old, U_old) == SolutionRelation.DISTINCT ||
                return false
        end
    end
    push!(records, (I_new, U_new))
    return true
end

function certify_algebraic_chunk!(
    ws::AlgebraicCertifierWorkspace{F,IV,RW},
    sols,
    input_array,
    verified,
    radii,
    im_tol::Float64,
    verify_complex::Bool,
    n::Int,
    n_params::Int,
    lo::Int,
    hi::Int,
) where {F<:PointFloat,IV<:IntervalScalar,RW<:RumpWorkspaceUnion}
    records = Tuple{Vector{IV},Vector{IV}}[]
    for idx in lo:hi
        p_vec = input_array[idx]
        @inbounds for j in 1:n_params
            pj = cast_scalar(F, p_vec[j])
            ws.p_pt[j] = pj
            ws.ip[j] = to_interval(pj)
        end
        empty!(records)
        pt_sols = sols[idx]
        ver = verified[idx]
        rad_v = radii[idx]
        for b in eachindex(pt_sols)
            s = pt_sols[b]
            if !all(isfinite, s) ||
                ((F === Float64 || !verify_complex) && !all(x -> abs(imag(x)) <= im_tol, s))
                ver[b] = false
                rad_v[b] = NaN
                continue
            end
            if load_vector!(ws.x_tilde, s, n) && certify_krawczyk!(ws)
                I_b = copy(ws.x1)
                U_b = copy(ws.x0)
                if record_distinct_box!(records, I_b, U_b, ws)
                    ver[b] = true
                    rad_v[b] = maximum(rad, I_b; init=0.0)
                else
                    ver[b] = false
                    rad_v[b] = Inf
                end
            else
                ver[b] = false
                rad_v[b] = Inf
            end
        end
    end
    return nothing
end

"""
    certify_solutions!(res::Result, method::AlgebraicKrawczyk)

Rigorously certify discovered algebraic steady states in `res` via outward-rounded Float64
Krawczyk interval arithmetic (zero Arblib dependency) and sound `(I, U)` uniqueness-box
deduplication.

Stores boolean flags in `res.classes["algebraically_verified"]` and returns an array of
`L_inf` enclosure radii (`Inf` for uncertified candidates, `NaN` for skipped/non-finite
entries). On `AllSolutions` solves with `verify_complex=true`, upgrades `res.certificate`
from `PROVEN_HOMOTOPY` to `CERTIFIED_CAP` when every finite root certifies distinct with
zero padded gaps, `at_infinity == 0`, `failed == 0`, and `unresolved_collisions == 0`.
"""
function certify_solutions!(res::Result{D}, method::AlgebraicKrawczyk) where {D}
    prob = res.problem
    sys = prob.system
    spec = SLP.SystemSpec(
        collect(HC.expressions(sys)),
        collect(HC.variables(sys)),
        collect(HC.parameters(sys)),
    )
    seq_eval, seq_jac = spec.eval_sequence, spec.jacobian_sequence
    n = HC.nvariables(sys)
    n_params = HC.nparameters(sys)
    _, input_array = _prepare_input_params(prob, res.swept_parameters, res.fixed_parameters)
    im_tol::Float64 = isnan(method.im_tol) ? res.im_tol : method.im_tol

    is_real_sys =
        SLP.has_real_coefficients(HC.expressions(sys)) &&
        all(p -> all(x -> isreal(x) && isfinite(x), p), input_array)

    sols = res.solutions
    verified = _similar_slots(BitVector, res)
    radii = [fill(NaN, length(pt)) for pt in sols]
    n_pts = length(sols)
    nt = _worker_count(method.executor, n_pts)
    use_real = !method.verify_complex && is_real_sys

    if use_real
        _run_chunks!(n_pts; nt, single_thread_blas=true) do lo, hi
            ws = AlgebraicCertifierWorkspace(Float64, seq_eval, seq_jac, n, n_params)
            return certify_algebraic_chunk!(
                ws, sols, input_array, verified, radii, im_tol, false, n, n_params, lo, hi
            )
        end
    else
        _run_chunks!(n_pts; nt, single_thread_blas=true) do lo, hi
            ws = AlgebraicCertifierWorkspace(ComplexF64, seq_eval, seq_jac, n, n_params)
            return certify_algebraic_chunk!(
                ws,
                sols,
                input_array,
                verified,
                radii,
                im_tol,
                method.verify_complex,
                n,
                n_params,
                lo,
                hi,
            )
        end
        # Upgrade AllSolutions PROVEN_HOMOTOPY -> CERTIFIED_CAP only when every generic
        # branch slot at every sweep point is finite and certifies distinct.
        c = res.certificate
        if method.verify_complex &&
            !(sols isa Array{PhysicalPointSolutions}) &&
            c.level == CompletenessLevel.PROVEN_HOMOTOPY &&
            c.at_infinity == 0 &&
            c.failed == 0 &&
            c.unresolved_collisions == 0
            all_cert = true
            for idx in eachindex(sols)
                pt = sols[idx]
                ver = verified[idx]
                isempty(pt) && (all_cert=false; break)
                for b in eachindex(pt)
                    if !(all(isfinite, pt[b]) && ver[b])
                        all_cert = false
                        break
                    end
                end
                all_cert || break
            end
            if all_cert
                res.certificate = CompletenessCertificate(;
                    level=CompletenessLevel.CERTIFIED_CAP,
                    method=c.method * "+AlgebraicKrawczyk",
                    paths_tracked=c.paths_tracked,
                    unique_finite=c.unique_finite,
                    at_infinity=c.at_infinity,
                    failed=c.failed,
                    unresolved_collisions=c.unresolved_collisions,
                    boxes_unverified=c.boxes_unverified,
                    margin=c.margin,
                )
            end
        end
    end

    res.classes["algebraically_verified"] = verified
    return radii
end
