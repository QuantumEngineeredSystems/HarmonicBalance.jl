# Per-task reusable workspace (zero interpreter / buffer reallocation across points and branches)
mutable struct CertificationWorkspace
    M_interp::SLP.Interpreter{Vector{Float64}}
    N_eval_interp::SLP.Interpreter{Vector{Float64}}
    N_interp::SLP.Interpreter{Vector{Float64}}
    mon_interp::SLP.Interpreter{Vector{Float64}}
    freq_interp::SLP.Interpreter{Vector{Float64}}
    cs_interp::SLP.Interpreter{Vector{Float64}}
    dft_cache::Dict{Tuple{Int,Int},Tuple{Matrix{Float64},Matrix{Float64}}}
    # Small fixed-size buffers
    x_dx::Vector{Float64}
    ddx_t::Vector{Float64}
    tp_buf::Vector{Float64}
    N_val::Vector{Float64}
    J_all::Matrix{Float64}
    M_mat::Matrix{Float64}
    C_avg::Matrix{Float64}
    K_avg::Matrix{Float64}
    freqs_buf::Vector{Float64}
    harm_ks::Vector{Int}
    cs_buf::Vector{Float64}
    mon_buf::Vector{Float64}
    Lk_buf::Matrix{ComplexF64}
    ipiv_n::Vector{BlasInt}
    rhs_n::Vector{ComplexF64}
    tail_L_inv_mats::Array{ComplexF64,3}
    # Dynamic buffers resized lazily when (N_fft, Kmax, M_cert) grows
    grid_buf::Matrix{Float64}
    grid_res::Matrix{Float64}
    hat_re::Matrix{Float64}
    hat_im::Matrix{Float64}
    hat_res_re::Matrix{Float64}
    hat_res_im::Matrix{Float64}
    F_hat::Matrix{ComplexF64}
    Q_x::Array{ComplexF64,3}
    Q_dx::Array{ComplexF64,3}
    F_R_vec::Vector{Float64}
    F_R_backup::Vector{Float64}
    DF_R::Matrix{Float64}
    DF_work::Matrix{Float64}
    ipiv::Vector{BlasInt}
    da_buf::Vector{Float64}
    A_R::Matrix{Float64}
    col_vec::Vector{Float64}
    mapped_vec::Vector{Float64}
    U_t2f::Matrix{Float64}
    W_t2f::Matrix{Float64}
    t2f_wl::Vector{Float64}
    tail_idx::Vector{Int}
    cx_re::Matrix{Float64}
    cx_im::Matrix{Float64}
    kw_buf::Vector{Float64}
    kw2_buf::Vector{Float64}
    a_bar::Matrix{ComplexF64}
    a_cur::Matrix{ComplexF64}
    a_next::Matrix{ComplexF64}
    kept_modes::BitMatrix
end

function CertificationWorkspace(v::ODEVerifier)
    n = v.n
    n_comp = v.ansatz_offsets[end] - 1
    n_mon = max(1, length(v.monomial_deg))
    return CertificationWorkspace(
        SLP.Interpreter(Vector{Float64}, v.M_seq),
        SLP.Interpreter(Vector{Float64}, v.N_eval_seq),
        SLP.Interpreter(Vector{Float64}, v.N_jac_seq),
        SLP.Interpreter(Vector{Float64}, v.monomial_seq),
        SLP.Interpreter(Vector{Float64}, v.ansatz_freq_seq),
        SLP.Interpreter(Vector{Float64}, v.ansatz_cs_seq),
        Dict{Tuple{Int,Int},Tuple{Matrix{Float64},Matrix{Float64}}}(),
        zeros(Float64, 2n),
        Vector{Float64}(undef, n),
        zeros(Float64, 1 + v.n_swept),
        Vector{Float64}(undef, n),
        Matrix{Float64}(undef, n, 2n),
        Matrix{Float64}(undef, n, n),
        Matrix{Float64}(undef, n, n),
        Matrix{Float64}(undef, n, n),
        Vector{Float64}(undef, n_comp),
        Vector{Int}(undef, n_comp),
        Vector{Float64}(undef, 2 * n_comp),
        Vector{Float64}(undef, n_mon),
        Matrix{ComplexF64}(undef, n, n),
        Vector{BlasInt}(undef, n),
        Vector{ComplexF64}(undef, n),
        Array{ComplexF64,3}(undef, 0, 0, 0),
        Matrix{Float64}(undef, 0, 0),
        Matrix{Float64}(undef, 0, 0),
        Matrix{Float64}(undef, 0, 0),
        Matrix{Float64}(undef, 0, 0),
        Matrix{Float64}(undef, 0, 0),
        Matrix{Float64}(undef, 0, 0),
        Matrix{ComplexF64}(undef, 0, 0),
        Array{ComplexF64,3}(undef, 0, 0, 0),
        Array{ComplexF64,3}(undef, 0, 0, 0),
        Vector{Float64}(undef, 0),
        Vector{Float64}(undef, 0),
        Matrix{Float64}(undef, 0, 0),
        Matrix{Float64}(undef, 0, 0),
        Vector{BlasInt}(undef, 0),
        Vector{Float64}(undef, 0),
        Matrix{Float64}(undef, 0, 0),
        Vector{Float64}(undef, 0),
        Vector{Float64}(undef, 0),
        Matrix{Float64}(undef, 0, 0),
        Matrix{Float64}(undef, 0, 0),
        Vector{Float64}(undef, 0),
        Int[],
        Matrix{Float64}(undef, 0, 0),
        Matrix{Float64}(undef, 0, 0),
        Vector{Float64}(undef, 0),
        Vector{Float64}(undef, 0),
        Matrix{ComplexF64}(undef, 0, 0),
        Matrix{ComplexF64}(undef, 0, 0),
        Matrix{ComplexF64}(undef, 0, 0),
        BitMatrix(undef, 0, 0),
    )
end

function ensure_certification_buffers!(
    ws::CertificationWorkspace, n::Int, M_cert::Int, Kmax::Int, N_fft::Int
)
    ncols = n + 2 * n * n
    N_fin = n * (2 * M_cert + 1)
    if n >= 2
        n_tail = Kmax - M_cert
        if size(ws.tail_L_inv_mats) != (n, n, n_tail)
            ws.tail_L_inv_mats = Array{ComplexF64,3}(undef, n, n, n_tail)
        end
    end
    if size(ws.grid_buf) != (N_fft, ncols)
        ws.grid_buf = Matrix{Float64}(undef, N_fft, ncols)
        ws.grid_res = Matrix{Float64}(undef, N_fft, n)
    end
    if size(ws.hat_re) != (Kmax + 1, ncols)
        ws.hat_re = Matrix{Float64}(undef, Kmax + 1, ncols)
        ws.hat_im = Matrix{Float64}(undef, Kmax + 1, ncols)
    end
    if size(ws.hat_res_re) != (M_cert + 1, n)
        ws.hat_res_re = Matrix{Float64}(undef, M_cert + 1, n)
        ws.hat_res_im = Matrix{Float64}(undef, M_cert + 1, n)
    end
    if size(ws.F_hat) != (Kmax + 1, n)
        ws.F_hat = Matrix{ComplexF64}(undef, Kmax + 1, n)
        ws.Q_x = Array{ComplexF64,3}(undef, Kmax + 1, n, n)
        ws.Q_dx = Array{ComplexF64,3}(undef, Kmax + 1, n, n)
    end
    if length(ws.F_R_vec) != N_fin
        ws.F_R_vec = Vector{Float64}(undef, N_fin)
        ws.F_R_backup = Vector{Float64}(undef, N_fin)
        ws.DF_R = Matrix{Float64}(undef, N_fin, N_fin)
        ws.DF_work = Matrix{Float64}(undef, N_fin, N_fin)
        ws.ipiv = Vector{BlasInt}(undef, N_fin)
        ws.da_buf = Vector{Float64}(undef, N_fin)
        ws.A_R = Matrix{Float64}(undef, N_fin, N_fin)
        ws.col_vec = Vector{Float64}(undef, N_fin)
        ws.mapped_vec = Vector{Float64}(undef, N_fin)
    end
    max_t2f_active = Kmax * n
    need_t2f_cols = 2 * max_t2f_active
    if size(ws.U_t2f, 1) != N_fin || size(ws.U_t2f, 2) < need_t2f_cols
        ws.U_t2f = Matrix{Float64}(undef, N_fin, need_t2f_cols)
        ws.W_t2f = Matrix{Float64}(undef, N_fin, need_t2f_cols)
    end
    if length(ws.t2f_wl) < max_t2f_active
        resize!(ws.t2f_wl, max_t2f_active)
    end
    if size(ws.a_bar) != (M_cert + 1, n)
        ws.a_bar = Matrix{ComplexF64}(undef, M_cert + 1, n)
        ws.a_cur = Matrix{ComplexF64}(undef, M_cert + 1, n)
        ws.a_next = Matrix{ComplexF64}(undef, M_cert + 1, n)
        ws.kept_modes = BitMatrix(undef, M_cert + 1, n)
        ws.cx_re = Matrix{Float64}(undef, M_cert, n)
        ws.cx_im = Matrix{Float64}(undef, M_cert, n)
        ws.kw_buf = Vector{Float64}(undef, M_cert)
        ws.kw2_buf = Vector{Float64}(undef, M_cert)
    end
    return nothing
end

# Hermitian-symmetric mode access: stored for k >= 0; mode -k is conj(mode k).
@inline function hermitian_mode(A::Array{ComplexF64,3}, k::Int, i::Int, j::Int)
    return k >= 0 ? @inbounds(A[k + 1, i, j]) : conj(@inbounds(A[-k + 1, i, j]))
end

# Matrix 1-norm: max_j sum_i |A_{ij}|
function matrix_l1_norm(A::AbstractMatrix)
    best = 0.0
    @inbounds for j in axes(A, 2)
        s = 0.0
        for i in axes(A, 1)
            s += abs(A[i, j])
        end
        s > best && (best = s)
    end
    return best
end

@inline function fast_hypot(x::Float64, y::Float64)::Float64
    s = muladd(x, x, y * y)
    s == 0.0 && return 0.0
    return (s > 1e-290 && s < 1e290) ? sqrt(s) : hypot(x, y)
end

@inline fast_abs(z::ComplexF64)::Float64 = fast_hypot(real(z), imag(z))

# Exact smallest singular value of a 2x2 real or complex matrix without LAPACK allocation
@inline function min_singular_value_2x2(a, b, c, d)::Float64
    f2 = abs2(a) + abs2(b) + abs2(c) + abs2(d)
    f2 == 0.0 && return 0.0
    det_abs = abs(a * d - b * c)
    det_abs == 0.0 && return 0.0
    disc = f2 * f2 - 4.0 * det_abs * det_abs
    s1_sq = 0.5 * (f2 + (disc > 0.0 ? sqrt(disc) : 0.0))
    return det_abs / sqrt(s1_sq)
end

function invert_tail_mode!(
    dst::AbstractMatrix{ComplexF64},
    Lk_buf::Matrix{ComplexF64},
    ipiv_n::Vector{BlasInt},
    kw::Float64,
    need_bound::Bool,
    weight_vel::Bool,
)::Float64
    invert_lu!(dst, Lk_buf, ipiv_n) || return Inf
    need_bound || return 0.0
    w = weight_vel ? max(1.0, kw) : 1.0
    return w * matrix_l1_norm(dst)
end

# Rigorous upper bound on sup_{|k| > M_cert} ||L(k)^{-1}||_1 (and optionally |k|ω ||L(k)^{-1}||_1).
# For n == 2, also populates ws.tail_L_inv_mats in the same zero-allocation pass.
function tail_inverse_bound_and_cache!(
    ws::CertificationWorkspace,
    M::Matrix{Float64},
    C::Matrix{Float64},
    K::Matrix{Float64},
    ω::Float64,
    M_cert::Int,
    Kmax::Int;
    weight_vel::Bool=false,
)
    n = size(M, 1)
    # Scalar n == 1 fast path (zero matrix allocations, zero LAPACK)
    if n == 1
        m11, c11, k11 = M[1, 1], C[1, 1], K[1, 1]
        if iszero(m11)
            abs(c11) < 1e-13 && return Inf
            cinv = 1.0 / abs(c11)
            μ0 = abs(k11) * cinv
            K_asym = max(M_cert + 1, ceil(Int, 2.0 * μ0 / ω) + 1)
            bound = 0.0
            for k in (M_cert + 1):K_asym
                lk = complex(k11, k * ω * c11)
                al = abs(lk)
                al < 1e-13 && return Inf
                w = weight_vel ? max(1.0, k * ω) : 1.0
                val = w / al
                val > bound && (bound = val)
            end
            asym = weight_vel ? 2.0 * cinv : 2.0 * cinv / ((K_asym + 1) * ω)
            return max(bound, asym)
        else
            abs(m11) < 1e-13 && return Inf
            minv = 1.0 / abs(m11)
            μ1 = abs(c11) * minv
            μ0 = abs(k11) * minv
            k_req = ceil(Int, (μ1 + sqrt(μ1^2 + 2.0 * μ0)) / ω) + 1
            K_asym = max(M_cert + 1, k_req)
            bound = 0.0
            for k in (M_cert + 1):K_asym
                kw = k * ω
                lk = complex(-(kw^2) * m11 + k11, kw * c11)
                al = abs(lk)
                al < 1e-13 && return Inf
                w = weight_vel ? max(1.0, kw) : 1.0
                val = w / al
                val > bound && (bound = val)
            end
            k_next = K_asym + 1
            w_asym = weight_vel ? max(1.0, k_next * ω) : 1.0
            asym = w_asym * 2.0 * minv / ((k_next * ω)^2)
            return max(bound, asym)
        end
    end

    # Closed-form 2x2 fast path (zero allocations, zero LAPACK, fills tail_L_inv_mats in one pass)
    if n == 2
        @inbounds begin
            m11, m21, m12, m22 = M[1, 1], M[2, 1], M[1, 2], M[2, 2]
            c11, c21, c12, c22 = C[1, 1], C[2, 1], C[1, 2], C[2, 2]
            k11, k21, k12, k22 = K[1, 1], K[2, 1], K[1, 2], K[2, 2]
        end
        zero_M = (m11 == 0.0 && m21 == 0.0 && m12 == 0.0 && m22 == 0.0)
        if zero_M
            min_singular_value_2x2(c11, c12, c21, c22) < 1e-13 && return Inf
            inv_det = 1.0 / (c11 * c22 - c12 * c21)
            ci11, ci12 = c22 * inv_det, -c12 * inv_det
            ci21, ci22 = -c21 * inv_det, c11 * inv_det
            Cinv_norm = max(abs(ci11) + abs(ci21), abs(ci12) + abs(ci22))
            ck11 = ci11 * k11 + ci12 * k21
            ck21 = ci21 * k11 + ci22 * k21
            ck12 = ci11 * k12 + ci12 * k22
            ck22 = ci21 * k12 + ci22 * k22
            μ0 = max(abs(ck11) + abs(ck21), abs(ck12) + abs(ck22))
            K_asym = max(M_cert + 1, ceil(Int, 2.0 * μ0 / ω) + 1)
            asym = weight_vel ? 2.0 * Cinv_norm : 2.0 * Cinv_norm / ((K_asym + 1) * ω)
        else
            min_singular_value_2x2(m11, m12, m21, m22) < 1e-13 && return Inf
            inv_det = 1.0 / (m11 * m22 - m12 * m21)
            mi11, mi12 = m22 * inv_det, -m12 * inv_det
            mi21, mi22 = -m21 * inv_det, m11 * inv_det
            Minv_norm = max(abs(mi11) + abs(mi21), abs(mi12) + abs(mi22))
            mc11 = mi11 * c11 + mi12 * c21
            mc21 = mi21 * c11 + mi22 * c21
            mc12 = mi11 * c12 + mi12 * c22
            mc22 = mi21 * c12 + mi22 * c22
            μ1 = max(abs(mc11) + abs(mc21), abs(mc12) + abs(mc22))
            mk11 = mi11 * k11 + mi12 * k21
            mk21 = mi21 * k11 + mi22 * k21
            mk12 = mi11 * k12 + mi12 * k22
            mk22 = mi21 * k12 + mi22 * k22
            μ0 = max(abs(mk11) + abs(mk21), abs(mk12) + abs(mk22))
            k_req = ceil(Int, (μ1 + sqrt(μ1^2 + 2.0 * μ0)) / ω) + 1
            K_asym = max(M_cert + 1, k_req)
            k_next = K_asym + 1
            w_asym = weight_vel ? max(1.0, k_next * ω) : 1.0
            asym = w_asym * 2.0 * Minv_norm / ((k_next * ω)^2)
        end
        bound = 0.0
        L_inv_mats = ws.tail_L_inv_mats
        K_loop_hi = max(K_asym, Kmax)
        @inbounds for k in (M_cert + 1):K_loop_hi
            kw = k * ω
            kw2 = -(kw * kw)
            a11 = complex(kw2 * m11 + k11, kw * c11)
            a21 = complex(kw2 * m21 + k21, kw * c21)
            a12 = complex(kw2 * m12 + k12, kw * c12)
            a22 = complex(kw2 * m22 + k22, kw * c22)
            min_singular_value_2x2(a11, a12, a21, a22) < 1e-13 && return Inf
            inv_d = inv(a11 * a22 - a12 * a21)
            i11 = a22 * inv_d
            i21 = -a21 * inv_d
            i12 = -a12 * inv_d
            i22 = a11 * inv_d
            if k <= Kmax
                idx = k - M_cert
                L_inv_mats[1, 1, idx] = i11
                L_inv_mats[2, 1, idx] = i21
                L_inv_mats[1, 2, idx] = i12
                L_inv_mats[2, 2, idx] = i22
            end
            if k <= K_asym
                w = weight_vel ? max(1.0, kw) : 1.0
                n1 = max(abs(i11) + abs(i21), abs(i12) + abs(i22))
                val = w * n1
                val > bound && (bound = val)
            end
        end
        return max(bound, asym)
    end

    # General n >= 3 path
    if all(iszero, M)
        minimum(svdvals(C)) < 1e-13 && return Inf
        Cinv = inv(C)
        Cinv_norm = matrix_l1_norm(Cinv)
        μ0 = matrix_l1_norm(Cinv * K)
        K_asym = max(M_cert + 1, ceil(Int, 2 * μ0 / ω) + 1)
        asym = weight_vel ? 2 * Cinv_norm : 2 * Cinv_norm / ((K_asym + 1) * ω)
    else
        minimum(svdvals(M)) < 1e-13 && return Inf
        Minv = inv(M)
        Minv_norm = matrix_l1_norm(Minv)
        μ1 = matrix_l1_norm(Minv * C)
        μ0 = matrix_l1_norm(Minv * K)
        k_req = ceil(Int, (μ1 + sqrt(μ1^2 + 2 * μ0)) / ω) + 1
        K_asym = max(M_cert + 1, k_req)
        k_next = K_asym + 1
        w_asym = weight_vel ? max(1.0, k_next * ω) : 1.0
        asym = w_asym * 2 * Minv_norm / ((k_next * ω)^2)
    end

    bound = 0.0
    Lk_buf = ws.Lk_buf
    ipiv_n = ws.ipiv_n
    L_inv_mats = ws.tail_L_inv_mats
    K_loop_hi = max(K_asym, Kmax)
    n_tmp = K_asym > Kmax ? n : 0
    L_tmp = Matrix{ComplexF64}(undef, n_tmp, n_tmp)
    for k in (M_cert + 1):K_loop_hi
        kw = k * ω
        kw2 = -(kw * kw)
        @inbounds for j in 1:n, i in 1:n
            Lk_buf[i, j] = kw2 * M[i, j] + K[i, j] + im * (kw * C[i, j])
        end
        if k <= K_asym
            minimum(svdvals(Lk_buf)) < 1e-13 && return Inf
        end
        val = if k <= Kmax
            invert_tail_mode!(
                view(L_inv_mats, :, :, k - M_cert),
                Lk_buf,
                ipiv_n,
                kw,
                k <= K_asym,
                weight_vel,
            )
        else
            invert_tail_mode!(L_tmp, Lk_buf, ipiv_n, kw, true, weight_vel)
        end
        isfinite(val) || return Inf
        val > bound && (bound = val)
    end
    return max(bound, asym)
end

@inline function power_int(x::Float64, e::Int)
    e == 0 && return 1.0
    e == 1 && return x
    e == 2 && return x * x
    e == 3 && return x * x * x
    return x^e
end

function solve_radii_polynomial(
    Y0::Float64,
    Z1::Float64,
    A_norm::Float64,
    a_norm::Float64,
    deg_coeffs::Vector{Pair{Int,Float64}},
)
    (isfinite(Y0) && isfinite(Z1) && isfinite(A_norm) && Z1 < 1.0) || return (false, Inf)
    if isempty(deg_coeffs)
        return (true, Y0 / (1.0 - Z1))
    end
    one_m_Z1 = 1.0 - Z1
    # Fast exact path when all nonlinear monomials have degree <= 3 (the common cubic/quadratic case):
    # p(r) = Y0 - (1 - Z1) r + c2 r^2 + c3 r^3, strictly convex on r >= 0.
    max_p = deg_coeffs[end].first
    if max_p <= 3
        c2 = 0.0
        c3 = 0.0
        @inbounds for (p, Cp) in deg_coeffs
            if p == 2
                c2 += 2.0 * Cp
            elseif p == 3
                # 3 * Cp * ((a + r)^2 - a^2) = 6 * Cp * a * r + 3 * Cp * r^2
                c2 += 6.0 * Cp * a_norm
                c3 += 3.0 * Cp
            end
        end
        c2 *= A_norm
        c3 *= A_norm
        if c3 == 0.0
            c2 == 0.0 && return (true, Y0 / one_m_Z1)
            disc = one_m_Z1 * one_m_Z1 - 4.0 * c2 * Y0
            disc > 0.0 || return (false, Inf)
            r = (one_m_Z1 - sqrt(disc)) / (2.0 * c2)
            r_star = one_m_Z1 / (2.0 * c2)
            # Nudge slightly inside (r, r_star) so p(r_cert) < 0 strictly
            r_cert = min(r_star, r * (1.0 + 1e-12) + 1e-15)
            return if muladd(muladd(c2, r_cert, -one_m_Z1), r_cert, Y0) < 0.0
                (true, r_cert)
            else
                (false, Inf)
            end
        end
        # p'(r) = 3 c3 r^2 + 2 c2 r - (1 - Z1) = 0 -> unique positive root r_star
        r_star = (-c2 + sqrt(muladd(c2, c2, 3.0 * c3 * one_m_Z1))) / (3.0 * c3)
        p_star = muladd(muladd(muladd(c3, r_star, c2), r_star, -one_m_Z1), r_star, Y0)
        p_star < 0.0 || return (false, Inf)
        # Convex Newton from r = Y0 / (1 - Z1) converges monotonically from below to the smaller root
        r = min(r_star, Y0 / one_m_Z1)
        for _ in 1:12
            pr = muladd(muladd(muladd(c3, r, c2), r, -one_m_Z1), r, Y0)
            pr < 0.0 && return (true, r)
            dpr = muladd(muladd(3.0 * c3, r, 2.0 * c2), r, -one_m_Z1)
            dpr >= 0.0 && break
            step = -pr / dpr
            r_next = r + step
            if !(r_next < r_star)
                r = 0.5 * (r + r_star)
                break
            end
            r = r_next
            step <= 1e-13 * max(r, 1e-15) && break
        end
        # Ensure strict p(r) < 0 (nudge slightly past root toward r_star)
        r_try = min(r_star, r * (1.0 + 1e-11) + 1e-15)
        if muladd(muladd(muladd(c3, r_try, c2), r_try, -one_m_Z1), r_try, Y0) < 0.0
            return (true, r_try)
        end
        # Fallback bisection on [r, r_star] (only if near-tangent)
        lo, hi = r, r_star
        for _ in 1:40
            mid = 0.5 * (lo + hi)
            if muladd(muladd(muladd(c3, mid, c2), mid, -one_m_Z1), mid, Y0) < 0.0
                hi = mid
            else
                lo = mid
            end
        end
        return (true, hi)
    end

    function eval_radii_poly(r::Float64)
        Δ = 0.0
        ar = a_norm + r
        @inbounds for (p, Cp) in deg_coeffs
            Δ += p * Cp * (power_int(ar, p - 1) - power_int(a_norm, p - 1))
        end
        return A_norm * r * Δ - one_m_Z1 * r + Y0
    end
    function eval_radii_poly_deriv(r::Float64)
        dΔ = 0.0
        ar = a_norm + r
        @inbounds for (p, Cp) in deg_coeffs
            dΔ +=
                p *
                Cp *
                (
                    (power_int(ar, p - 1) - power_int(a_norm, p - 1)) +
                    r * (p - 1) * power_int(ar, p - 2)
                )
        end
        return A_norm * dΔ - one_m_Z1
    end

    r_hi = max(1e-6, 2.0 * Y0 / one_m_Z1)
    for _ in 1:60
        eval_radii_poly_deriv(r_hi) > 0.0 && break
        r_hi *= 2.0
    end
    eval_radii_poly_deriv(r_hi) <= 0.0 && return (false, Inf)
    r_lo = 0.0
    for _ in 1:52
        r_mid = 0.5 * (r_lo + r_hi)
        if eval_radii_poly_deriv(r_mid) < 0.0
            r_lo = r_mid
        else
            r_hi = r_mid
        end
    end
    r_star = 0.5 * (r_lo + r_hi)
    eval_radii_poly(r_star) < 0.0 || return (false, Inf)

    a_lo, a_hi = 0.0, r_star
    for _ in 1:52
        mid = 0.5 * (a_lo + a_hi)
        if eval_radii_poly(mid) < 0.0
            a_hi = mid
        else
            a_lo = mid
        end
    end
    return (true, a_hi)
end

# Parameter-point-invariant quantities shared across all branches at a given sweep point.
struct CertificationPointContext
    ω::Float64
    M_cert::Int
    Kmax::Int
    N_fft::Int
    E_dft_re::Matrix{Float64}
    E_dft_im::Matrix{Float64}
    tail_L_inv::Float64
    deg_coeffs::Vector{Pair{Int,Float64}}
    harm_ks::Vector{Int}
end

function prepare_certification_point_context(
    v::ODEVerifier,
    ws::CertificationWorkspace,
    swept_vals::Vector{Float64},
    max_harmonic::Int,
    refine::Bool,
)::CertificationPointContext
    n = v.n
    if v.freq_direct
        @inbounds for idx in eachindex(ws.freqs_buf)
            sidx = v.freq_swept_idx[idx]
            ws.freqs_buf[idx] =
                sidx > 0 ? v.freq_scale[idx] * swept_vals[sidx] : v.freq_scale[idx]
        end
    else
        SLP.execute!(ws.freqs_buf, ws.freq_interp, swept_vals)
    end
    ω = base_frequency(ws.freqs_buf)

    n_comp = length(ws.freqs_buf)
    harm_ks = ws.harm_ks
    M0 = 0
    @inbounds for idx in 1:n_comp
        k = round(Int, ws.freqs_buf[idx] / ω)
        harm_ks[idx] = k
        ak = abs(k)
        ak > M0 && (M0 = ak)
    end

    M_cert = if max_harmonic == 0
        min(25, max(3 * M0, ceil(Int, 8.0 / ω), 11))
    else
        max(max_harmonic, M0)
    end
    M_active = refine ? M_cert : M0
    Kmax = max(v.max_degree * M_active + 4, M_cert + 4)
    N_fft = max(16, 2 * Kmax + 2)
    T = 2π / ω

    dft_key = (Kmax, N_fft)
    E_dft_re, E_dft_im = get!(ws.dft_cache, dft_key) do
        return dft_matrices(Kmax, N_fft)
    end

    ensure_certification_buffers!(ws, n, M_cert, Kmax, N_fft)

    # Precompute k*ω and -(k*ω)^2 once per parameter point for Fourier synthesis
    @inbounds for k in 1:M_cert
        kw = k * ω
        ws.kw_buf[k] = kw
        ws.kw2_buf[k] = -(kw * kw)
    end

    # Evaluate mass matrix M and time-averaged linear matrices C_avg, K_avg at zero state
    if v.M_is_const
        copyto!(ws.M_mat, v.M_const)
    else
        SLP.execute!(vec(ws.M_mat), ws.M_interp, swept_vals)
    end

    fill!(ws.x_dx, 0.0)
    @inbounds for i in 1:v.n_swept
        ws.tp_buf[1 + i] = swept_vals[i]
    end
    J_all = ws.J_all
    if !v.linear_time_dep
        # Linear terms are time-independent: 1 evaluation instead of N_fft!
        ws.tp_buf[1] = 0.0
        SLP.execute!(ws.N_val, J_all, ws.N_interp, ws.x_dx, ws.tp_buf)
        @inbounds for j in 1:n, i in 1:n
            ws.K_avg[i, j] = J_all[i, j]
            ws.C_avg[i, j] = J_all[i, n + j]
        end
    else
        fill!(ws.C_avg, 0.0)
        fill!(ws.K_avg, 0.0)
        @inbounds for m in 0:(N_fft - 1)
            ws.tp_buf[1] = m * T / N_fft
            SLP.execute!(ws.N_val, J_all, ws.N_interp, ws.x_dx, ws.tp_buf)
            for j in 1:n, i in 1:n
                ws.K_avg[i, j] += J_all[i, j]
                ws.C_avg[i, j] += J_all[i, n + j]
            end
        end
        invN = 1.0 / N_fft
        ws.K_avg .*= invN
        ws.C_avg .*= invN
    end

    tail_L_inv = tail_inverse_bound_and_cache!(
        ws,
        ws.M_mat,
        ws.C_avg,
        ws.K_avg,
        ω,
        M_cert,
        Kmax;
        weight_vel=v.has_velocity_nonlinearity,
    )

    # Compute monomial coefficient l1 bounds once per parameter point
    deg_coeffs = if v.monomial_is_const
        v.const_deg_coeffs
    else
        dc = Pair{Int,Float64}[]
        n_mon = length(v.monomial_deg)
        if n_mon > 0
            deg_map = Dict{Int,Float64}()
            any_td = any(v.monomial_time_dep)
            if !any_td
                ws.tp_buf[1] = 0.0
                SLP.execute!(ws.mon_buf, ws.mon_interp, ws.tp_buf)
                @inbounds for idx in 1:n_mon
                    d_val = v.monomial_deg[idx]
                    deg_map[d_val] = get(deg_map, d_val, 0.0) + abs(ws.mon_buf[idx])
                end
            else
                c_grid = Matrix{Float64}(undef, N_fft, n_mon)
                @inbounds for m in 0:(N_fft - 1)
                    ws.tp_buf[1] = m * T / N_fft
                    SLP.execute!(ws.mon_buf, ws.mon_interp, ws.tp_buf)
                    for idx in 1:n_mon
                        c_grid[m + 1, idx] = ws.mon_buf[idx]
                    end
                end
                c_hat_re = E_dft_re * c_grid
                c_hat_im = E_dft_im * c_grid
                @inbounds for idx in 1:n_mon
                    c_l1 = 0.0
                    v0 = complex(c_hat_re[1, idx], c_hat_im[1, idx])
                    if abs(v0) > 1e-15
                        c_l1 += abs(real(v0))
                    end
                    for k in 1:Kmax
                        av = fast_hypot(c_hat_re[k + 1, idx], c_hat_im[k + 1, idx])
                        av > 1e-15 && (c_l1 += 2.0 * av)
                    end
                    d_val = v.monomial_deg[idx]
                    deg_map[d_val] = get(deg_map, d_val, 0.0) + c_l1
                end
            end
            for kv in deg_map
                push!(dc, kv)
            end
            sort!(dc; by=first)
        end
        dc
    end

    return CertificationPointContext(
        ω, M_cert, Kmax, N_fft, E_dft_re, E_dft_im, tail_L_inv, deg_coeffs, harm_ks
    )
end

function upgrade_certification_point_context(
    v::ODEVerifier,
    ws::CertificationWorkspace,
    src_ws::CertificationWorkspace,
    base::CertificationPointContext,
    swept_vals::Vector{Float64},
    M_cert::Int,
    refine::Bool,
)
    if !v.monomial_is_const && any(v.monomial_time_dep)
        return prepare_certification_point_context(v, ws, swept_vals, M_cert, refine)
    end
    n = v.n
    ω = base.ω
    M0 = 0
    @inbounds for k in base.harm_ks
        ak = abs(k)
        ak > M0 && (M0 = ak)
    end
    M_use = max(M_cert, M0)
    M_active = refine ? M_use : M0
    Kmax = max(v.max_degree * M_active + 4, M_use + 4)
    N_fft = max(16, 2 * Kmax + 2)

    E_dft_re, E_dft_im = get!(ws.dft_cache, (Kmax, N_fft)) do
        return dft_matrices(Kmax, N_fft)
    end
    ensure_certification_buffers!(ws, n, M_use, Kmax, N_fft)
    copyto!(ws.M_mat, src_ws.M_mat)
    copyto!(ws.C_avg, src_ws.C_avg)
    copyto!(ws.K_avg, src_ws.K_avg)

    @inbounds for k in 1:M_use
        kw = k * ω
        ws.kw_buf[k] = kw
        ws.kw2_buf[k] = -(kw * kw)
    end

    tail_L_inv = tail_inverse_bound_and_cache!(
        ws,
        ws.M_mat,
        ws.C_avg,
        ws.K_avg,
        ω,
        M_use,
        Kmax;
        weight_vel=v.has_velocity_nonlinearity,
    )

    return CertificationPointContext(
        ω, M_use, Kmax, N_fft, E_dft_re, E_dft_im, tail_L_inv, base.deg_coeffs, base.harm_ks
    )
end
