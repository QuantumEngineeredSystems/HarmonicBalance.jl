const SQRT2 = sqrt(2.0)
const INV_SQRT2 = 1.0 / sqrt(2.0)

function compute_dft_range!(
    ws::CertificationWorkspace, ctx::CertificationPointContext, n::Int, k_lo::Int, k_hi::Int
)
    k_lo <= k_hi || return nothing
    rows = (k_lo + 1):(k_hi + 1)
    hat_re = ws.hat_re
    hat_im = ws.hat_im
    mul!(view(hat_re, rows, :), view(ctx.E_dft_re, rows, :), ws.grid_buf)
    mul!(view(hat_im, rows, :), view(ctx.E_dft_im, rows, :), ws.grid_buf)
    F_hat = ws.F_hat
    Q_x = ws.Q_x
    Q_dx = ws.Q_dx
    k_start = k_lo == 0 ? 1 : k_lo
    if k_lo == 0
        @inbounds for i in 1:n
            r0 = hat_re[1, i]
            i0 = hat_im[1, i]
            F_hat[1, i] = muladd(r0, r0, i0 * i0) > 1e-30 ? complex(r0) : 0.0im
        end
    end
    @inbounds for i in 1:n, k in k_start:k_hi
        rk = hat_re[k + 1, i]
        ik = hat_im[k + 1, i]
        F_hat[k + 1, i] = muladd(rk, rk, ik * ik) > 1e-30 ? complex(rk, ik) : 0.0im
    end
    col_x = n
    col_dx = n + n * n
    @inbounds for j in 1:n, i in 1:n
        off = (j - 1) * n + i
        cx = col_x + off
        cdx = col_dx + off
        if k_lo == 0
            rx0 = hat_re[1, cx]
            ix0 = hat_im[1, cx]
            Q_x[1, i, j] = muladd(rx0, rx0, ix0 * ix0) > 1e-30 ? complex(rx0) : 0.0im
            rdx0 = hat_re[1, cdx]
            idx0 = hat_im[1, cdx]
            Q_dx[1, i, j] = muladd(rdx0, rdx0, idx0 * idx0) > 1e-30 ? complex(rdx0) : 0.0im
        end
        for k in k_start:k_hi
            rxk = hat_re[k + 1, cx]
            ixk = hat_im[k + 1, cx]
            Q_x[k + 1, i, j] =
                muladd(rxk, rxk, ixk * ixk) > 1e-30 ? complex(rxk, ixk) : 0.0im
            rdxk = hat_re[k + 1, cdx]
            idxk = hat_im[k + 1, cdx]
            Q_dx[k + 1, i, j] =
                muladd(rdxk, rdxk, idxk * idxk) > 1e-30 ? complex(rdxk, idxk) : 0.0im
        end
    end
    return nothing
end

function prepare_synthesis_coefficients!(
    ws::CertificationWorkspace, a_cur::Matrix{ComplexF64}, n::Int, M_cert::Int, N_fft::Int
)::Int
    max_k = 0
    @inbounds for j in 1:n, k in M_cert:-1:0
        if !iszero(a_cur[k + 1, j])
            k > max_k && (max_k = k)
            break
        end
    end
    s2N = 2.0 * N_fft
    cx_re = ws.cx_re
    cx_im = ws.cx_im
    @inbounds for j in 1:n, k in 1:max_k
        ak = a_cur[k + 1, j]
        cx_re[k, j] = s2N * real(ak)
        cx_im[k, j] = s2N * imag(ak)
    end
    return max_k
end

@inline function synthesize_state!(
    x_dx::Vector{Float64},
    ddx_t::Vector{Float64},
    a_cur::Matrix{ComplexF64},
    cx_re::Matrix{Float64},
    cx_im::Matrix{Float64},
    E_dft_re::Matrix{Float64},
    E_dft_im::Matrix{Float64},
    kw_buf::Vector{Float64},
    kw2_buf::Vector{Float64},
    n::Int,
    max_k::Int,
    mp1::Int,
)
    @inbounds for j in 1:n
        xv = real(a_cur[1, j])
        dxv = 0.0
        ddxv = 0.0
        @simd for k in 1:max_k
            er = E_dft_re[k + 1, mp1]
            ei = E_dft_im[k + 1, mp1]
            cr = cx_re[k, j]
            ci = cx_im[k, j]
            re2 = muladd(cr, er, ci * ei)
            im2 = muladd(ci, er, -cr * ei)
            xv += re2
            dxv = muladd(-kw_buf[k], im2, dxv)
            ddxv = muladd(kw2_buf[k], re2, ddxv)
        end
        x_dx[j] = xv
        x_dx[n + j] = dxv
        ddx_t[j] = ddxv
    end
    return nothing
end

# Residual-only assembly: evaluates N_eval_interp (no Jacobian), computes DFT only for
# rows 0:M_cert and n columns, and writes ws.F_R_vec.
function assemble_fourier_residual!(
    v::ODEVerifier,
    ws::CertificationWorkspace,
    a_cur::Matrix{ComplexF64},
    ctx::CertificationPointContext,
    swept_vals::Vector{Float64},
)
    n = v.n
    ω = ctx.ω
    M_cert = ctx.M_cert
    N_fft = ctx.N_fft
    E_dft_re = ctx.E_dft_re
    E_dft_im = ctx.E_dft_im
    dt = (2π / ω) / N_fft
    M_mat = ws.M_mat
    grid_res = ws.grid_res
    x_dx = ws.x_dx
    ddx_t = ws.ddx_t
    tp_buf = ws.tp_buf
    N_val = ws.N_val
    cx_re = ws.cx_re
    cx_im = ws.cx_im
    kw_buf = ws.kw_buf
    kw2_buf = ws.kw2_buf

    @inbounds for i in 1:v.n_swept
        tp_buf[1 + i] = swept_vals[i]
    end

    max_k = prepare_synthesis_coefficients!(ws, a_cur, n, M_cert, N_fft)

    @inbounds for m in 0:(N_fft - 1)
        tp_buf[1] = m * dt
        mp1 = m + 1
        synthesize_state!(
            x_dx,
            ddx_t,
            a_cur,
            cx_re,
            cx_im,
            E_dft_re,
            E_dft_im,
            kw_buf,
            kw2_buf,
            n,
            max_k,
            mp1,
        )

        SLP.execute!(N_val, ws.N_eval_interp, x_dx, tp_buf)
        for i in 1:n
            acc = N_val[i]
            for j in 1:n
                acc += M_mat[i, j] * ddx_t[j]
            end
            grid_res[mp1, i] = acc
        end
    end

    hat_res_re = ws.hat_res_re
    hat_res_im = ws.hat_res_im
    if n == 1
        @inbounds for r in 1:(M_cert + 1)
            hat_res_re[r, 1] = 0.0
            hat_res_im[r, 1] = 0.0
        end
        @inbounds for m in 1:N_fft
            g = grid_res[m, 1]
            @simd for r in 1:(M_cert + 1)
                hat_res_re[r, 1] = muladd(E_dft_re[r, m], g, hat_res_re[r, 1])
                hat_res_im[r, 1] = muladd(E_dft_im[r, m], g, hat_res_im[r, 1])
            end
        end
    else
        rows = 1:(M_cert + 1)
        mul!(hat_res_re, view(E_dft_re, rows, :), grid_res)
        mul!(hat_res_im, view(E_dft_im, rows, :), grid_res)
    end

    F_R_vec = ws.F_R_vec
    @inbounds for i in 1:n
        v0 = hat_res_re[1, i]
        F_R_vec[i] = abs(v0) > 1e-15 ? v0 : 0.0
    end
    @inbounds for k in 1:M_cert
        rc = (2 * k - 1) * n
        rs = 2 * k * n
        for i in 1:n
            fr = hat_res_re[k + 1, i]
            fi = hat_res_im[k + 1, i]
            if muladd(fr, fr, fi * fi) > 1e-30
                F_R_vec[rc + i] = SQRT2 * fr
                F_R_vec[rs + i] = SQRT2 * fi
            else
                F_R_vec[rc + i] = 0.0
                F_R_vec[rs + i] = 0.0
            end
        end
    end
    return nothing
end

function assemble_fourier_system!(
    v::ODEVerifier,
    ws::CertificationWorkspace,
    a_cur::Matrix{ComplexF64},
    ctx::CertificationPointContext,
    swept_vals::Vector{Float64};
    full_dft::Bool=true,
)
    n = v.n
    ω = ctx.ω
    M_cert = ctx.M_cert
    Kmax = ctx.Kmax
    N_fft = ctx.N_fft
    E_dft_re = ctx.E_dft_re
    E_dft_im = ctx.E_dft_im
    dt = (2π / ω) / N_fft
    M_mat = ws.M_mat
    C_avg = ws.C_avg
    K_avg = ws.K_avg
    grid_buf = ws.grid_buf
    x_dx = ws.x_dx
    ddx_t = ws.ddx_t
    tp_buf = ws.tp_buf
    N_val = ws.N_val
    J_all = ws.J_all
    cx_re = ws.cx_re
    cx_im = ws.cx_im
    kw_buf = ws.kw_buf
    kw2_buf = ws.kw2_buf

    @inbounds for i in 1:v.n_swept
        tp_buf[1 + i] = swept_vals[i]
    end

    max_k = prepare_synthesis_coefficients!(ws, a_cur, n, M_cert, N_fft)

    @inbounds for m in 0:(N_fft - 1)
        tp_buf[1] = m * dt
        mp1 = m + 1
        synthesize_state!(
            x_dx,
            ddx_t,
            a_cur,
            cx_re,
            cx_im,
            E_dft_re,
            E_dft_im,
            kw_buf,
            kw2_buf,
            n,
            max_k,
            mp1,
        )

        SLP.execute!(N_val, J_all, ws.N_interp, x_dx, tp_buf)
        for i in 1:n
            acc = N_val[i]
            for j in 1:n
                acc += M_mat[i, j] * ddx_t[j]
            end
            grid_buf[mp1, i] = acc
        end
        col_x = n
        col_dx = n + n * n
        for j in 1:n, i in 1:n
            off = (j - 1) * n + i
            grid_buf[mp1, col_x + off] = J_all[i, j] - K_avg[i, j]
            grid_buf[mp1, col_dx + off] = J_all[i, n + j] - C_avg[i, j]
        end
    end

    K_hi = full_dft ? Kmax : min(Kmax, 2 * M_cert)
    compute_dft_range!(ws, ctx, n, 0, K_hi)

    F_hat = ws.F_hat
    Q_x = ws.Q_x
    Q_dx = ws.Q_dx
    F_R_vec = ws.F_R_vec
    DF_R = ws.DF_R

    # Real unitary Fourier basis: [a_0, sqrt(2)*Re(a_1), sqrt(2)*Im(a_1), ...]
    @inbounds for i in 1:n
        F_R_vec[i] = real(F_hat[1, i])
    end
    @inbounds for k in 1:M_cert
        rc = (2 * k - 1) * n
        rs = 2 * k * n
        for i in 1:n
            fk = F_hat[k + 1, i]
            F_R_vec[rc + i] = SQRT2 * real(fk)
            F_R_vec[rs + i] = SQRT2 * imag(fk)
        end
    end

    # Assemble DF_R = U^* DF_M U in column-major order
    # Column l = 0
    @inbounds for j in 1:n
        for i in 1:n
            DF_R[i, j] = K_avg[i, j] + real(Q_x[1, i, j])
        end
        for k in 1:M_cert
            rc = (2 * k - 1) * n
            rs = 2 * k * n
            for i in 1:n
                p = Q_x[k + 1, i, j]
                DF_R[rc + i, j] = SQRT2 * real(p)
                DF_R[rs + i, j] = SQRT2 * imag(p)
            end
        end
    end

    # Columns l = 1:M_cert
    @inbounds for l in 1:M_cert
        cc = (2 * l - 1) * n
        cs = 2 * l * n
        lw = l * ω
        lw2 = -(lw * lw)
        for j in 1:n
            # Row k = 0: D(0, +l) = conj(Q_x[l]) + i*lw*conj(Q_dx[l])
            for i in 1:n
                px = Q_x[l + 1, i, j]
                pdx = Q_dx[l + 1, i, j]
                d_re = real(px) + lw * imag(pdx)
                d_im = -imag(px) + lw * real(pdx)
                DF_R[i, cc + j] = SQRT2 * d_re
                DF_R[i, cs + j] = -SQRT2 * d_im
            end
            # Rows k = 1:M_cert
            for k in 1:M_cert
                rc = (2 * k - 1) * n
                rs = 2 * k * n
                dk_p = k - l
                dk_n = k + l
                has_n = dk_n <= K_hi
                is_diag = k == l
                for i in 1:n
                    # P = D(+k, +l)
                    qx_p = hermitian_mode(Q_x, dk_p, i, j)
                    qdx_p = hermitian_mode(Q_dx, dk_p, i, j)
                    pr = real(qx_p) - lw * imag(qdx_p)
                    pi_ = imag(qx_p) + lw * real(qdx_p)
                    if is_diag
                        pr += lw2 * M_mat[i, j] + K_avg[i, j]
                        pi_ += lw * C_avg[i, j]
                    end
                    # N = D(+k, -l) = Q_x[k+l] - i*lw*Q_dx[k+l]
                    if has_n
                        qx_n = Q_x[dk_n + 1, i, j]
                        qdx_n = Q_dx[dk_n + 1, i, j]
                        nr = real(qx_n) + lw * imag(qdx_n)
                        ni = imag(qx_n) - lw * real(qdx_n)
                    else
                        nr = 0.0
                        ni = 0.0
                    end
                    DF_R[rc + i, cc + j] = pr + nr
                    DF_R[rs + i, cc + j] = pi_ + ni
                    DF_R[rc + i, cs + j] = -pi_ + ni
                    DF_R[rs + i, cs + j] = pr - nr
                end
            end
        end
    end
    return nothing
end

function apply_newton_step!(
    a_dst::Matrix{ComplexF64},
    a_src::Matrix{ComplexF64},
    da::Vector{Float64},
    step::Float64,
    n::Int,
    M_cert::Int,
)
    s_inv2 = step * INV_SQRT2
    @inbounds for j in 1:n
        val0 = real(a_src[1, j]) - step * da[j]
        a_dst[1, j] = abs(val0) > 1e-15 ? complex(val0) : 0.0im
        for k in 1:M_cert
            rc = (2 * k - 1) * n + j
            rs = 2 * k * n + j
            ak = a_src[k + 1, j]
            vr = real(ak) - s_inv2 * da[rc]
            vi = imag(ak) - s_inv2 * da[rs]
            avg = complex(vr, vi)
            a_dst[k + 1, j] = abs(avg) > 1e-15 ? avg : 0.0im
        end
    end
    return nothing
end

function fourier_newton_refine!(
    v::ODEVerifier,
    ws::CertificationWorkspace,
    ctx::CertificationPointContext,
    swept_vals::Vector{Float64};
    maxiter::Int=15,
    tol::Float64=1e-10,
)::Bool
    n = v.n
    M_cert = ctx.M_cert
    Kmax = ctx.Kmax
    K_newton = min(Kmax, 2 * M_cert)

    copyto!(ws.a_cur, ws.a_bar)
    assemble_fourier_system!(v, ws, ws.a_cur, ctx, swept_vals; full_dft=false)
    df_fresh = true

    # Stage 1a: Lyapunov-Schmidt tail warm-start (up to 2 frozen-kept steps) in real Fourier basis.
    # Factor DF_tail once and evaluate residual-only F(a_next) to avoid full Jacobian re-assembly.
    tail_idx = ws.tail_idx
    empty!(tail_idx)
    @inbounds for j in 1:n
        ws.kept_modes[1, j] || push!(tail_idx, j)
    end
    @inbounds for k in 1:M_cert
        rc = (2 * k - 1) * n
        rs = 2 * k * n
        for j in 1:n
            if !ws.kept_modes[k + 1, j]
                push!(tail_idx, rc + j)
                push!(tail_idx, rs + j)
            end
        end
    end
    da = ws.da_buf
    DF_work = ws.DF_work
    ipiv = ws.ipiv
    F_R_vec = ws.F_R_vec
    F_R_backup = ws.F_R_backup
    if !isempty(tail_idx)
        ntail = length(tail_idx)
        F_tail = view(ws.col_vec, 1:ntail)
        DF_tail = view(DF_work, 1:ntail, 1:ntail)
        ipiv_tail = view(ipiv, 1:ntail)
        tail_lu_ready = false
        for _ in 1:2
            tail_sq = 0.0
            @inbounds for (ti, idx) in enumerate(tail_idx)
                v_i = F_R_vec[idx]
                F_tail[ti] = v_i
                tail_sq += v_i * v_i
            end
            tail_norm = sqrt(tail_sq)
            tail_norm < tol && break
            if !tail_lu_ready
                @inbounds for (cj, idx_j) in enumerate(tail_idx),
                    (ci, idx_i) in enumerate(tail_idx)

                    DF_tail[ci, cj] = ws.DF_R[idx_i, idx_j]
                end
                _, _, info = LAPACK.getrf!(DF_tail, ipiv_tail; check=false)
                info == 0 || break
                tail_lu_ready = true
            end
            LAPACK.getrs!('N', DF_tail, ipiv_tail, F_tail)
            all(isfinite, F_tail) || break
            da_norm = sqrt(sum(abs2, F_tail))
            step = da_norm > 1.0 ? 1.0 / da_norm : 1.0
            fill!(da, 0.0)
            @inbounds for (ti, idx) in enumerate(tail_idx)
                da[idx] = F_tail[ti]
            end
            copyto!(F_R_backup, F_R_vec)
            apply_newton_step!(ws.a_next, ws.a_cur, da, step, n, M_cert)
            assemble_fourier_residual!(v, ws, ws.a_next, ctx, swept_vals)
            new_tail_sq = 0.0
            @inbounds for idx in tail_idx
                v_i = F_R_vec[idx]
                new_tail_sq += v_i * v_i
            end
            if sqrt(new_tail_sq) < tail_norm
                copyto!(ws.a_cur, ws.a_next)
                df_fresh = false
            else
                copyto!(F_R_vec, F_R_backup)
                break
            end
        end
    end

    # Stage 1b: Chord-accelerated Newton in real Fourier basis.
    # Reuse the already-assembled DF_R(a_bar) for the first factorization rather than
    # re-assembling immediately after Stage 1a; refresh DF_R immediately if contraction slows.
    res_norm = sqrt(sum(abs2, F_R_vec))
    have_df = true
    lu_ready = false
    full_iters = 0
    chord_since_lu = 0
    while res_norm >= tol && full_iters < maxiter
        if !lu_ready
            if !have_df
                assemble_fourier_system!(v, ws, ws.a_cur, ctx, swept_vals; full_dft=false)
                df_fresh = true
                have_df = true
                res_norm = sqrt(sum(abs2, F_R_vec))
                res_norm < tol && break
            end
            copyto!(DF_work, ws.DF_R)
            _, _, info = LAPACK.getrf!(DF_work, ipiv; check=false)
            info == 0 || return false
            lu_ready = true
            full_iters += 1
            chord_since_lu = df_fresh ? 0 : 1
        end

        copyto!(da, F_R_vec)
        LAPACK.getrs!('N', DF_work, ipiv, da)
        all(isfinite, da) || return false
        da_norm = sqrt(sum(abs2, da))
        step = da_norm > 1.0 ? 1.0 / da_norm : 1.0

        copyto!(F_R_backup, F_R_vec)
        apply_newton_step!(ws.a_next, ws.a_cur, da, step, n, M_cert)
        assemble_fourier_residual!(v, ws, ws.a_next, ctx, swept_vals)
        new_res = sqrt(sum(abs2, F_R_vec))

        if new_res > 5.0 * res_norm + 1e-8
            if chord_since_lu > 0
                # Stale chord Jacobian caused overshoot: reject step and refresh exact DF_R
                copyto!(F_R_vec, F_R_backup)
                lu_ready = false
                have_df = false
                continue
            end
            step *= 0.5
            apply_newton_step!(ws.a_next, ws.a_cur, da, step, n, M_cert)
            assemble_fourier_residual!(v, ws, ws.a_next, ctx, swept_vals)
            new_res = sqrt(sum(abs2, F_R_vec))
        end

        copyto!(ws.a_cur, ws.a_next)
        df_fresh = false
        # Divergence guard: sum of |a_k| over k in -M_cert:M_cert
        @inbounds for j in 1:n
            s = fast_abs(ws.a_cur[1, j])
            for k in 1:M_cert
                s += 2.0 * fast_abs(ws.a_cur[k + 1, j])
            end
            s > 1e3 && return false
        end

        if new_res < tol
            res_norm = new_res
            break
        end
        if new_res < 0.25 * res_norm && chord_since_lu < 4
            chord_since_lu += 1
        else
            lu_ready = false
            have_df = false
        end
        res_norm = new_res
    end

    res_norm < max(1e-8, 100.0 * tol) || return false
    # Assemble exact full-bandwidth Fourier system at the converged orbit for rigorous bounds
    if !df_fresh
        assemble_fourier_system!(v, ws, ws.a_cur, ctx, swept_vals; full_dft=true)
    elseif K_newton < Kmax
        compute_dft_range!(ws, ctx, n, K_newton + 1, Kmax)
    end
    return true
end

function orbit_distance(a1::Matrix{ComplexF64}, a2::Matrix{ComplexF64})
    nr1, nc = size(a1)
    nr2 = size(a2, 1)
    nr_min = min(nr1, nr2)
    d = 0.0
    @inbounds for j in 1:nc
        d += fast_abs(a1[1, j] - a2[1, j])
        for k in 2:nr_min
            d += 2.0 * fast_abs(a1[k, j] - a2[k, j])
        end
        for k in (nr_min + 1):nr1
            d += 2.0 * fast_abs(a1[k, j])
        end
        for k in (nr_min + 1):nr2
            d += 2.0 * fast_abs(a2[k, j])
        end
    end
    return d
end
