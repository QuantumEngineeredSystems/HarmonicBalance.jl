function certify_branch!(
    v::ODEVerifier,
    ws::CertificationWorkspace,
    ctx::CertificationPointContext,
    free_vals::Vector{Float64},
    swept_vals::Vector{Float64};
    refine::Bool=true,
    max_shift::Float64=0.5,
    newton_tol::Float64=1e-10,
)
    n = v.n
    ω = ctx.ω
    M_cert = ctx.M_cert
    Kmax = ctx.Kmax
    N_fin = n * (2 * M_cert + 1)

    isfinite(ctx.tail_L_inv) || return (false, Inf, Inf)

    # 1. Reconstruct Fourier candidate a_bar from ansatz amplitudes
    if v.cs_direct
        @inbounds for idx in eachindex(ws.cs_buf)
            fidx = v.cs_direct_idx[idx]
            ws.cs_buf[idx] = fidx > 0 ? free_vals[fidx] : 0.0
        end
    else
        SLP.execute!(ws.cs_buf, ws.cs_interp, free_vals)
    end
    fill!(ws.a_bar, 0.0im)
    fill!(ws.kept_modes, false)
    @inbounds for j in 1:n
        lo = v.ansatz_offsets[j]
        hi = v.ansatz_offsets[j + 1] - 1
        for idx in lo:hi
            k = ctx.harm_ks[idx]
            c = ws.cs_buf[2 * idx - 1]
            s = ws.cs_buf[2 * idx]
            ak = abs(k)
            ws.kept_modes[ak + 1, j] = true
            if k == 0
                ws.a_bar[1, j] += c
            elseif k > 0
                ws.a_bar[k + 1, j] += complex(0.5 * c, -0.5 * s)
            else
                ws.a_bar[ak + 1, j] += complex(0.5 * c, 0.5 * s)
            end
        end
    end

    # 2. Assemble (and optionally refine via algebraic Fourier-Newton)
    if refine
        conv = fourier_newton_refine!(v, ws, ctx, swept_vals; tol=newton_tol)
        conv || return (false, Inf, Inf)
        kept_diff_sq = 0.0
        kept_base_sq = 0.0
        @inbounds for j in 1:n
            if ws.kept_modes[1, j]
                v0 = ws.a_bar[1, j]
                v1 = ws.a_cur[1, j]
                kept_diff_sq += abs2(v1 - v0)
                kept_base_sq += abs2(v0)
            end
            for k in 1:M_cert
                ws.kept_modes[k + 1, j] || continue
                v0 = ws.a_bar[k + 1, j]
                v1 = ws.a_cur[k + 1, j]
                kept_diff_sq += 2.0 * abs2(v1 - v0)
                kept_base_sq += 2.0 * abs2(v0)
            end
        end
        shift_kept = sqrt(kept_diff_sq) / max(sqrt(kept_base_sq), 1e-12)
        shift_kept < max_shift || return (false, Inf, Inf)
    else
        copyto!(ws.a_cur, ws.a_bar)
        assemble_fourier_system!(v, ws, ws.a_cur, ctx, swept_vals)
    end

    # 3. Invert real DF_R via zero-allocation Float64 LAPACK LU into ws.A_R
    A_R = ws.A_R
    invert_lu!(A_R, ws.DF_R, ws.ipiv) || return (false, Inf, Inf)

    has_vel = v.has_velocity_nonlinearity
    M_mat = ws.M_mat
    C_avg = ws.C_avg
    K_avg = ws.K_avg
    F_hat = ws.F_hat
    Q_x = ws.Q_x
    Q_dx = ws.Q_dx

    # Actual nonzero bandwidth of Q_x / Q_dx (all modes above max_q_nz_k are exact 0)
    max_q_nz_k = -1
    @inbounds for k in Kmax:-1:0
        found = false
        for j in 1:n, i in 1:n
            if !iszero(Q_x[k + 1, i, j]) || !iszero(Q_dx[k + 1, i, j])
                found = true
                break
            end
        end
        if found
            max_q_nz_k = k
            break
        end
    end

    # 4. Y0 = ||A F(a_cert)|| using A_R * F_R_vec directly
    AF_R = ws.mapped_vec
    mul!(AF_R, A_R, ws.F_R_vec)
    Y0_fin = 0.0
    @inbounds for i in 1:n
        Y0_fin += abs(AF_R[i])
    end
    @inbounds for k in 1:M_cert
        wk = has_vel ? max(1.0, k * ω) : 1.0
        rc = (2 * k - 1) * n
        rs = 2 * k * n
        s = 0.0
        for i in 1:n
            s += fast_hypot(AF_R[rc + i], AF_R[rs + i])
        end
        # Both +k and -k have modulus hypot(y_c, y_s) / sqrt(2), so sum is sqrt(2) * hypot
        Y0_fin += SQRT2 * wk * s
    end

    Y0_tail = 0.0
    if n == 1
        m11, c11, k11 = M_mat[1, 1], C_avg[1, 1], K_avg[1, 1]
        @inbounds for k in (M_cert + 1):Kmax
            fk = F_hat[k + 1, 1]
            iszero(fk) && continue
            kw = k * ω
            lk = complex(-(kw * kw) * m11 + k11, kw * c11)
            al = abs(lk)
            al < 1e-13 && return (false, Inf, Inf)
            wk = has_vel ? max(1.0, kw) : 1.0
            # Both +k and -k contribute equally by conjugate symmetry
            Y0_tail += 2.0 * wk * (abs(fk) / al)
        end
    else
        L_inv_mats = ws.tail_L_inv_mats
        @inbounds for k in (M_cert + 1):Kmax
            nz = false
            for i in 1:n
                nz |= !iszero(F_hat[k + 1, i])
            end
            nz || continue
            idx = k - M_cert
            s = 0.0
            for i in 1:n
                acc = 0.0im
                for j in 1:n
                    acc += L_inv_mats[i, j, idx] * F_hat[k + 1, j]
                end
                s += abs(acc)
            end
            wk = has_vel ? max(1.0, k * ω) : 1.0
            # Both +k and -k contribute equally by conjugate symmetry
            Y0_tail += 2.0 * wk * s
        end
    end
    Y0 = Y0_fin + Y0_tail

    # 5. Z1 = max(Z1_f2t, Z1_t2f + Z1_t2t)
    # By exact conjugate symmetry, col_norm(-l, j) == col_norm(+l, j), so only l >= 0 is needed.
    Z1_f2t = 0.0
    if max_q_nz_k >= 0
        if n == 1
            m11, c11, k11 = M_mat[1, 1], C_avg[1, 1], K_avg[1, 1]
            @inbounds for l in 0:M_cert
                k_pos_hi = min(Kmax, l + max_q_nz_k)
                k_neg_lo = max(-Kmax, l - max_q_nz_k)
                (k_pos_hi <= M_cert && k_neg_lo >= -M_cert) && continue
                col_norm = 0.0
                wl = has_vel ? max(1.0, l * ω) : 1.0
                lw = l * ω
                # Positive tail: k in (M_cert+1):k_pos_hi, dk = k - l > 0
                for k in (M_cert + 1):k_pos_hi
                    dk = k - l
                    c = Q_x[dk + 1, 1, 1] + (im * lw) * Q_dx[dk + 1, 1, 1]
                    iszero(c) && continue
                    kw = k * ω
                    lk = complex(-(kw * kw) * m11 + k11, kw * c11)
                    wk = has_vel ? max(1.0, kw) : 1.0
                    col_norm += wk * (abs(c) / abs(lk)) / wl
                end
                # Negative tail: kp = -k in (M_cert+1):(-k_neg_lo), dk = -(kp + l) < 0
                for kp in (M_cert + 1):(-k_neg_lo)
                    adk = kp + l
                    c = conj(Q_x[adk + 1, 1, 1]) + (im * lw) * conj(Q_dx[adk + 1, 1, 1])
                    iszero(c) && continue
                    kw = kp * ω
                    lk = complex(-(kw * kw) * m11 + k11, -kw * c11)
                    wk = has_vel ? max(1.0, kw) : 1.0
                    col_norm += wk * (abs(c) / abs(lk)) / wl
                end
                col_norm > Z1_f2t && (Z1_f2t = col_norm)
            end
        else
            L_inv_mats = ws.tail_L_inv_mats
            rhs_n = ws.rhs_n
            @inbounds for l in 0:M_cert
                k_pos_hi = min(Kmax, l + max_q_nz_k)
                k_neg_lo = max(-Kmax, l - max_q_nz_k)
                (k_pos_hi <= M_cert && k_neg_lo >= -M_cert) && continue
                wl = has_vel ? max(1.0, l * ω) : 1.0
                inv_wl = 1.0 / wl
                lw = l * ω
                for j in 1:n
                    col_norm = 0.0
                    # Positive tail: k in (M_cert+1):k_pos_hi
                    for k in (M_cert + 1):k_pos_hi
                        dk = k - l
                        nz = false
                        for ii in 1:n
                            val = Q_x[dk + 1, ii, j] + (im * lw) * Q_dx[dk + 1, ii, j]
                            rhs_n[ii] = val
                            nz |= !iszero(val)
                        end
                        nz || continue
                        idx = k - M_cert
                        s = 0.0
                        for ii in 1:n
                            acc = 0.0im
                            for jj in 1:n
                                acc += L_inv_mats[ii, jj, idx] * rhs_n[jj]
                            end
                            s += abs(acc)
                        end
                        wk = has_vel ? max(1.0, k * ω) : 1.0
                        col_norm += wk * s * inv_wl
                    end
                    # Negative tail: kp = -k, |L(-kp)^{-1} v| == |L(kp)^{-1} conj(v)|
                    for kp in (M_cert + 1):(-k_neg_lo)
                        adk = kp + l
                        nz = false
                        for ii in 1:n
                            val = Q_x[adk + 1, ii, j] - (im * lw) * Q_dx[adk + 1, ii, j]
                            rhs_n[ii] = val
                            nz |= !iszero(val)
                        end
                        nz || continue
                        idx = kp - M_cert
                        s = 0.0
                        for ii in 1:n
                            acc = 0.0im
                            for jj in 1:n
                                acc += L_inv_mats[ii, jj, idx] * rhs_n[jj]
                            end
                            s += abs(acc)
                        end
                        wk = has_vel ? max(1.0, kp * ω) : 1.0
                        col_norm += wk * s * inv_wl
                    end
                    col_norm > Z1_f2t && (Z1_f2t = col_norm)
                end
            end
        end
    end

    # Z1_t2f: by conjugate symmetry only l in (M_cert+1):min(M_cert+Kmax, M_cert+max_q_nz_k).
    # Pack active columns in real unitary basis U^* v = u_re + i u_im and run one real dgemm!
    Z1_t2f = 0.0
    if max_q_nz_k >= 0
        l_hi = min(M_cert + Kmax, M_cert + max_q_nz_k)
        max_active = (l_hi - M_cert) * n
        if max_active > 0
            U_t2f = ws.U_t2f
            t2f_wl = ws.t2f_wl
            ncol = 0
            @inbounds for l in (M_cert + 1):l_hi
                wl = has_vel ? max(1.0, l * ω) : 1.0
                lw = l * ω
                for j in 1:n
                    c_re = 2 * ncol + 1
                    c_im = c_re + 1
                    for r in 1:N_fin
                        U_t2f[r, c_re] = 0.0
                        U_t2f[r, c_im] = 0.0
                    end
                    has_nz = false
                    # Mode k = 0: dk = -l (adk = l)
                    if l <= max_q_nz_k
                        for i in 1:n
                            qx = Q_x[l + 1, i, j]
                            qdx = Q_dx[l + 1, i, j]
                            if !iszero(qx) || !iszero(qdx)
                                # v0 = conj(qx) + i*lw*conj(qdx)
                                U_t2f[i, c_re] = real(qx) + lw * imag(qdx)
                                U_t2f[i, c_im] = -imag(qx) + lw * real(qdx)
                                has_nz = true
                            end
                        end
                    end
                    # Modes k = 1:M_cert: +k has adk_p = l - k; -k has adk_m = l + k
                    for k in 1:M_cert
                        adk_p = l - k
                        adk_m = l + k
                        has_p = adk_p <= max_q_nz_k
                        has_m = adk_m <= max_q_nz_k
                        (has_p || has_m) || continue
                        rc = (2 * k - 1) * n
                        rs = 2 * k * n
                        for i in 1:n
                            if has_p
                                qxp = Q_x[adk_p + 1, i, j]
                                qdxp = Q_dx[adk_p + 1, i, j]
                                vpr = real(qxp) + lw * imag(qdxp)
                                vpi = -imag(qxp) + lw * real(qdxp)
                            else
                                vpr = 0.0
                                vpi = 0.0
                            end
                            if has_m
                                qxm = Q_x[adk_m + 1, i, j]
                                qdxm = Q_dx[adk_m + 1, i, j]
                                vmr = real(qxm) + lw * imag(qdxm)
                                vmi = -imag(qxm) + lw * real(qdxm)
                            else
                                vmr = 0.0
                                vmi = 0.0
                            end
                            if vpr != 0.0 || vpi != 0.0 || vmr != 0.0 || vmi != 0.0
                                has_nz = true
                                U_t2f[rc + i, c_re] = (vpr + vmr) * INV_SQRT2
                                U_t2f[rc + i, c_im] = (vpi + vmi) * INV_SQRT2
                                U_t2f[rs + i, c_re] = (vpi - vmi) * INV_SQRT2
                                U_t2f[rs + i, c_im] = (vmr - vpr) * INV_SQRT2
                            end
                        end
                    end
                    if has_nz
                        ncol += 1
                        t2f_wl[ncol] = wl
                    end
                end
            end
            if ncol > 0
                W_t2f = ws.W_t2f
                mul!(view(W_t2f, :, 1:(2 * ncol)), A_R, view(U_t2f, :, 1:(2 * ncol)))
                @inbounds for c in 1:ncol
                    c_re = 2 * c - 1
                    c_im = c_re + 1
                    s = 0.0
                    for i in 1:n
                        s += fast_hypot(W_t2f[i, c_re], W_t2f[i, c_im])
                    end
                    for k in 1:M_cert
                        wk = has_vel ? max(1.0, k * ω) : 1.0
                        rc = (2 * k - 1) * n
                        rs = 2 * k * n
                        sk = 0.0
                        for i in 1:n
                            wcr = W_t2f[rc + i, c_re]
                            wci = W_t2f[rc + i, c_im]
                            wsr = W_t2f[rs + i, c_re]
                            wsi = W_t2f[rs + i, c_im]
                            sk +=
                                fast_hypot(wcr - wsi, wci + wsr) +
                                fast_hypot(wcr + wsi, wci - wsr)
                        end
                        s += wk * INV_SQRT2 * sk
                    end
                    val = s / t2f_wl[c]
                    val > Z1_t2f && (Z1_t2f = val)
                end
            end
        end
    end

    Q_norm = 0.0
    if max_q_nz_k >= 0
        @inbounds for j in 1:n
            s = 0.0
            for i in 1:n
                s += fast_abs(Q_x[1, i, j])
                for k in 1:max_q_nz_k
                    s += 2.0 * fast_abs(Q_x[k + 1, i, j])
                end
                if has_vel
                    s += fast_abs(Q_dx[1, i, j])
                    for k in 1:max_q_nz_k
                        s += 2.0 * fast_abs(Q_dx[k + 1, i, j])
                    end
                else
                    # Check if Q_dx has any nonzero entry
                    if !iszero(Q_dx[1, i, j])
                        return (false, Inf, Inf)
                    end
                    for k in 1:max_q_nz_k
                        iszero(Q_dx[k + 1, i, j]) || return (false, Inf, Inf)
                    end
                end
            end
            s > Q_norm && (Q_norm = s)
        end
    end
    Z1_t2t = ctx.tail_L_inv * Q_norm
    Z1 = max(Z1_f2t, Z1_t2f + Z1_t2t)

    # 6. ||A|| in weighted l^1 -> unweighted l^1, directly from real A_R for l in 0:M_cert
    A_M_norm = 0.0
    # Columns l = 0
    @inbounds for j in 1:n
        s = 0.0
        for i in 1:n
            s += abs(A_R[i, j])
        end
        for k in 1:M_cert
            wk = has_vel ? max(1.0, k * ω) : 1.0
            rc = (2 * k - 1) * n
            rs = 2 * k * n
            sk = 0.0
            for i in 1:n
                sk += fast_hypot(A_R[rc + i, j], A_R[rs + i, j])
            end
            s += SQRT2 * wk * sk
        end
        s > A_M_norm && (A_M_norm = s)
    end
    # Columns l = 1:M_cert (by conjugate symmetry, col(-l, j) has identical norm to col(+l, j))
    @inbounds for l in 1:M_cert
        cc = (2 * l - 1) * n
        cs = 2 * l * n
        for j in 1:n
            col_c = cc + j
            col_s = cs + j
            s = 0.0
            for i in 1:n
                s += fast_hypot(A_R[i, col_c], A_R[i, col_s])
            end
            s *= INV_SQRT2
            for k in 1:M_cert
                wk = has_vel ? max(1.0, k * ω) : 1.0
                rc = (2 * k - 1) * n
                rs = 2 * k * n
                sk = 0.0
                for i in 1:n
                    acc_c = A_R[rc + i, col_c]
                    acs_c = A_R[rs + i, col_c]
                    acc_s = A_R[rc + i, col_s]
                    acs_s = A_R[rs + i, col_s]
                    sk +=
                        fast_hypot(acc_c + acs_s, acs_c - acc_s) +
                        fast_hypot(acc_c - acs_s, acs_c + acc_s)
                end
                s += 0.5 * wk * sk
            end
            s > A_M_norm && (A_M_norm = s)
        end
    end
    A_norm = max(A_M_norm, ctx.tail_L_inv)

    # 7. ||a_cert||_X and radii polynomial
    a_norm = 0.0
    @inbounds for j in 1:n
        a_norm += fast_abs(ws.a_cur[1, j])
        for k in 1:M_cert
            wk = has_vel ? max(1.0, k * ω) : 1.0
            a_norm += 2.0 * wk * fast_abs(ws.a_cur[k + 1, j])
        end
    end

    ok, r_ref = solve_radii_polynomial(Y0, Z1, A_norm, a_norm, ctx.deg_coeffs)
    ok || return (false, Inf, Inf)

    refine_dist = orbit_distance(ws.a_cur, ws.a_bar)
    return (true, refine_dist + r_ref, refine_dist)
end

struct UnavailableVerifier end

function try_build_ode_verifier(res::Result)
    (isempty(res.solutions) || branch_count(res) == 0) && return UnavailableVerifier()
    eom = source(res)
    eom isa HarmonicEquation{DifferentialEquation} || return UnavailableVerifier()
    # Krylov-Bogoliubov averaged equations use Lie-transformed coordinates, not raw Fourier modes
    (hasproperty(eom, :last_order) && !isempty(eom.last_order)) &&
        return UnavailableVerifier()
    any(hv -> hv.kind == LimitCycleFrequency, eom.variables) && return UnavailableVerifier()
    diff_eq = source(eom)
    isempty(QuestBase.complex_variables(diff_eq)) || return UnavailableVerifier()
    try
        return build_ode_verifier(res)
    catch e
        e isa ArgumentError && return UnavailableVerifier()
        rethrow()
    end
end

struct NoRadiiStorage end

@inline record_radius!(::NoRadiiStorage, ::Int, ::Float64) = nothing
@inline function record_radius!(rad_idx::Vector{Float64}, b::Int, val::Float64)
    rad_idx[b] = val
    return nothing
end

function record_certified_orbit!(
    certified_orbits::Vector{Tuple{Int,Matrix{ComplexF64},Float64,Float64}},
    ver_idx::BitVector,
    rad_idx::R,
    b::Int,
    a_cur::Matrix{ComplexF64},
    r::Float64,
    ref_dist::Float64,
) where {R}
    ball_r = max(0.0, r - ref_dist)
    dup = 0
    for ci in eachindex(certified_orbits)
        tol = max(1e-4, ball_r + certified_orbits[ci][4])
        if orbit_distance(certified_orbits[ci][2], a_cur) < tol
            dup = ci
            break
        end
    end
    if dup == 0
        push!(certified_orbits, (b, copy(a_cur), ref_dist, ball_r))
        ver_idx[b] = true
        record_radius!(rad_idx, b, r)
    elseif ref_dist + ball_r < certified_orbits[dup][3] + certified_orbits[dup][4]
        old_b = certified_orbits[dup][1]
        ver_idx[old_b] = false
        record_radius!(rad_idx, old_b, Inf)
        certified_orbits[dup] = (b, copy(a_cur), ref_dist, ball_r)
        ver_idx[b] = true
        record_radius!(rad_idx, b, r)
    else
        ver_idx[b] = false
        record_radius!(rad_idx, b, Inf)
    end
    return nothing
end

@inline function orbit_l1_norm(a::Matrix{ComplexF64})
    nr, nc = size(a)
    s = 0.0
    @inbounds for j in 1:nc
        s += fast_abs(a[1, j])
        for k in 2:nr
            s += 2.0 * fast_abs(a[k, j])
        end
    end
    return s
end

function filter_harmonic_balance_physical_chunk!(
    verifier::ODEVerifier,
    solutions::Store,
    phys_class::Array{BitVector,D},
    pars::Vector{Vector{P}},
    n_vars::Int,
    n_pars::Int,
    start_idx::Int,
    stride::Int,
    n_pts::Int,
) where {D,Store<:AbstractArray,P}
    cart = CartesianIndices(solutions)
    ws_fast = CertificationWorkspace(verifier)
    ws_ref = CertificationWorkspace(verifier)
    swept_vals = Vector{Float64}(undef, n_pars)
    free_vals = Vector{Float64}(undef, n_vars + n_pars)
    point_verified = BitVector()
    certified_orbits = Tuple{Int,Matrix{ComplexF64},Float64,Float64}[]
    pending = Int[]
    pending_full = Int[]

    for lin in start_idx:stride:n_pts
        idx = cart[lin]
        phys_idx = phys_class[lin]
        any(phys_idx) || continue
        @inbounds for i in 1:n_pars
            swept_vals[i] = Float64(real(pars[i][idx[i]]))
            free_vals[n_vars + i] = swept_vals[i]
        end

        # Tier 0: fast unrefined certification at low truncation order M_fast.
        # Avoids Newton iterations and large DFT grids for well-resolved branches.
        ctx_fast = try
            prepare_certification_point_context(verifier, ws_fast, swept_vals, 3, false)
        catch e
            e isa ArgumentError && continue
            rethrow()
        end

        M0 = 0
        @inbounds for k in ctx_fast.harm_ks
            ak = abs(k)
            ak > M0 && (M0 = ak)
        end
        M_full = min(25, max(3 * M0, ceil(Int, 8.0 / ctx_fast.ω), 11))
        M_t1 = min(M_full, max(3 * M0, 3))
        M_t2 = min(M_full, max(5 * M0, 5))

        empty!(certified_orbits)
        empty!(pending)
        sols_idx = solutions[lin]
        n_b = length(sols_idx)
        resize!(point_verified, n_b)
        fill!(point_verified, false)

        for b in 1:n_b
            phys_idx[b] || continue
            sol_b = sols_idx[b]
            @inbounds for j in 1:n_vars
                free_vals[j] = Float64(real(sol_b[j]))
            end
            ok, r, ref_dist = certify_branch!(
                verifier, ws_fast, ctx_fast, free_vals, swept_vals; refine=false
            )
            if ok && r < 0.25 * max(orbit_l1_norm(ws_fast.a_bar), 1e-6)
                record_certified_orbit!(
                    certified_orbits,
                    point_verified,
                    NoRadiiStorage(),
                    b,
                    ws_fast.a_cur,
                    r,
                    ref_dist,
                )
            else
                push!(pending, b)
            end
        end

        # Progressive Fourier-Newton refinement tiers: only escalate branches that fail lower M.
        if !isempty(pending)
            prev_M = 0
            for (tier_M, newton_tol) in ((M_t1, 1e-5), (M_t2, 1e-6), (M_full, 1e-10))
                isempty(pending) && break
                tier_M == prev_M && continue
                prev_M = tier_M
                ctx_tier = upgrade_certification_point_context(
                    verifier, ws_ref, ws_fast, ctx_fast, swept_vals, tier_M, true
                )
                empty!(pending_full)
                for b in pending
                    sol_b = sols_idx[b]
                    @inbounds for j in 1:n_vars
                        free_vals[j] = Float64(real(sol_b[j]))
                    end
                    ok, r, ref_dist = certify_branch!(
                        verifier,
                        ws_ref,
                        ctx_tier,
                        free_vals,
                        swept_vals;
                        refine=true,
                        newton_tol,
                    )
                    if ok
                        record_certified_orbit!(
                            certified_orbits,
                            point_verified,
                            NoRadiiStorage(),
                            b,
                            ws_ref.a_cur,
                            r,
                            ref_dist,
                        )
                    else
                        push!(pending_full, b)
                    end
                end
                pending, pending_full = pending_full, pending
            end
        end

        phys_idx .&= point_verified
    end
    return nothing
end

filter_harmonic_balance_physical!(::Result, ::UnavailableVerifier) = nothing

function filter_harmonic_balance_physical!(res::Result, verifier::ODEVerifier)
    pars = collect(values(res.swept_parameters))
    n_vars = length(get_variables(res))
    n_pars = length(pars)
    phys_class = res.classes["physical"]
    sols = res.solutions

    n_pts = length(sols)
    nt = min(Threads.nthreads(), n_pts)
    if nt <= 1
        filter_harmonic_balance_physical_chunk!(
            verifier, sols, phys_class, pars, n_vars, n_pars, 1, 1, n_pts
        )
    else
        prev_blas = BLAS.get_num_threads()
        BLAS.set_num_threads(1)
        try
            Threads.@threads for tid in 1:nt
                filter_harmonic_balance_physical_chunk!(
                    verifier, sols, phys_class, pars, n_vars, n_pars, tid, nt, n_pts
                )
            end
        finally
            BLAS.set_num_threads(prev_blas)
        end
    end
    return nothing
end

function filter_harmonic_balance_physical!(res::Result)
    return filter_harmonic_balance_physical!(res, try_build_ode_verifier(res))
end

function certify_solutions_chunk!(
    verifier::ODEVerifier,
    solutions::Store,
    verified::Array{BitVector,D},
    radii::Array{Vector{Float64},D},
    pars::Vector{Vector{P}},
    n_vars::Int,
    n_pars::Int,
    max_harmonic::Int,
    refine::Bool,
    im_tol::Float64,
    lo::Int,
    hi::Int,
) where {D,Store<:AbstractArray,P}
    cart = CartesianIndices(solutions)
    ws = CertificationWorkspace(verifier)
    swept_vals = Vector{Float64}(undef, n_pars)
    free_vals = Vector{Float64}(undef, n_vars + n_pars)
    certified_orbits = Tuple{Int,Matrix{ComplexF64},Float64,Float64}[]

    for lin in lo:hi
        idx = cart[lin]
        sols_idx = solutions[lin]
        ver_idx = verified[lin]
        rad_idx = radii[lin]
        n_b = length(sols_idx)

        has_physical = false
        for b in 1:n_b
            if is_physical_solution(sols_idx[b]; im_tol)
                has_physical = true
                break
            end
        end
        if !has_physical
            fill!(ver_idx, false)
            fill!(rad_idx, NaN)
            continue
        end

        @inbounds for i in 1:n_pars
            swept_vals[i] = Float64(real(pars[i][idx[i]]))
            free_vals[n_vars + i] = swept_vals[i]
        end

        ctx = prepare_certification_point_context(
            verifier, ws, swept_vals, max_harmonic, refine
        )
        empty!(certified_orbits)

        for b in 1:n_b
            sol = sols_idx[b]
            if !is_physical_solution(sol; im_tol)
                ver_idx[b] = false
                rad_idx[b] = NaN
                continue
            end
            @inbounds for j in 1:n_vars
                free_vals[j] = Float64(real(sol[j]))
            end
            ok, r, ref_dist = certify_branch!(
                verifier, ws, ctx, free_vals, swept_vals; refine
            )
            if ok
                record_certified_orbit!(
                    certified_orbits, ver_idx, rad_idx, b, ws.a_cur, r, ref_dist
                )
            else
                ver_idx[b] = false
                rad_idx[b] = Inf
            end
        end
    end
    return nothing
end

function certify_single_point_parallel!(
    verifier::ODEVerifier,
    sols_idx,
    ver_idx::BitVector,
    rad_idx::Vector{Float64},
    swept_vals::Vector{Float64},
    n_vars::Int,
    n_pars::Int,
    max_harmonic::Int,
    refine::Bool,
    im_tol::Float64,
    nt::Int,
)
    n_b = length(sols_idx)
    phys_bs = Int[]
    for b in 1:n_b
        if is_physical_solution(sols_idx[b]; im_tol)
            push!(phys_bs, b)
        else
            ver_idx[b] = false
            rad_idx[b] = NaN
        end
    end
    isempty(phys_bs) && return nothing

    n_phys = length(phys_bs)
    oks = fill(false, n_phys)
    rads = fill(Inf, n_phys)
    dists = fill(Inf, n_phys)
    a_curs = Vector{Matrix{ComplexF64}}(undef, n_phys)

    run_chunks!(n_phys; nt, single_thread_blas=true) do lo, hi
        ws = CertificationWorkspace(verifier)
        ctx = prepare_certification_point_context(
            verifier, ws, swept_vals, max_harmonic, refine
        )
        free_vals = Vector{Float64}(undef, n_vars + n_pars)
        @inbounds for i in 1:n_pars
            free_vals[n_vars + i] = swept_vals[i]
        end
        for k in lo:hi
            b = phys_bs[k]
            sol = sols_idx[b]
            @inbounds for j in 1:n_vars
                free_vals[j] = Float64(real(sol[j]))
            end
            ok, r, ref_dist = certify_branch!(
                verifier, ws, ctx, free_vals, swept_vals; refine
            )
            oks[k] = ok
            rads[k] = r
            dists[k] = ref_dist
            if ok
                a_curs[k] = copy(ws.a_cur)
            end
        end
    end

    certified_orbits = Tuple{Int,Matrix{ComplexF64},Float64,Float64}[]
    for k in 1:n_phys
        b = phys_bs[k]
        if oks[k]
            record_certified_orbit!(
                certified_orbits, ver_idx, rad_idx, b, a_curs[k], rads[k], dists[k]
            )
        else
            ver_idx[b] = false
            rad_idx[b] = Inf
        end
    end
    return nothing
end

"""
$(TYPEDSIGNATURES)

Certify which physical steady states in `res` correspond to genuine periodic orbits of the
underlying `DifferentialEquation` using `method` (default [`RadiiPolynomial()`](@ref)).

Stores the resulting boolean classification under `res.classes["verified"]` and returns an
array of rigorous ``L^\\infty`` error bounds (in the same shape as `res.solutions`): if a
solution is certified with radius `r`, there exists a unique exact periodic orbit
``x^*(t)`` of the original ODE satisfying ``\\|x^* - \\bar{x}\\|_\\infty \\le r``.
Uncertified physical solutions receive `Inf`, and non-physical solutions receive `NaN`.
"""
function certify_solutions!(res::Result, method::RadiiPolynomial=RadiiPolynomial())
    verifier = build_ode_verifier(res)
    pars = collect(values(res.swept_parameters))
    n_vars = length(get_variables(res))
    n_pars = length(pars)
    im_tol::Float64 = isnan(method.im_tol) ? res.im_tol : method.im_tol
    max_harmonic = method.max_harmonic
    refine = method.refine

    verified = similar_slot_array(BitVector, res)
    radii = [fill(NaN, length(pt)) for pt in res.solutions]
    sols = res.solutions

    nt = Threads.nthreads()
    if nt > 1 && length(sols) < nt && sum(length, sols; init=0) >= 2 * nt
        cart = CartesianIndices(sols)
        swept_vals = Vector{Float64}(undef, n_pars)
        for lin in eachindex(sols)
            idx = cart[lin]
            @inbounds for i in 1:n_pars
                swept_vals[i] = Float64(real(pars[i][idx[i]]))
            end
            certify_single_point_parallel!(
                verifier,
                sols[lin],
                verified[lin],
                radii[lin],
                swept_vals,
                n_vars,
                n_pars,
                max_harmonic,
                refine,
                im_tol,
                min(nt, max(1, length(sols[lin]))),
            )
        end
    else
        run_chunks!(length(sols); single_thread_blas=true) do lo, hi
            return certify_solutions_chunk!(
                verifier,
                sols,
                verified,
                radii,
                pars,
                n_vars,
                n_pars,
                max_harmonic,
                refine,
                im_tol,
                lo,
                hi,
            )
        end
    end

    res.classes["verified"] = verified
    return radii
end
