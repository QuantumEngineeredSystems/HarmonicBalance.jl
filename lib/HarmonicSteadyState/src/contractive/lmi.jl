# Tier A algebraic monotone-cone bath LMI certification for `ContractiveReduction`:
# Sinkhorn balancing, reorthogonalized Lanczos (`nU > 80`), outward-rounded Rump Cholesky
# (reusing `verify_rump_cholesky_spd!` with zero `M_iv` allocation), and greedy active-set growth.

struct LMICertificate
    certified::Bool
    A::Vector{Int}
    U::Vector{Int}
    w_U::Vector{Float64}
    μ_cert::Float64
end

uncertified_lmi() = LMICertificate(false, Int[], Int[], Float64[], -1.0)

@inline function site_weight_diagonal(site::SiteSpec, ws::Float64)
    d = length(site.var_indices)
    return site.kind == SiteNonlinearKind.DC_H01 ? Float64[2.0 * ws, ws, ws] : fill(ws, d)
end

@inline function site_rotation_matrix(
    ::Type{T}, site::SiteSpec, φ::Float64
)::Matrix{T} where {T}
    d = length(site.var_indices)
    d == 1 && return fill(one(T), 1, 1)
    c = T === Float64 ? cos(φ) : cos(IntervalF64(φ))
    s = T === Float64 ? sin(φ) : sin(IntervalF64(φ))
    if d == 2
        return T[c s; -s c]
    end
    s_dc = site.α_cub >= 0.0 ? one(T) : -one(T)
    z = zero(T)
    return T[s_dc z z; z c s; z -s c]
end

function project_cone_angle(site::SiteSpec, φ::Float64)::Float64
    (site.kind == SiteNonlinearKind.LINEAR || site.kind == SiteNonlinearKind.GENERAL) &&
        return φ
    max_d = max(0.0, acos(clamp(site.cone_cos_min, -1.0, 1.0)) - 1e-9)
    d = mod(φ - site.cone_center + Float64(π), 2.0 * Float64(π)) - Float64(π)
    return site.cone_center + clamp(d, -max_d, max_d)
end

function site_nonlinear_shift(::Type{Float64}, site::SiteSpec, φ::Float64)::Float64
    if site.kind == SiteNonlinearKind.QUINTIC_CQ && site.β3 * site.β5 < 0.0
        c = cos(φ - site.cone_center)
        c <= 2.0 / 3.0 + 1e-9 && return Inf
        return nextfloat(
            site.β3^2 * (2.0 * c + 1.0)^2 / (4.0 * abs(site.β5) * (3.0 * c - 2.0))
        )
    elseif site.kind == SiteNonlinearKind.DC_H01 && site.β_quad != 0.0
        return nextfloat(site.β_quad^2 / (3.0 * abs(site.α_cub)))
    end
    return 0.0
end

function site_nonlinear_shift(::Type{IntervalF64}, site::SiteSpec, φ::Float64)::IntervalF64
    if site.kind == SiteNonlinearKind.QUINTIC_CQ && site.β3 * site.β5 < 0.0
        c_iv = cos(IntervalF64(φ) - IntervalF64(site.cone_center))
        c_iv.lo <= 2.0 / 3.0 && return IntervalF64(Inf, Inf)
        num = sqr(IntervalF64(site.β3)) * sqr(2.0 * c_iv + 1.0)
        den = (4.0 * IntervalF64(abs(site.β5))) * (3.0 * c_iv - 2.0)
        return num / den
    elseif site.kind == SiteNonlinearKind.DC_H01 && site.β_quad != 0.0
        return sqr(IntervalF64(site.β_quad)) / (3.0 * IntervalF64(abs(site.α_cub)))
    end
    return IntervalF64(0.0)
end

function optimize_site_angle_and_margin(site::SiteSpec)::Tuple{Float64,Float64}
    d = length(site.var_indices)
    L = site.L_self
    d == 1 && return 0.0, L[1, 1]
    if d == 2
        δ = 0.5 * (L[1, 1] + L[2, 2])
        Γ = 0.5 * (L[2, 1] - L[1, 2])
        λ_abs = hypot(0.5 * (L[1, 1] - L[2, 2]), 0.5 * (L[1, 2] + L[2, 1]))
        φ0 = project_cone_angle(site, atan(Γ, δ))
        if site.kind == SiteNonlinearKind.QUINTIC_CQ && site.β3 * site.β5 < 0.0
            best_φ, best_m = site.cone_center, -Inf
            max_d = acos(site.cone_cos_min)
            for k in -16:16
                φ = site.cone_center + (k / 16.0) * max_d
                m = δ * cos(φ) + Γ * sin(φ) - λ_abs - site_nonlinear_shift(Float64, site, φ)
                m > best_m && ((best_m, best_φ) = (m, φ))
            end
            return best_φ, best_m
        end
        return φ0,
        δ * cos(φ0) + Γ * sin(φ0) - λ_abs - site_nonlinear_shift(Float64, site, φ0)
    end
    δ = 0.5 * (L[2, 2] + L[3, 3])
    Γ = 0.5 * (L[3, 2] - L[2, 3])
    φ0 = project_cone_angle(site, atan(Γ, δ))
    wd = site_weight_diagonal(site, 1.0)
    WR = LinearAlgebra.Diagonal(wd) * site_rotation_matrix(Float64, site, φ0)
    S = 0.5 * (WR * L + transpose(L) * transpose(WR))
    Dinv = LinearAlgebra.Diagonal(1.0 ./ sqrt.(wd))
    return φ0,
    LinearAlgebra.eigmin(LinearAlgebra.Symmetric(Dinv * S * Dinv)) -
    site_nonlinear_shift(Float64, site, φ0)
end

function bath_index_layout(net::ContractiveNetwork, U::Vector{Int})
    mU = length(U)
    u_off = Vector{Int}(undef, mU)
    u_dim = Vector{Int}(undef, mU)
    u_map = Dict{Int,Int}()
    nU = 0
    for (iu, s) in enumerate(U)
        u_off[iu] = nU
        d = net.site_dim[s]
        u_dim[iu] = d
        u_map[s] = iu
        nU += d
    end
    return u_off, u_dim, u_map, nU
end

struct WeightedBathOperator
    u_off::Vector{Int}
    u_dim::Vector{Int}
    self_blocks::Vector{Matrix{Float64}}
    edge_src::Vector{Int}
    edge_dst::Vector{Int}
    edge_blocks::Vector{Matrix{Float64}}
    inv_sqrt_w::Vector{Float64}
    z_buf::Vector{Float64}
end

function build_weighted_bath_operator(
    net::ContractiveNetwork,
    U::Vector{Int},
    u_off::Vector{Int},
    u_dim::Vector{Int},
    u_map::Dict{Int,Int},
    inv_sqrt_w::Vector{Float64},
    nU::Int,
)
    mU = length(U)
    self_blocks = [Matrix{Float64}(undef, u_dim[iu], u_dim[iu]) for iu in 1:mU]
    edge_src = Int[]
    edge_dst = Int[]
    edge_raw = Matrix{Float64}[]
    edge_blocks = Matrix{Float64}[]
    for (iu, s) in enumerate(U)
        d1 = u_dim[iu]
        for (s2, L_off) in net.off_blocks[s]
            ju = get(u_map, s2, 0)
            ju == 0 && continue
            push!(edge_src, iu)
            push!(edge_dst, ju)
            push!(edge_raw, L_off)
            push!(edge_blocks, Matrix{Float64}(undef, d1, u_dim[ju]))
        end
    end
    op = WeightedBathOperator(
        u_off,
        u_dim,
        self_blocks,
        edge_src,
        edge_dst,
        edge_blocks,
        inv_sqrt_w,
        Vector{Float64}(undef, nU),
    )
    return op, edge_raw
end

function update_weighted_bath_operator!(
    op::WeightedBathOperator,
    net::ContractiveNetwork,
    U::Vector{Int},
    edge_raw::Vector{Matrix{Float64}},
    w_U::Vector{Float64},
    φ_U::Vector{Float64},
)
    mU = length(U)
    wr_list = Vector{Matrix{Float64}}(undef, mU)
    for (iu, s) in enumerate(U)
        st = net.sites[s]
        d = op.u_dim[iu]
        wd = site_weight_diagonal(st, w_U[iu])
        WR = LinearAlgebra.Diagonal(wd) * site_rotation_matrix(Float64, st, φ_U[iu])
        wr_list[iu] = WR
        shift = site_nonlinear_shift(Float64, st, φ_U[iu])
        B_self = WR * st.L_self
        S_self = op.self_blocks[iu]
        @inbounds for c in 1:d, r in 1:d
            S_self[r, c] = 0.5 * (B_self[r, c] + B_self[c, r])
        end
        @inbounds for r in 1:d
            S_self[r, r] -= shift * wd[r]
        end
    end
    for e in eachindex(edge_raw)
        mul!(op.edge_blocks[e], wr_list[op.edge_src[e]], edge_raw[e], 0.5, 0.0)
    end
    return op
end

# O(nnz) zero-allocation matrix-free application `y = W^{-1/2} S_UU W^{-1/2} x`
# (used by Lanczos for `nU > 80`).
function apply_weighted_symmetric!(
    y::Vector{Float64}, x::AbstractVector{Float64}, op::WeightedBathOperator
)
    nU = length(x)
    inv_sqrt_w = op.inv_sqrt_w
    z_buf = op.z_buf
    @inbounds for i in 1:nU
        z_buf[i] = inv_sqrt_w[i] * x[i]
        y[i] = 0.0
    end
    u_off = op.u_off
    u_dim = op.u_dim
    self_blocks = op.self_blocks
    @inbounds for iu in eachindex(self_blocks)
        d, o = u_dim[iu], u_off[iu]
        S_self = self_blocks[iu]
        for c in 1:d
            zc = z_buf[o + c]
            for r in 1:d
                y[o + r] += S_self[r, c] * zc
            end
        end
    end
    edge_src = op.edge_src
    edge_dst = op.edge_dst
    edge_blocks = op.edge_blocks
    @inbounds for e in eachindex(edge_blocks)
        iu = edge_src[e]
        ju = edge_dst[e]
        d1, o1 = u_dim[iu], u_off[iu]
        d2, o2 = u_dim[ju], u_off[ju]
        B_off = edge_blocks[e]
        for c in 1:d2
            z2 = z_buf[o2 + c]
            acc = 0.0
            for r in 1:d1
                v = B_off[r, c]
                y[o1 + r] += v * z2
                acc += v * z_buf[o1 + r]
            end
            y[o2 + c] += acc
        end
    end
    @inbounds for i in 1:nU
        y[i] *= inv_sqrt_w[i]
    end
    return y
end

function assemble_weighted_symmetric!(
    S::Matrix{Float64},
    net::ContractiveNetwork,
    U::Vector{Int},
    u_off::Vector{Int},
    u_dim::Vector{Int},
    u_map::Dict{Int,Int},
    w_U::Vector{Float64},
    φ_U::Vector{Float64},
)
    fill!(S, 0.0)
    for (iu, s) in enumerate(U)
        st = net.sites[s]
        d, o = u_dim[iu], u_off[iu]
        wd = site_weight_diagonal(st, w_U[iu])
        WR = LinearAlgebra.Diagonal(wd) * site_rotation_matrix(Float64, st, φ_U[iu])
        shift = site_nonlinear_shift(Float64, st, φ_U[iu])
        B_self = WR * st.L_self
        @inbounds for c in 1:d, r in 1:d
            S[o + r, o + c] += 0.5 * (B_self[r, c] + B_self[c, r])
        end
        @inbounds for r in 1:d
            S[o + r, o + r] -= shift * wd[r]
        end
        for (s2, L_off) in net.off_blocks[s]
            ju = get(u_map, s2, 0)
            ju == 0 && continue
            d2, o2 = u_dim[ju], u_off[ju]
            B_off = 0.5 * (WR * L_off)
            @inbounds for c in 1:d2, r in 1:d
                v = B_off[r, c]
                S[o + r, o2 + c] += v
                S[o2 + c, o + r] += v
            end
        end
    end
    return S
end

# Compact reorthogonalized Lanczos for smallest eigenpair of `nU > 80` baths.
function lanczos_min_eigenvalue(
    matvec!, n::Int, seed::UInt32; m_steps::Int=18, initial_vec::Vector{Float64}=Float64[]
)::Tuple{Float64,Vector{Float64}}
    m = min(n, m_steps)
    Q = Matrix{Float64}(undef, n, m)
    q = if length(initial_vec) == n
        copy(initial_vec)
    else
        randn(Random.MersenneTwister(seed + UInt32(n)), n)
    end
    nrm = LinearAlgebra.norm(q)
    nrm <= 1e-15 && (q.=1.0; nrm=sqrt(Float64(n)))
    q ./= nrm
    Q[:, 1] .= q
    α = zeros(Float64, m)
    β = zeros(Float64, max(0, m - 1))
    w = Vector{Float64}(undef, n)
    k_used = m
    for j in 1:m
        matvec!(w, @view(Q[:, j]))
        j > 1 && (@. w -= β[j - 1] * @view(Q[:, j - 1]))
        α[j] = LinearAlgebra.dot(@view(Q[:, j]), w)
        @. w -= α[j] * @view(Q[:, j])
        # Full reorthogonalization (2 passes)
        for _ in 1:2, i in 1:j
            h = LinearAlgebra.dot(@view(Q[:, i]), w)
            @. w -= h * @view(Q[:, i])
        end
        j == m && break
        bj = LinearAlgebra.norm(w)
        if bj <= 1e-13
            k_used = j
            break
        end
        β[j] = bj
        @. Q[:, j + 1] = w / bj
    end
    T = LinearAlgebra.SymTridiagonal(α[1:k_used], β[1:(k_used - 1)])
    F = eigen(T)
    v = Q[:, 1:k_used] * F.vectors[:, 1]
    v ./= max(1e-300, LinearAlgebra.norm(v))
    return F.values[1], v
end

# Outward-rounded Rump Cholesky verification of `S_UU - μ_cert * W_U > 0` without
# allocating a dense `Matrix{IntervalF64}` (accumulates directly into `M_base` & `col_rad`).
function verify_rump_lmi(
    net::ContractiveNetwork, U::Vector{Int}, w_U::Vector{Float64}, φ_U::Vector{Float64}
)::Float64
    isempty(U) && return Inf
    for (iu, s) in enumerate(U)
        st = net.sites[s]
        if st.kind == SiteNonlinearKind.CUBIC_VDP ||
            st.kind == SiteNonlinearKind.QUINTIC_CQ ||
            st.kind == SiteNonlinearKind.DC_H01
            c_iv = cos(IntervalF64(φ_U[iu]) - IntervalF64(st.cone_center))
            c_iv.lo >= st.cone_cos_min || return -1.0
        end
    end

    u_off, u_dim, u_map, nU = bath_index_layout(net, U)
    M_base = zeros(Float64, nU, nU)
    col_rad = zeros(Float64, nU)
    w_diag = Vector{Float64}(undef, nU)
    inv_sqrt_w = Vector{Float64}(undef, nU)

    # Accumulate outward-rounded interval entries directly into (M_base, col_rad)
    @inline function accumulate_interval_entry!(r::Int, c::Int, v::IntervalF64)
        isbounded(v) || return false
        m, rd = mid(v), rad(v)
        old = M_base[r, c]
        s_new = old + m
        M_base[r, c] = s_new
        add_err = nextfloat(abs(s_new) * eps(Float64))
        col_rad[c] = nextfloat(nextfloat(col_rad[c] + rd) + add_err)
        return true
    end

    for (iu, s) in enumerate(U)
        st = net.sites[s]
        d, o = u_dim[iu], u_off[iu]
        wd = site_weight_diagonal(st, w_U[iu])
        @inbounds for r in 1:d
            w_diag[o + r] = wd[r]
            inv_sqrt_w[o + r] = 1.0 / sqrt(wd[r])
        end
        R_iv = site_rotation_matrix(IntervalF64, st, φ_U[iu])
        WR_iv = Matrix{IntervalF64}(undef, d, d)
        @inbounds for c in 1:d, r in 1:d
            WR_iv[r, c] = IntervalF64(wd[r]) * R_iv[r, c]
        end
        B_self = Matrix{IntervalF64}(undef, d, d)
        sqr_mul!(B_self, WR_iv, st.L_self)
        sh_iv = site_nonlinear_shift(IntervalF64, st, φ_U[iu])
        isbounded(sh_iv) || return -1.0
        for c in 1:d, r in 1:d
            v = 0.5 * (B_self[r, c] + B_self[c, r])
            r == c && (v = v - sh_iv * IntervalF64(wd[r]))
            accumulate_interval_entry!(o + r, o + c, v) || return -1.0
        end
        for (s2, L_off) in net.off_blocks[s]
            ju = get(u_map, s2, 0)
            ju == 0 && continue
            d2, o2 = u_dim[ju], u_off[ju]
            B_off = Matrix{IntervalF64}(undef, d, d2)
            sqr_mul!(B_off, WR_iv, L_off)
            for c in 1:d2, r in 1:d
                v = 0.5 * B_off[r, c]
                accumulate_interval_entry!(o + r, o2 + c, v) || return -1.0
                accumulate_interval_entry!(o2 + c, o + r, v) || return -1.0
            end
        end
    end

    # Estimate float margin directly from M_base via dense eigmin (nU <= 80) or Gershgorin bound
    μ_est = if nU <= 80
        Dinv = LinearAlgebra.Diagonal(inv_sqrt_w)
        LinearAlgebra.eigmin(LinearAlgebra.Symmetric(Dinv * M_base * Dinv))
    else
        g_min = Inf
        @inbounds for j in 1:nU
            d_jj = M_base[j, j] * inv_sqrt_w[j] * inv_sqrt_w[j]
            off = 0.0
            for i in 1:nU
                i == j && continue
                off += abs(M_base[i, j]) * inv_sqrt_w[i] * inv_sqrt_w[j]
            end
            g_min = min(g_min, d_jj - off)
        end
        g_min > 0.0 ? g_min : 0.05
    end
    μ_est <= 1e-11 && return -1.0

    # Try certifying μ_try = 0.5 * μ_est (with backoff for Gershgorin underestimate)
    M_mid = Matrix{Float64}(undef, nU, nU)
    μ_try = 0.5 * μ_est
    n_tries = nU <= 80 ? 1 : 5
    for _ in 1:n_tries
        μ_try <= 1e-11 && return -1.0
        copyto!(M_mid, M_base)
        rad1_hi = 0.0
        tr_pos = 0.0
        @inbounds for j in 1:nU
            sub_iv = IntervalF64(M_mid[j, j]) - IntervalF64(μ_try) * IntervalF64(w_diag[j])
            M_mid[j, j] = mid(sub_iv)
            tr_pos = nextfloat(tr_pos + max(0.0, M_mid[j, j]))
            c_rad = nextfloat(col_rad[j] + rad(sub_iv))
            c_rad > rad1_hi && (rad1_hi = c_rad)
        end
        verify_rump_cholesky_spd!(M_mid, rad1_hi, tr_pos) && return μ_try
        μ_try *= 0.25
    end
    return -1.0
end

function sinkhorn_weights(net::ContractiveNetwork, U::Vector{Int})::Vector{Float64}
    mU = length(U)
    w = ones(Float64, mU)
    mU <= 1 && return w
    u_map = Dict{Int,Int}(U[iu] => iu for iu in 1:mU)
    row_nbrs = [Tuple{Int,Float64}[] for _ in 1:mU]
    col_nbrs = [Tuple{Int,Float64}[] for _ in 1:mU]
    for (iu, s) in enumerate(U), (s2, L_off) in net.off_blocks[s]
        ju = get(u_map, s2, 0)
        ju == 0 && continue
        nrm = LinearAlgebra.norm(L_off)
        nrm > 0.0 || continue
        push!(row_nbrs[iu], (ju, nrm))
        push!(col_nbrs[ju], (iu, nrm))
    end
    for _ in 1:6
        for iu in 1:mU
            r_sum = sum(w[iu] * a for (_, a) in row_nbrs[iu]; init=0.0)
            c_sum = sum(w[ku] * a for (ku, a) in col_nbrs[iu]; init=0.0)
            (r_sum > 1e-12 && c_sum > 1e-12) && (w[iu] *= sqrt(c_sum / r_sum))
        end
        gm = exp(sum(log, w) / mU)
        @inbounds for iu in 1:mU
            w[iu] = clamp(w[iu] / gm, 1e-3, 1e3)
        end
    end
    return w
end

function optimize_and_certify_bath(
    net::ContractiveNetwork, U::Vector{Int}, seed::UInt32
)::Tuple{Float64,Vector{Float64},Vector{Float64}}
    mU = length(U)
    mU == 0 && return Inf, Float64[], Float64[]
    φ_U = Float64[optimize_site_angle_and_margin(net.sites[s])[1] for s in U]
    w_U = sinkhorn_weights(net, U)
    μ_cert = verify_rump_lmi(net, U, w_U, φ_U)
    μ_cert > 0.0 && return μ_cert, w_U, zeros(Float64, mU)

    w_unif = ones(Float64, mU)
    μ_unif = verify_rump_lmi(net, U, w_unif, φ_U)
    μ_unif > 0.0 && return μ_unif, w_unif, zeros(Float64, mU)

    u_off, u_dim, u_map, nU = bath_index_layout(net, U)
    w_cur, φ_cur = copy(w_U), copy(φ_U)
    last_energy = zeros(Float64, mU)
    use_lanczos = nU > 80
    S_mat = use_lanczos ? Matrix{Float64}(undef, 0, 0) : Matrix{Float64}(undef, nU, nU)
    inv_sqrt_w = Vector{Float64}(undef, nU)
    bath_op, edge_raw = if use_lanczos
        build_weighted_bath_operator(net, U, u_off, u_dim, u_map, inv_sqrt_w, nU)
    else
        (
            WeightedBathOperator(
                Int[],
                Int[],
                Matrix{Float64}[],
                Int[],
                Int[],
                Matrix{Float64}[],
                Float64[],
                Float64[],
            ),
            Matrix{Float64}[],
        )
    end
    prev_v = Float64[]

    for step in 1:18
        for (iu, s) in enumerate(U)
            wd = site_weight_diagonal(net.sites[s], w_cur[iu])
            o = u_off[iu]
            @inbounds for r in eachindex(wd)
                inv_sqrt_w[o + r] = 1.0 / sqrt(wd[r])
            end
        end
        μ_cur, v_raw = if use_lanczos
            update_weighted_bath_operator!(bath_op, net, U, edge_raw, w_cur, φ_cur)
            mv! = (y, x) -> apply_weighted_symmetric!(y, x, bath_op)
            lanczos_min_eigenvalue(mv!, nU, seed; m_steps=18, initial_vec=prev_v)
        else
            assemble_weighted_symmetric!(S_mat, net, U, u_off, u_dim, u_map, w_cur, φ_cur)
            Dinv = LinearAlgebra.Diagonal(inv_sqrt_w)
            F_e = eigen(LinearAlgebra.Symmetric(Dinv * S_mat * Dinv))
            F_e.values[1], F_e.vectors[:, 1]
        end
        prev_v = v_raw
        v = inv_sqrt_w .* v_raw
        for iu in 1:mU
            o, d = u_off[iu], u_dim[iu]
            last_energy[iu] = sum(v_raw[o + r]^2 for r in 1:d)
        end
        if μ_cur > 1e-4
            mc = verify_rump_lmi(net, U, w_cur, φ_cur)
            mc > 0.0 && return mc, w_cur, last_energy
        end

        grad_w = zeros(Float64, mU)
        grad_φ = zeros(Float64, mU)
        for (iu, s) in enumerate(U)
            st = net.sites[s]
            d, o = u_dim[iu], u_off[iu]
            lv = st.L_self * @view(v[(o + 1):(o + d)])
            for (s2, L_off) in net.off_blocks[s]
                ju = get(u_map, s2, 0)
                ju == 0 && continue
                o2, d2 = u_off[ju], u_dim[ju]
                mul!(lv, L_off, @view(v[(o2 + 1):(o2 + d2)]), 1.0, 1.0)
            end
            vu = @view(v[(o + 1):(o + d)])
            wd_unit = site_weight_diagonal(st, 1.0)
            rv =
                LinearAlgebra.Diagonal(wd_unit) *
                (site_rotation_matrix(Float64, st, φ_cur[iu]) * lv)
            vWv = sum(wd_unit[r] * vu[r]^2 for r in 1:d)
            shift = site_nonlinear_shift(Float64, st, φ_cur[iu])
            grad_w[iu] = w_cur[iu] * (LinearAlgebra.dot(vu, rv) - (μ_cur + shift) * vWv)
            if d >= 2
                c, sn = cos(φ_cur[iu]), sin(φ_cur[iu])
                i1, i2 = d == 2 ? (1, 2) : (2, 3)
                grad_φ[iu] =
                    w_cur[iu] * (
                        vu[i1] * (-sn * lv[i1] + c * lv[i2]) +
                        vu[i2] * (-c * lv[i1] - sn * lv[i2])
                    )
            end
        end
        gn_w = LinearAlgebra.norm(grad_w)
        if gn_w > 1e-12
            sw = 0.3 / sqrt(step)
            for iu in 1:mU
                w_cur[iu] = clamp(w_cur[iu] * exp(sw * grad_w[iu] / gn_w), 1e-3, 1e3)
            end
            w_cur ./= exp(sum(log, w_cur) / mU)
        end
        gn_φ = LinearAlgebra.norm(grad_φ)
        if gn_φ > 1e-12
            sφ = 0.15 / sqrt(step)
            for iu in 1:mU
                φ_cur[iu] = project_cone_angle(
                    net.sites[U[iu]], φ_cur[iu] + sφ * grad_φ[iu] / gn_φ
                )
            end
        end
    end
    return verify_rump_lmi(net, U, w_cur, φ_cur), w_cur, last_energy
end

function auto_partition_lmi(
    net::ContractiveNetwork, max_active::Int, seed::UInt32
)::LMICertificate
    if !net.all_tier_a && net.nvars <= 2 * max_active
        return LMICertificate(true, collect(1:net.n_sites), Int[], Float64[], Inf)
    end
    A, U = Int[], Int[]
    for s in 1:net.n_sites
        st = net.sites[s]
        if st.kind == SiteNonlinearKind.GENERAL ||
            optimize_site_angle_and_margin(st)[2] <= 1e-9
            push!(A, s)
        else
            push!(U, s)
        end
    end
    length(A) > max_active && return uncertified_lmi()
    while true
        μ_cert, w_U, energy = optimize_and_certify_bath(net, U, seed)
        if μ_cert > 0.0
            sort!(A)
            return LMICertificate(true, A, U, w_U, μ_cert)
        end
        (length(A) >= max_active || isempty(U)) && return uncertified_lmi()
        best_iu = argmax(energy)
        push!(A, U[best_iu])
        deleteat!(U, best_iu)
    end
end
