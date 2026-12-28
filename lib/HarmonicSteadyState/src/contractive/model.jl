# One-time parametric SLP model extraction, sparse Tier A monotone-cone recognition,
# and rigorous global / physical-box domain construction for `ContractiveReduction`.

module SiteNonlinearKind
@enum T::UInt8 begin
    LINEAR = 0      # purely linear mode (degree <= 1 in all equations)
    CUBIC_VDP = 1   # 2D isotropic cubic/VdP: r^2*(beta3*u - eta3*v, eta3*u + beta3*v)
    QUINTIC_CQ = 2  # 2D isotropic cubic-quintic: (beta3*r^2 + beta5*r^4)*(u, v)
    DC_H01 = 3      # 3D H=[0,1] (a0, u, v): beta*x^2 + alpha*x^3
    GENERAL = 4     # general polynomial / transcendental site (active core / CERTIFIED_BOX)
end
end

struct SiteSpec
    kind::SiteNonlinearKind.T
    var_indices::Vector{Int}
    β3::Float64
    η3::Float64
    β5::Float64
    β_quad::Float64
    α_cub::Float64
    cone_center::Float64
    cone_cos_min::Float64
    L_self::Matrix{Float64}
    b_self::Vector{Float64}
end

struct ContractiveNetwork
    nvars::Int
    n_sites::Int
    sites::Vector{SiteSpec}
    off_blocks::Vector{Vector{Tuple{Int,Matrix{Float64}}}}
    site_dim::Vector{Int}
    all_tier_a::Bool
end

# Cached per-sweep SLP model built ONCE from `problem.system` with sparse nonlinear monomials.
struct ContractiveSLPModel
    nvars::Int
    npars::Int
    seq_eval::SLP.InstructionSequence
    seq_jac::SLP.InstructionSequence
    site_var_groups::Vector{Vector{Int}}
    site_dim::Vector{Int}
    # For each equation eq: sparse list of `(local_exponents::NTuple{3,Int8}, coeff_idx)`
    # for nonlinear terms supported strictly inside `var_to_site[eq]`.
    nl_terms::Vector{Vector{Tuple{NTuple{3,Int8},Int}}}
    site_has_cross_nl::BitVector
    coeff_seq::SLP.InstructionSequence
    n_nl_coeffs::Int
    is_poly::Bool
    is_real_system::Bool
    has_user_box::Bool
    user_box::Vector{IntervalF64} # problem variable order; NaN endpoints mean unbounded
end

function group_variables_into_sites(
    problem::HomotopyContinuationProblem, nvars::Int
)::Vector{Vector{Int}}
    eom = source(problem)
    if eom isa HarmonicEquation && length(eom.variables) == nvars
        hvars = eom.variables
        wt = wirtinger_transform(problem, WirtingerCoordinates())
        used = falses(nvars)
        groups = Vector{Vector{Int}}()
        for (i, j) in wt.pairs
            used[i] = true
            used[j] = true
            z0 = 0
            for k in 1:nvars
                if !used[k] &&
                    hvars[k].kind == ZeroHarmonic &&
                    isequal(hvars[k].natural_variable, hvars[i].natural_variable)
                    z0 = k
                    break
                end
            end
            has_other = any(
                k ->
                    k != i &&
                    k != j &&
                    k != z0 &&
                    isequal(hvars[k].natural_variable, hvars[i].natural_variable),
                1:nvars,
            )
            if z0 > 0 && !has_other
                used[z0] = true
                push!(groups, Int[z0, i, j])
            else
                push!(groups, Int[i, j])
            end
        end
        for i in 1:nvars
            used[i] || push!(groups, Int[i])
        end
        return groups
    end
    return if iseven(nvars) && nvars >= 2
        [Int[i, i + 1] for i in 1:2:nvars]
    else
        [Int[i] for i in 1:nvars]
    end
end

function parse_user_domain(
    problem::HomotopyContinuationProblem, method::ContractiveReduction, nvars::Int
)::Tuple{Bool,Vector{IntervalF64}}
    has_rad = isfinite(method.radius)
    has_bnds = !isempty(method.bounds)
    (has_rad || has_bnds) || return false, fill(IntervalF64(NaN), nvars)
    box = if has_rad
        fill(IntervalF64(-method.radius, method.radius), nvars)
    else
        fill(IntervalF64(NaN), nvars)
    end
    if has_bnds
        var_syms = Symbol[slp_variable_symbol(v) for v in get_variables(problem)]
        for (var_num, (lo, hi)) in method.bounds
            sv = slp_variable_symbol(var_num)
            idx = 0
            for k in eachindex(var_syms)
                if var_syms[k] == sv
                    idx = k
                    break
                end
            end
            idx == 0 && throw(
                ArgumentError("Bound variable `$var_num` not found in problem variables."),
            )
            box[idx] = IntervalF64(lo, hi)
        end
    end
    return true, box
end

function build_contractive_slp_model(
    problem::HomotopyContinuationProblem, method::ContractiveReduction
)::ContractiveSLPModel
    sys = problem.system
    nvars = HC.nvariables(sys)
    npars = HC.nparameters(sys)
    exprs = collect(HC.expressions(sys))
    vars = collect(HC.variables(sys))
    pars = collect(HC.parameters(sys))
    spec = SLP.SystemSpec(exprs, vars, pars)
    is_real = SLP.has_real_coefficients(exprs)

    groups = group_variables_into_sites(problem, nvars)
    n_sites = length(groups)
    site_dim = Int[length(g) for g in groups]
    var_to_site = zeros(Int, nvars)
    for (s, grp) in enumerate(groups), v in grp
        var_to_site[v] = s
    end

    # Extract ONLY sparse nonlinear monomials (degree >= 2) once per sweep; linear/constant
    # blocks come directly from `eval_slp_jacobian!(..., zeros(nvars), p)` in O(1) symbolic cost.
    nl_terms = [Tuple{NTuple{3,Int8},Int}[] for _ in 1:nvars]
    site_has_cross = falses(n_sites)
    coeff_exprs = SLP.Expression[]
    is_poly = all(e -> SLP.is_polynomial(e, vars), exprs)
    if is_poly
        for eq in 1:nvars
            s = var_to_site[eq]
            grp = groups[s]
            d = length(grp)
            td = SLP.to_dict(exprs[eq], vars)
            for (exp_vec, coeff_e) in td
                tot = 0
                all_in_s = true
                for v in 1:nvars
                    e = exp_vec[v]
                    e == 0 && continue
                    tot += e
                    var_to_site[v] != s && (all_in_s = false)
                end
                tot <= 1 && continue
                if !all_in_s || d > 3 || d == 1
                    site_has_cross[s] = true
                else
                    e1 = Int8(exp_vec[grp[1]])
                    e2 = d >= 2 ? Int8(exp_vec[grp[2]]) : Int8(0)
                    e3 = d == 3 ? Int8(exp_vec[grp[3]]) : Int8(0)
                    push!(coeff_exprs, coeff_e)
                    push!(nl_terms[eq], ((e1, e2, e3), length(coeff_exprs)))
                end
            end
        end
    end
    coeff_spec = SLP.SystemSpec(coeff_exprs, pars, SLP.Expression[])
    has_user_box, user_box = parse_user_domain(problem, method, nvars)

    return ContractiveSLPModel(
        nvars,
        npars,
        spec.eval_sequence,
        spec.jacobian_sequence,
        groups,
        site_dim,
        nl_terms,
        site_has_cross,
        coeff_spec.eval_sequence,
        length(coeff_exprs),
        is_poly,
        is_real,
        has_user_box,
        user_box,
    )
end

# Zero-Dict Tier A nonlinear classifier for a single site of dimension `d in (2, 3)`.
function classify_site(
    grp::Vector{Int},
    nl_terms::Vector{Vector{Tuple{NTuple{3,Int8},Int}}},
    has_cross::Bool,
    is_poly::Bool,
    coeff_buf::Vector{Float64},
    L_self::Matrix{Float64},
    b_self::Vector{Float64},
)::SiteSpec
    d = length(grp)
    general_site() = SiteSpec(
        SiteNonlinearKind.GENERAL,
        grp,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        -1.0,
        L_self,
        b_self,
    )
    is_poly || return general_site()

    any_nl = has_cross
    if !any_nl
        for eq in grp
            for (_, ci) in nl_terms[eq]
                if abs(coeff_buf[ci]) > 1e-15
                    any_nl = true
                    break
                end
            end
            any_nl && break
        end
    end
    if !any_nl
        return SiteSpec(
            SiteNonlinearKind.LINEAR,
            grp,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            -1.0,
            L_self,
            b_self,
        )
    end
    (has_cross || !(d in (2, 3))) && return general_site()

    if d == 2
        # Check isotropic cubic/VdP + quintic template across eq 1 & eq 2
        c1_30 = c1_12 = c1_21 = c1_03 = c1_50 = c1_32 = c1_14 = 0.0
        c2_30 = c2_12 = c2_21 = c2_03 = c2_41 = c2_23 = c2_05 = 0.0
        for (k, ci) in nl_terms[grp[1]]
            v = coeff_buf[ci]
            abs(v) <= 1e-15 && continue
            if k == (3, 0, 0)
                c1_30 += v
            elseif k == (1, 2, 0)
                c1_12 += v
            elseif k == (2, 1, 0)
                c1_21 += v
            elseif k == (0, 3, 0)
                c1_03 += v
            elseif k == (5, 0, 0)
                c1_50 += v
            elseif k == (3, 2, 0)
                c1_32 += v
            elseif k == (1, 4, 0)
                c1_14 += v
            else
                return general_site()
            end
        end
        for (k, ci) in nl_terms[grp[2]]
            v = coeff_buf[ci]
            abs(v) <= 1e-15 && continue
            if k == (3, 0, 0)
                c2_30 += v
            elseif k == (1, 2, 0)
                c2_12 += v
            elseif k == (2, 1, 0)
                c2_21 += v
            elseif k == (0, 3, 0)
                c2_03 += v
            elseif k == (4, 1, 0)
                c2_41 += v
            elseif k == (2, 3, 0)
                c2_23 += v
            elseif k == (0, 5, 0)
                c2_05 += v
            else
                return general_site()
            end
        end
        β3, η3, β5 = c1_30, c2_30, c1_50
        tol = 1e-12 * max(1.0, abs(β3), abs(η3), abs(β5))
        ok =
            abs(c1_12 - β3) <= tol &&
            abs(c1_21 + η3) <= tol &&
            abs(c1_03 + η3) <= tol &&
            abs(c2_12 - η3) <= tol &&
            abs(c2_21 - β3) <= tol &&
            abs(c2_03 - β3) <= tol &&
            abs(c1_32 - 2.0 * β5) <= tol &&
            abs(c1_14 - β5) <= tol &&
            abs(c2_41 - β5) <= tol &&
            abs(c2_23 - 2.0 * β5) <= tol &&
            abs(c2_05 - β5) <= tol
        if ok && abs(β5) <= 1e-14 && hypot(β3, η3) > 1e-14
            return SiteSpec(
                SiteNonlinearKind.CUBIC_VDP,
                grp,
                β3,
                η3,
                0.0,
                0.0,
                0.0,
                atan(η3, β3),
                0.5,
                L_self,
                b_self,
            )
        elseif ok && abs(β5) > 1e-14 && abs(η3) <= 1e-12
            θ = β5 > 0.0 ? 0.0 : Float64(π)
            cmin = (β3 * β5 < 0.0) ? (2.0 / 3.0 + 1e-3) : (2.0 / 3.0)
            return SiteSpec(
                SiteNonlinearKind.QUINTIC_CQ,
                grp,
                β3,
                0.0,
                β5,
                0.0,
                0.0,
                θ,
                cmin,
                L_self,
                b_self,
            )
        end
        return general_site()
    else
        # d == 3: H=[0,1] (a0, u, v) quadratic + cubic template
        q0_200 = q0_020 = q0_002 = c0_300 = c0_120 = c0_102 = 0.0
        q1_110 = c1_210 = c1_030 = c1_012 = 0.0
        q2_101 = c2_201 = c2_021 = c2_003 = 0.0
        for (k, ci) in nl_terms[grp[1]]
            v = coeff_buf[ci]
            abs(v) <= 1e-15 && continue
            if k == (2, 0, 0)
                q0_200 += v
            elseif k == (0, 2, 0)
                q0_020 += v
            elseif k == (0, 0, 2)
                q0_002 += v
            elseif k == (3, 0, 0)
                c0_300 += v
            elseif k == (1, 2, 0)
                c0_120 += v
            elseif k == (1, 0, 2)
                c0_102 += v
            else
                return general_site()
            end
        end
        for (k, ci) in nl_terms[grp[2]]
            v = coeff_buf[ci]
            abs(v) <= 1e-15 && continue
            if k == (1, 1, 0)
                q1_110 += v
            elseif k == (2, 1, 0)
                c1_210 += v
            elseif k == (0, 3, 0)
                c1_030 += v
            elseif k == (0, 1, 2)
                c1_012 += v
            else
                return general_site()
            end
        end
        for (k, ci) in nl_terms[grp[3]]
            v = coeff_buf[ci]
            abs(v) <= 1e-15 && continue
            if k == (1, 0, 1)
                q2_101 += v
            elseif k == (2, 0, 1)
                c2_201 += v
            elseif k == (0, 2, 1)
                c2_021 += v
            elseif k == (0, 0, 3)
                c2_003 += v
            else
                return general_site()
            end
        end
        β_q, α_c = q0_200, c0_300
        tol = 1e-12 * max(1.0, abs(β_q), abs(α_c))
        ok =
            abs(α_c) > 1e-14 &&
            abs(q0_020 - 0.5 * β_q) <= tol &&
            abs(q0_002 - 0.5 * β_q) <= tol &&
            abs(c0_120 - 1.5 * α_c) <= tol &&
            abs(c0_102 - 1.5 * α_c) <= tol &&
            abs(q1_110 - 2.0 * β_q) <= tol &&
            abs(c1_210 - 3.0 * α_c) <= tol &&
            abs(c1_030 - 0.75 * α_c) <= tol &&
            abs(c1_012 - 0.75 * α_c) <= tol &&
            abs(q2_101 - 2.0 * β_q) <= tol &&
            abs(c2_201 - 3.0 * α_c) <= tol &&
            abs(c2_021 - 0.75 * α_c) <= tol &&
            abs(c2_003 - 0.75 * α_c) <= tol
        ok || return general_site()
        return SiteSpec(
            SiteNonlinearKind.DC_H01,
            grp,
            0.0,
            0.0,
            0.0,
            β_q,
            α_c,
            α_c > 0.0 ? 0.0 : Float64(π),
            0.9001,
            L_self,
            b_self,
        )
    end
end

function extract_point_network(
    model::ContractiveSLPModel,
    p_f64::Vector{Float64},
    coeff_interp::SLP.Interpreter{Vector{Float64}},
    coeff_buf::Vector{Float64},
    jac_interp::SLP.Interpreter{Vector{Float64}},
    x0_buf::Vector{Float64},
    r0_buf::Vector{Float64},
    L_full::Matrix{Float64},
)::ContractiveNetwork
    nvars = model.nvars
    n_sites = length(model.site_var_groups)
    fill!(x0_buf, 0.0)
    eval_slp_jacobian!(r0_buf, L_full, jac_interp, x0_buf, p_f64)
    if model.n_nl_coeffs > 0
        if model.npars == 0
            SLP.execute!(coeff_buf, coeff_interp, Float64[])
        else
            SLP.execute!(coeff_buf, coeff_interp, p_f64)
        end
    end

    sites = Vector{SiteSpec}(undef, n_sites)
    all_tier_a = true
    for s in 1:n_sites
        grp = model.site_var_groups[s]
        d = length(grp)
        L_self = Matrix{Float64}(undef, d, d)
        b_self = Vector{Float64}(undef, d)
        @inbounds for i in 1:d
            b_self[i] = -r0_buf[grp[i]]
            for j in 1:d
                L_self[i, j] = L_full[grp[i], grp[j]]
            end
        end
        st = classify_site(
            grp,
            model.nl_terms,
            model.site_has_cross_nl[s],
            model.is_poly,
            coeff_buf,
            L_self,
            b_self,
        )
        st.kind == SiteNonlinearKind.GENERAL && (all_tier_a = false)
        sites[s] = st
    end

    off_blocks = [Tuple{Int,Matrix{Float64}}[] for _ in 1:n_sites]
    for s1 in 1:n_sites
        g1 = model.site_var_groups[s1]
        d1 = length(g1)
        for s2 in 1:n_sites
            s1 == s2 && continue
            g2 = model.site_var_groups[s2]
            d2 = length(g2)
            nz = false
            @inbounds for j in 1:d2, i in 1:d1
                abs(L_full[g1[i], g2[j]]) > 1e-15 && (nz=true; break)
            end
            nz || continue
            blk = Matrix{Float64}(undef, d1, d2)
            @inbounds for j in 1:d2, i in 1:d1
                blk[i, j] = L_full[g1[i], g2[j]]
            end
            push!(off_blocks[s1], (s2, blk))
        end
    end
    return ContractiveNetwork(nvars, n_sites, sites, off_blocks, model.site_dim, all_tier_a)
end

# Rigorous Parseval-Holder global bounding box for coercive Tier A networks (`CERTIFIED_CAP`).
function compute_global_bounding_box(
    net::ContractiveNetwork,
    A::Vector{Int},
    U::Vector{Int},
    w_U::Vector{Float64},
    μ_U::Float64,
)::Tuple{Bool,Vector{IntervalF64}}
    net.all_tier_a || return false, IntervalF64[]
    n_sites = net.n_sites
    a_set = Set{Int}(A)
    u_set = Set{Int}(U)

    # Bath energy balance under weighted LMI `<x_U, W R_U F_U> >= μ_U ||x_U||_W^2`:
    # `||x_U||_W <= (||b_U||_W + ||L_{UA} x_A||_W) / μ_U`, with `||W_s||_2 = 2*w_s` for DC_H01.
    # For each bath site s coupled to active sites `a in A`, Cauchy-Schwarz gives
    # `||sum_{a in A} L_{s,a} x_a||_2 <= (sum_{a in A} ||L_{s,a}||_2) * R_A`.
    c0_U = 0.0
    cA_U = 0.0
    if !isempty(U)
        μ_U > 0.0 || return false, IntervalF64[]
        w_min = minimum(w_U)
        b_U_sq = 0.0
        l_ua_sq = 0.0
        for (iu, s) in enumerate(U)
            st = net.sites[s]
            w_eff = st.kind == SiteNonlinearKind.DC_H01 ? nextfloat(2.0 * w_U[iu]) : w_U[iu]
            bn = nextfloat(LinearAlgebra.norm(st.b_self))
            b_U_sq = nextfloat(b_U_sq + nextfloat(w_eff * nextfloat(bn * bn)))
            row_a = 0.0
            for (s2, L_off) in net.off_blocks[s]
                s2 in a_set || continue
                row_a = nextfloat(row_a + nextfloat(opnorm(L_off, 2)))
            end
            l_ua_sq = nextfloat(l_ua_sq + nextfloat(w_eff * nextfloat(row_a * row_a)))
        end
        denom = prevfloat(μ_U * sqrt(w_min))
        denom > 0.0 || return false, IntervalF64[]
        c0_U = nextfloat(sqrt(b_U_sq) / denom)
        cA_U = nextfloat(sqrt(l_ua_sq) / denom)
    end

    # Bound every active site `s in A` via radial coercivity (requires strictly coercive A).
    R_A = 1.0
    for s in A
        st = net.sites[s]
        c_lead = 0.0
        p_pow = 3
        w_scale = 1.0
        if st.kind == SiteNonlinearKind.CUBIC_VDP
            c_lead = hypot(st.β3, st.η3)
        elseif st.kind == SiteNonlinearKind.QUINTIC_CQ
            c_lead = abs(st.β5)
            p_pow = 5
        elseif st.kind == SiteNonlinearKind.DC_H01
            # <x, W R_3 N_cub(x)> >= (3/8)*|alpha|*(2 a0^2 + u^2 + v^2)^2 >= 0.25*|alpha|*||x||_2^4
            # Linear/drive terms acquire ||W_s||_2 = 2 factor under W = diag(2, 1, 1).
            c_lead = 0.25 * abs(st.α_cub)
            w_scale = 2.0
        else
            return false, IntervalF64[]
        end
        c_lead > 0.0 || return false, IntervalF64[]

        k_lin = nextfloat(w_scale * nextfloat(opnorm(st.L_self, 2)))
        k_const = nextfloat(w_scale * nextfloat(LinearAlgebra.norm(st.b_self)))
        for (s2, L_off) in net.off_blocks[s]
            nrm = nextfloat(w_scale * nextfloat(opnorm(L_off, 2)))
            if s2 in u_set
                k_lin = nextfloat(k_lin + nextfloat(nrm * cA_U))
                k_const = nextfloat(k_const + nextfloat(nrm * c0_U))
            else
                k_lin = nextfloat(k_lin + nrm)
            end
        end
        c_eff = c_lead
        if st.kind == SiteNonlinearKind.DC_H01 && st.β_quad != 0.0
            # |<x, W R_3 N_quad(x)>| <= 3*|beta|*||x||^3 <= 0.5*c_lead*||x||^4 + (9/2)*beta^2/c_lead*||x||^2
            c_eff = prevfloat(0.5 * c_lead)
            k_lin = nextfloat(k_lin + nextfloat(4.5 * st.β_quad^2 / c_lead))
        end
        r_s = if p_pow == 3
            nextfloat(sqrt(2.0 * k_lin / c_eff) + cbrt(2.0 * k_const / c_eff) + 1.0)
        else
            b3 = abs(st.β3)
            nextfloat(
                sqrt(2.0 * b3 / c_eff) +
                (3.0 * k_lin / c_eff)^0.25 +
                (3.0 * k_const / c_eff)^0.2 +
                1.0,
            )
        end
        isfinite(r_s) || return false, IntervalF64[]
        R_A = max(R_A, r_s)
    end

    R_A = nextfloat(1.25 * R_A)
    R_U = nextfloat(1.25 * (c0_U + cA_U * R_A) + 1.0)
    (isfinite(R_A) && isfinite(R_U)) || return false, IntervalF64[]
    box = Vector{IntervalF64}(undef, net.nvars)
    for s in 1:n_sites
        r = s in a_set ? R_A : R_U
        for v in net.sites[s].var_indices
            box[v] = IntervalF64(-r, r)
        end
    end
    return true, box
end
