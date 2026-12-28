using HarmonicSteadyState
using HarmonicBalance
using HarmonicSteadyState: OrderedDict, CompletenessLevel, certificate, declare_variable
using HomotopyContinuation: HomotopyContinuation as HC
using Test

function _same_real_set_auto(
    A::Vector{Vector{Float64}}, B::Vector{Vector{Float64}}; tol::Float64=1e-5
)::Bool
    length(A) == length(B) || return false
    used = falses(length(B))
    for a in A
        found = false
        for (j, b) in enumerate(B)
            used[j] && continue
            if maximum(abs, a .- b; init=0.0) <= tol * max(1.0, maximum(abs, a; init=0.0))
                used[j] = true
                found = true
                break
            end
        end
        found || return false
    end
    return true
end

function _extract_real_all_auto(
    res, idx::Int; im_tol::Float64=1e-5
)::Vector{Vector{Float64}}
    out = Vector{Float64}[]
    for s in res.solutions[idx]
        if all(c -> isfinite(c) && abs(imag(c)) < im_tol, s)
            push!(out, Float64[real(c) for c in s])
        end
    end
    return HarmonicSteadyState._dedup_real_solutions!(out; tol=1e-5)
end

function _extract_real_phys_auto(res, idx::Int)::Vector{Vector{Float64}}
    ps = res.solutions[idx]
    return [Vector{Float64}(ps[s]) for s in 1:length(ps)]
end

@testset "AutoStart Structural Homotopy" begin
    @testset "N=4 KPO Lazy ProductStart (5^4 = 625) + PhysicalOnly streaming" begin
        @variables t ω γ α λ J
        @variables x1(t) x2(t) x3(t) x4(t)
        xs = [x1, x2, x3, x4]
        ω0s = [1.0, 1.03, 0.98, 1.02]
        eqs = [
            d(xs[i], t, 2) +
            γ * d(xs[i], t) +
            ω0s[i]^2 * (1 - λ * cos(2 * ω * t)) * xs[i] +
            α * xs[i]^3 - J * ((i > 1 ? xs[i - 1] : 0) + (i < 4 ? xs[i + 1] : 0)) ~ 0 for
            i in 1:4
        ]
        de = DifferentialEquation(eqs, xs)
        for xi in xs
            add_harmonic!(de, xi, ω)
        end
        heq = get_harmonic_equations(de)
        fixed = OrderedDict(γ => 0.02, α => 1.0, λ => 0.08, J => 0.015)
        varied = OrderedDict(ω => [1.01])

        r_auto = get_steady_states(
            heq,
            WarmUp(AutoStart(); show_progress=false, storage=PhysicalOnly()),
            varied,
            fixed;
            sorting=NoSorting(),
        )
        r_ref = get_steady_states(
            heq,
            WarmUp(Polyhedral(); show_progress=false, storage=AllSolutions()),
            varied,
            fixed;
            sorting=NoSorting(),
        )
        @test is_complete(r_auto)
        @test occursin("product_5^4", certificate(r_auto).method)
        @test _same_real_set_auto(
            _extract_real_phys_auto(r_auto, 1), _extract_real_all_auto(r_ref, 1)
        )
    end

    @testset "N=4 Driven Duffing Chain Tree-Cut DP Boundary-Pump" begin
        @variables t ω γ α F J
        @variables x1(t) x2(t) x3(t) x4(t)
        xs = [x1, x2, x3, x4]
        ω0s = [1.0, 1.02, 0.99, 1.01]
        eqs = [
            d(xs[i], t, 2) + γ * d(xs[i], t) + ω0s[i]^2 * xs[i] + α * xs[i]^3 -
            J * ((i > 1 ? xs[i - 1] : 0) + (i < 4 ? xs[i + 1] : 0)) ~ F * cos(ω * t) for
            i in 1:4
        ]
        de = DifferentialEquation(eqs, xs)
        for xi in xs
            add_harmonic!(de, xi, ω)
        end
        heq = get_harmonic_equations(de)
        fixed = OrderedDict(γ => 0.05, α => 1.0, F => 0.08, J => 0.02)
        varied = OrderedDict(ω => [1.08])

        r_auto = get_steady_states(
            heq,
            WarmUp(
                AutoStart(; max_block_size=2); show_progress=false, storage=PhysicalOnly()
            ),
            varied,
            fixed;
            sorting=NoSorting(),
        )
        r_ref = get_steady_states(
            heq,
            WarmUp(Polyhedral(); show_progress=false, storage=AllSolutions()),
            varied,
            fixed;
            sorting=NoSorting(),
        )
        @test is_complete(r_auto)
        @test startswith(certificate(r_auto).method, "auto_tree_cut_bp")
        @test _same_real_set_auto(
            _extract_real_phys_auto(r_auto, 1), _extract_real_all_auto(r_ref, 1)
        )
    end

    @testset "Chiral N=10 Unidirectional Duffing Chain (Atom-Contracted Tarjan SCC DAG)" begin
        N = 10
        @variables t ω γ α F J
        xs = [declare_variable("xc_$i", t) for i in 1:N]
        # Sites 1..3 bistable (3 real roots each -> 27), sites 4..10 monostable -> 27 exact real roots
        eqs = [
            d(xs[i], t, 2) +
            γ * d(xs[i], t) +
            (i <= 3 ? 0.92 : 1.35)^2 * xs[i] +
            α * xs[i]^3 - (i > 1 ? J * xs[i - 1] : 0) ~ F * cos(ω * t) for i in 1:N
        ]
        de = DifferentialEquation(eqs, xs)
        for xi in xs
            add_harmonic!(de, xi, ω)
        end
        heq = get_harmonic_equations(de)
        fixed = OrderedDict(γ => 0.02, α => 1.0, F => 0.035, J => 0.015)
        varied = OrderedDict(ω => [1.05])

        r_dag = get_steady_states(
            heq,
            WarmUp(AutoStart(); show_progress=false, storage=PhysicalOnly()),
            varied,
            fixed;
            sorting=NoSorting(),
        )
        @test is_complete(r_dag)
        @test startswith(certificate(r_dag).method, "auto_scc_dag_10sccs")
        @test certificate(r_dag).paths_tracked < 1000
        @test length(r_dag.solutions[1]) == 27
    end

    @testset "Symmetric S_8 All-to-All Duffing Clique (Cluster Collapse)" begin
        N = 8
        @variables t ω γ α F J
        xs = [declare_variable("xs_$i", t) for i in 1:N]
        s_all = sum(xs)
        eqs = [
            d(xs[i], t, 2) + γ * d(xs[i], t) + 1.0^2 * xs[i] + α * xs[i]^3 -
            J * (s_all - xs[i]) ~ F * cos(ω * t) for i in 1:N
        ]
        de = DifferentialEquation(eqs, xs)
        for xi in xs
            add_harmonic!(de, xi, ω)
        end
        heq = get_harmonic_equations(de)
        fixed = OrderedDict(γ => 0.02, α => 1.0, F => 0.035, J => 0.003)
        varied = OrderedDict(ω => [1.12])

        r_sn = get_steady_states(
            heq,
            WarmUp(AutoStart(); show_progress=false, storage=PhysicalOnly()),
            varied,
            fixed;
            sorting=NoSorting(),
        )
        @test is_complete(r_sn)
        @test certificate(r_sn).method == "auto_sn_cluster_collapse_N8"
        ps = r_sn.solutions[1]
        @test length(ps) >= 3
        @test !isempty(ps.orbit_sizes)
        @test sum(ps.orbit_sizes) == 3^N
    end

    @testset "Generalized U(1) Charge Nullspace Guard" begin
        @variables t μ ω0 ω_lc x(t)
        de = DifferentialEquation(d(x, t, 2) - μ * (1 - x^2) * d(x, t) + ω0^2 * x ~ 0, x)
        add_harmonic!(de, x, ω_lc)
        add_harmonic!(de, x, 3 * ω_lc)
        heq = get_harmonic_equations(de)
        prob = HarmonicSteadyState.HomotopyContinuationProblem(
            heq, OrderedDict(μ => [0.5]), OrderedDict(ω0 => 1.0, ω_lc => 1.0)
        )
        wcache = HarmonicSteadyState._build_wirtinger_cache(
            prob, AutoCoordinates(), ComplexF64[0.5 + 0.1im, 1.0 + 0.1im, 1.0 + 0.1im]
        )
        @test !isempty(wcache.u1_charges)
        q = first(wcache.u1_charges)
        @test length(q) == 2
        @test abs(q[2] / q[1]) == 3 || abs(q[1] / q[2]) == 3
    end

    @testset "Pure Cross-Kerr (3^N), max_paths Guard, & Permuted-Eq Hopcroft-Karp SCC" begin
        # 1. Pure Cross-Kerr (incommensurate multi-frequency drives on 1 oscillator -> 3^2 = 9 paths)
        @variables t ω1 ω2 γ α F1 F2 x(t)
        de_ck = DifferentialEquation(
            d(x, t, 2) + γ * d(x, t) + 1.0^2 * x + α * x^3 ~
            F1 * cos(ω1 * t) + F2 * cos(ω2 * t),
            x,
        )
        add_harmonic!(de_ck, x, ω1)
        add_harmonic!(de_ck, x, ω2)
        heq_ck = get_harmonic_equations(de_ck)
        r_ck = get_steady_states(
            heq_ck,
            WarmUp(AutoStart(); storage=PhysicalOnly(), show_progress=false),
            OrderedDict(ω1 => [1.05]),
            OrderedDict(ω2 => 1.37, γ => 0.05, α => 1.0, F1 => 0.15, F2 => 0.12),
        )
        r_ck_ref = get_steady_states(
            heq_ck,
            WarmUp(Polyhedral(); show_progress=false),
            OrderedDict(ω1 => [1.05]),
            OrderedDict(ω2 => 1.37, γ => 0.05, α => 1.0, F1 => 0.15, F2 => 0.12),
        )
        @test is_complete(r_ck)
        @test startswith(certificate(r_ck).method, "auto_product_cross_kerr")
        @test certificate(r_ck).paths_tracked == 9
        @test _same_real_set_auto(
            _extract_real_phys_auto(r_ck, 1), _extract_real_all_auto(r_ck_ref, 1)
        )

        # 2. Honest AutoStart(; max_paths=...) INCOMPLETE guard
        @variables t ω γ α λ J F
        @variables x1(t) x2(t) x3(t) x4(t)
        xs4 = [x1, x2, x3, x4]
        eqs4 = [
            d(xs4[i], t, 2) +
            γ * d(xs4[i], t) +
            (1.0^2 - λ * cos(2 * ω * t)) * xs4[i] +
            α * xs4[i]^3 +
            (i > 1 ? J * xs4[i - 1] : 0) +
            (i < 4 ? J * xs4[i + 1] : 0) ~ F * cos(ω * t) for i in 1:4
        ]
        de4 = DifferentialEquation(eqs4, xs4)
        for xi in xs4
            add_harmonic!(de4, xi, ω)
        end
        heq4 = get_harmonic_equations(de4)
        r_cap = @test_logs (:warn, r"max_paths") get_steady_states(
            heq4,
            WarmUp(AutoStart(; max_paths=100); storage=PhysicalOnly(), show_progress=false),
            OrderedDict(ω => [1.0]),
            OrderedDict(γ => 0.1, α => 1.0, λ => 0.3, J => 0.05, F => 0.02),
        )
        @test !is_complete(r_cap)
        @test certificate(r_cap).level == CompletenessLevel.INCOMPLETE
        @test certificate(r_cap).method == "auto_exceeds_max_paths"

        # 3. Permuted-equation chiral DAG (Hopcroft-Karp recovers exact 4 SCCs)
        @variables t ω γ α J F
        @variables y1(t) y2(t) y3(t) y4(t)
        ys4 = [y1, y2, y3, y4]
        eqs_ch = [
            d(ys4[i], t, 2) +
            γ * d(ys4[i], t) +
            (1.0 + 0.05 * i)^2 * ys4[i] +
            α * ys4[i]^3 ~ F * cos(ω * t) + (i > 1 ? J * ys4[i - 1] : 0) for i in 1:4
        ]
        de_ch = DifferentialEquation(eqs_ch, ys4)
        for yi in ys4
            add_harmonic!(de_ch, yi, ω)
        end
        heq_ch = get_harmonic_equations(de_ch)
        prob_ch = HarmonicSteadyState.HomotopyContinuationProblem(
            heq_ch,
            OrderedDict(ω => [1.1]),
            OrderedDict(γ => 0.05, α => 1.0, J => 0.15, F => 0.12),
        )
        perm_eqs = [7, 8, 5, 6, 3, 4, 1, 2]
        sys_perm = HC.System(
            HC.expressions(prob_ch.system)[perm_eqs];
            variables=collect(HC.variables(prob_ch.system)),
            parameters=collect(HC.parameters(prob_ch.system)),
        )
        wt_ch = HarmonicSteadyState._wirtinger_transform(prob_ch, AutoCoordinates())
        fixed_p = HC.fix_parameters(sys_perm, ComplexF64[1.1, 0.05, 1.0, 0.15, 0.12])
        zw_p, used_p = HarmonicSteadyState._apply_wirtinger(
            fixed_p, wt_ch, AutoCoordinates()
        )
        @test used_p
        sccs_perm = HarmonicSteadyState._atom_contracted_sccs(zw_p, wt_ch)
        @test length(sccs_perm) == 4
    end

    @testset "Fill-Safe Linear Schur, S_1 x S_{N-1} Defect Clique, Z_2 & C_N Equivariance" begin
        # 1. Fill-Safe Linear Schur: 4 linear bath modes coupled to 2 nonlinear Duffings
        @variables t ω γ α J F
        @variables q1(t) q2(t) b1(t) b2(t) b3(t) b4(t)
        all_q = [q1, q2, b1, b2, b3, b4]
        eqs_ls = [
            d(q1, t, 2) + γ * d(q1, t) + 1.0^2 * q1 + α * q1^3 + J * b1 + J * q2 ~
            F * cos(ω * t),
            d(q2, t, 2) + γ * d(q2, t) + 1.05^2 * q2 + α * q2^3 + J * b2 + J * q1 ~
            F * cos(ω * t),
            d(b1, t, 2) + 0.2 * d(b1, t) + 1.3^2 * b1 + J * q1 + J * b3 ~ 0,
            d(b2, t, 2) + 0.2 * d(b2, t) + 1.4^2 * b2 + J * q2 + J * b4 ~ 0,
            d(b3, t, 2) + 0.2 * d(b3, t) + 1.5^2 * b3 + J * b1 ~ 0,
            d(b4, t, 2) + 0.2 * d(b4, t) + 1.6^2 * b4 + J * b2 ~ 0,
        ]
        de_ls = DifferentialEquation(eqs_ls, all_q)
        for q in all_q
            add_harmonic!(de_ls, q, ω)
        end
        heq_ls = get_harmonic_equations(de_ls)
        r_ls = get_steady_states(
            heq_ls,
            WarmUp(AutoStart(); storage=PhysicalOnly(), show_progress=false),
            OrderedDict(ω => [1.1]),
            OrderedDict(γ => 0.05, α => 1.0, J => 0.1, F => 0.15),
        )
        r_ls_ref = get_steady_states(
            heq_ls,
            WarmUp(Polyhedral(); show_progress=false),
            OrderedDict(ω => [1.1]),
            OrderedDict(γ => 0.05, α => 1.0, J => 0.1, F => 0.15),
        )
        @test is_complete(r_ls)
        @test startswith(certificate(r_ls).method, "auto_linear_schur_")
        @test _same_real_set_auto(
            _extract_real_phys_auto(r_ls, 1), _extract_real_all_auto(r_ls_ref, 1)
        )

        # 2. S_1 x S_{N-1} Defect Clique (1 detuned defect + 6 identical all-to-all Duffings)
        N_def = 7
        @variables t ω γ α J F
        x_def = [declare_variable("xd$i", t) for i in 1:N_def]
        eqs_def = [
            d(x_def[i], t, 2) +
            γ * d(x_def[i], t) +
            (i == 1 ? 1.25^2 : 1.0^2) * x_def[i] +
            α * x_def[i]^3 +
            J * sum(x_def[j] for j in 1:N_def if j != i) ~ F * cos(ω * t) for i in 1:N_def
        ]
        de_def = DifferentialEquation(eqs_def, x_def)
        for xi in x_def
            add_harmonic!(de_def, xi, ω)
        end
        heq_def = get_harmonic_equations(de_def)
        r_def = get_steady_states(
            heq_def,
            WarmUp(AutoStart(); storage=PhysicalOnly(), show_progress=false),
            OrderedDict(ω => [1.12]),
            OrderedDict(γ => 0.02, α => 1.0, J => -0.01, F => 0.035);
            sorting=NoSorting(),
        )
        @test is_complete(r_def)
        @test certificate(r_def).method == "auto_sc_sn_cluster_collapse_1+6"
        @test sum(r_def.solutions[1].orbit_sizes) >= 3^6

        # 3. Lazy Z_2 Half-Range ProductStart (undriven 4-KPO chain: 313 vs 625 paths)
        @variables t ω γ α λ J
        @variables k1(t) k2(t) k3(t) k4(t)
        ks4 = [k1, k2, k3, k4]
        eqs_z2 = [
            d(ks4[i], t, 2) +
            γ * d(ks4[i], t) +
            ((1.0 + 0.03 * i)^2 - λ * cos(2 * ω * t)) * ks4[i] +
            α * ks4[i]^3 +
            (i > 1 ? J * ks4[i - 1] : 0) +
            (i < 4 ? J * ks4[i + 1] : 0) ~ 0 for i in 1:4
        ]
        de_z2 = DifferentialEquation(eqs_z2, ks4)
        for ki in ks4
            add_harmonic!(de_z2, ki, ω)
        end
        heq_z2 = get_harmonic_equations(de_z2)
        r_z2 = get_steady_states(
            heq_z2,
            WarmUp(AutoStart(); storage=PhysicalOnly(), show_progress=false),
            OrderedDict(ω => [1.05]),
            OrderedDict(γ => 0.05, α => 1.0, λ => 0.25, J => 0.03);
            sorting=NoSorting(),
        )
        r_z2_ref = get_steady_states(
            heq_z2,
            WarmUp(Polyhedral(); show_progress=false),
            OrderedDict(ω => [1.05]),
            OrderedDict(γ => 0.05, α => 1.0, λ => 0.25, J => 0.03);
            sorting=NoSorting(),
        )
        @test is_complete(r_z2)
        @test certificate(r_z2).method == "auto_z2_product_5^4"
        @test certificate(r_z2).paths_tracked == 313
        @test _same_real_set_auto(
            _extract_real_phys_auto(r_z2, 1), _extract_real_all_auto(r_z2_ref, 1)
        )

        # 4. C_N Cyclic Ring Equivariant Necklace ProductStart (driven 4-KPO ring)
        @variables t ω γ α λ J F
        @variables c1(t) c2(t) c3(t) c4(t)
        cs4 = [c1, c2, c3, c4]
        eqs_cn = [
            d(cs4[i], t, 2) +
            γ * d(cs4[i], t) +
            (1.0^2 - λ * cos(2 * ω * t)) * cs4[i] +
            α * cs4[i]^3 +
            J * (cs4[mod1(i - 1, 4)] + cs4[mod1(i + 1, 4)]) ~ F * cos(ω * t) for i in 1:4
        ]
        de_cn = DifferentialEquation(eqs_cn, cs4)
        for ci in cs4
            add_harmonic!(de_cn, ci, ω)
        end
        heq_cn = get_harmonic_equations(de_cn)
        r_cn = get_steady_states(
            heq_cn,
            WarmUp(AutoStart(); storage=PhysicalOnly(), show_progress=false),
            OrderedDict(ω => [1.05]),
            OrderedDict(γ => 0.05, α => 1.0, λ => 0.22, J => 0.02, F => 0.02);
            sorting=NoSorting(),
        )
        r_cn_ref = get_steady_states(
            heq_cn,
            WarmUp(Polyhedral(); show_progress=false),
            OrderedDict(ω => [1.05]),
            OrderedDict(γ => 0.05, α => 1.0, λ => 0.22, J => 0.02, F => 0.02);
            sorting=NoSorting(),
        )
        @test is_complete(r_cn)
        @test certificate(r_cn).method == "auto_cn_product_5^4"
        @test certificate(r_cn).paths_tracked < 200
        @test isempty(r_cn.solutions[1].orbit_sizes)
        @test _same_real_set_auto(
            _extract_real_phys_auto(r_cn, 1), _extract_real_all_auto(r_cn_ref, 1)
        )
    end

    @testset "Symmetry, Coupling, Option Forwarding & Support Guards" begin
        # 1. Asymmetric 2D sweep whose first and last corners share ω1 == ω2 must NOT trigger C_N
        @variables t ω1 ω2 γ α λ J F
        @variables r1(t) r2(t) r3(t) r4(t)
        rs4 = [r1, r2, r3, r4]
        eqs_asym = [
            d(rs4[i], t, 2) +
            γ * d(rs4[i], t) +
            ((isodd(i) ? ω1 : ω2)^2 - λ * cos(2 * t)) * rs4[i] +
            α * rs4[i]^3 +
            J * (rs4[mod1(i - 1, 4)] + rs4[mod1(i + 1, 4)]) ~ F * cos(t) for i in 1:4
        ]
        de_asym = DifferentialEquation(eqs_asym, rs4)
        for ri in rs4
            add_harmonic!(de_asym, ri, 1)
        end
        heq_asym = get_harmonic_equations(de_asym)
        swept_asym = OrderedDict(ω1 => [1.0, 1.05], ω2 => [1.0, 1.05])
        fixed_asym = OrderedDict(γ => 0.05, α => 1.0, λ => 0.22, J => 0.02, F => 0.02)
        r_asym = get_steady_states(
            heq_asym,
            WarmUp(AutoStart(); storage=PhysicalOnly(), show_progress=false),
            swept_asym,
            fixed_asym;
            sorting=NoSorting(),
        )
        r_asym_ref = get_steady_states(
            heq_asym,
            WarmUp(Polyhedral(); show_progress=false),
            swept_asym,
            fixed_asym;
            sorting=NoSorting(),
        )
        @test is_complete(r_asym)
        @test !startswith(certificate(r_asym).method, "auto_cn_")
        for idx in eachindex(r_asym.solutions)
            @test _same_real_set_auto(
                _extract_real_phys_auto(r_asym, idx),
                _extract_real_all_auto(r_asym_ref, idx),
            )
        end

        # 2. Parametric/anisotropic inter-oscillator clique coupling must set k_max == 5
        N_p = 6
        @variables t ω γ α J F
        xp = [declare_variable("xp$i", t) for i in 1:N_p]
        eqs_pc = [
            d(xp[i], t, 2) +
            γ * d(xp[i], t) +
            1.0^2 * xp[i] +
            α * xp[i]^3 +
            J * cos(2 * ω * t) * sum(xp[j] for j in 1:N_p if j != i) ~ F * cos(ω * t) for
            i in 1:N_p
        ]
        de_pc = DifferentialEquation(eqs_pc, xp)
        for xi in xp
            add_harmonic!(de_pc, xi, ω)
        end
        heq_pc = get_harmonic_equations(de_pc)
        prob_pc = HarmonicSteadyState.HomotopyContinuationProblem(
            heq_pc,
            OrderedDict(ω => [1.05]),
            OrderedDict(γ => 0.02, α => 1.0, J => 0.05, F => 0.03),
        )
        p_pc = ComplexF64[1.05, 0.02, 1.0, 0.05, 0.03]
        wc_pc = HarmonicSteadyState._build_wirtinger_cache(prob_pc, AutoCoordinates(), p_pc)
        is_cl, _, _, k_max = HarmonicSteadyState._detect_clique_collapse(
            prob_pc, wc_pc.transform, [real.(p_pc)], wc_pc.system_zw
        )
        @test is_cl && k_max == 5

        # 3. Undamped S_6 clique must be rejected by the damping guard
        eqs_ud = [
            d(xp[i], t, 2) + 1.0^2 * xp[i] + α * xp[i]^3 -
            J * sum(xp[j] for j in 1:N_p if j != i) ~ F * cos(ω * t) for i in 1:N_p
        ]
        de_ud = DifferentialEquation(eqs_ud, xp)
        for xi in xp
            add_harmonic!(de_ud, xi, ω)
        end
        heq_ud = get_harmonic_equations(de_ud)
        prob_ud = HarmonicSteadyState.HomotopyContinuationProblem(
            heq_ud, OrderedDict(ω => [1.12]), OrderedDict(α => 1.0, J => 0.003, F => 0.035)
        )
        p_ud = ComplexF64[1.12, 1.0, 0.003, 0.035]
        wc_ud = HarmonicSteadyState._build_wirtinger_cache(prob_ud, AutoCoordinates(), p_ud)
        is_cl_ud, _, _, _ = HarmonicSteadyState._detect_clique_collapse(
            prob_ud, wc_ud.transform, [real.(p_ud)], wc_ud.system_zw
        )
        @test !is_cl_ud

        # 4. _safe_only_torus ignores 1e-16 cancellation dust on constant term
        sup_dust = [Int32[1 0; 0 0], Int32[0 0; 1 0]]
        coef_dust = [ComplexF64[1.0, 1e-16], ComplexF64[1.0, 1e-16]]
        @test !HarmonicSteadyState._safe_only_torus(sup_dust, coef_dust, 2)
        coef_real = [ComplexF64[1.0, 1.0], ComplexF64[1.0, 1.0]]
        @test HarmonicSteadyState._safe_only_torus(sup_dust, coef_real, 2)

        # 5. Explicit start_parameters with a zero coupling entry does not corrupt AutoStart
        @variables t ω γ α J F
        @variables za(t) zb(t)
        de_z0 = DifferentialEquation(
            [
                d(za, t, 2) + γ * d(za, t) + 1.0^2 * za + α * za^3 + J * zb ~
                F * cos(ω * t),
                d(zb, t, 2) + γ * d(zb, t) + 1.05^2 * zb + α * zb^3 + J * za ~
                F * cos(ω * t),
            ],
            [za, zb],
        )
        add_harmonic!(de_z0, za, ω)
        add_harmonic!(de_z0, zb, ω)
        heq_z0 = get_harmonic_equations(de_z0)
        # Parameter order in problem: varied [ω], fixed [γ, α, J, F]; zero out J in start_parameters
        r_z0 = get_steady_states(
            heq_z0,
            WarmUp(
                AutoStart();
                start_parameters=ComplexF64[1.0 + 0.1im, 0.05, 1.0, 0.0, 0.1],
                storage=PhysicalOnly(),
                show_progress=false,
                tracker_options=HC.TrackerOptions(; max_steps=20_000),
            ),
            OrderedDict(ω => [1.05]),
            OrderedDict(γ => 0.05, α => 1.0, J => 0.1, F => 0.1);
            sorting=NoSorting(),
        )
        r_z0_ref = get_steady_states(
            heq_z0,
            WarmUp(Polyhedral(); show_progress=false),
            OrderedDict(ω => [1.05]),
            OrderedDict(γ => 0.05, α => 1.0, J => 0.1, F => 0.1);
            sorting=NoSorting(),
        )
        @test is_complete(r_z0)
        @test _same_real_set_auto(
            _extract_real_phys_auto(r_z0, 1), _extract_real_all_auto(r_z0_ref, 1)
        )
    end
end
