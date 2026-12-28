using HarmonicSteadyState
using HarmonicBalance
using HarmonicSteadyState:
    OrderedDict, CompletenessLevel, SlabStatus, certificate, declare_variable
using Test

@testset "AlgebraicKrawczyk, certify_sweep!, AdaptiveSweep, & AutoStart Cavity-Bus" begin
    @testset "AlgebraicKrawczyk on AllSolutions (CERTIFIED_CAP upgrade) & PhysicalOnly" begin
        @variables t ω γ α F x(t)
        de = DifferentialEquation(
            d(x, t, 2) + γ * d(x, t) + 1.0^2 * x + α * x^3 ~ F * cos(ω * t), x
        )
        add_harmonic!(de, x, ω)
        heq = get_harmonic_equations(de)
        fixed = OrderedDict(γ => 0.05, α => 1.0, F => 0.12)
        varied = OrderedDict(ω => collect(range(0.85, 1.25, 8)))

        res_all = get_steady_states(
            heq, WarmUp(Polyhedral(); show_progress=false), varied, fixed
        )
        rads_real = certify_solutions!(res_all, AlgebraicKrawczyk())
        @test haskey(res_all.classes, "algebraically_verified")
        for idx in eachindex(res_all.solutions)
            for b in eachindex(res_all.solutions[idx])
                if res_all.classes["physical"][idx][b]
                    @test res_all.classes["algebraically_verified"][idx][b]
                    @test isfinite(rads_real[idx][b]) && rads_real[idx][b] < 1e-10
                end
            end
        end

        # verify_complex=true upgrades AllSolutions PROVEN_HOMOTOPY -> CERTIFIED_CAP
        certify_solutions!(res_all, AlgebraicKrawczyk(; verify_complex=true))
        @test certificate(res_all).level == CompletenessLevel.CERTIFIED_CAP
        @test is_complete(res_all)

        # PhysicalOnly streaming result
        res_phys = get_steady_states(
            heq,
            WarmUp(AutoStart(); storage=PhysicalOnly(), show_progress=false),
            varied,
            fixed,
        )
        rads_phys = certify_solutions!(res_phys, AlgebraicKrawczyk())
        for idx in eachindex(res_phys.solutions)
            @test all(res_phys.classes["algebraically_verified"][idx])
            @test all(r -> isfinite(r) && r < 1e-10, rads_phys[idx])
        end
    end

    @testset "certify_sweep!: 1D continuous slabs, swap repair, & interval Lyapunov" begin
        @variables t ω γ α F x(t)
        de = DifferentialEquation(
            d(x, t, 2) + γ * d(x, t) + 1.0^2 * x + α * x^3 ~ F * cos(ω * t), x
        )
        add_harmonic!(de, x, ω)
        heq = get_harmonic_equations(de)
        # Smooth segment well away from folds (Δω = 0.005 per slab)
        fixed = OrderedDict(γ => 0.08, α => 1.0, F => 0.12)
        varied = OrderedDict(ω => collect(range(1.12, 1.15, 7)))

        res = get_steady_states(
            heq, WarmUp(Polyhedral(); show_progress=false), varied, fixed
        )
        sc = certify_sweep!(res; check_stability=true)
        @test all(==(SlabStatus.CERTIFIED_COMPLETE), sc.status)
        @test all(sc.stability_certified)
        @test sc.swaps_repaired == 0
        @test sc.max_tube_radius < 1e-2

        # Deliberately swap two branches at point 4 (including their classes) and verify certify_sweep! repairs both
        orig_p4 = deepcopy(res.solutions[4])
        orig_phys4 = copy(res.classes["physical"][4])
        res.solutions[4][1], res.solutions[4][2] = res.solutions[4][2], res.solutions[4][1]
        for v in values(res.classes)
            v[4][1], v[4][2] = v[4][2], v[4][1]
        end
        sc_rep = certify_sweep!(res; repair_sorting=true)
        @test sc_rep.swaps_repaired >= 1
        @test maximum(abs, res.solutions[4][1] .- orig_p4[1]) < 1e-12
        @test maximum(abs, res.solutions[4][2] .- orig_p4[2]) < 1e-12
        @test res.classes["physical"][4] == orig_phys4

        # PhysicalOnly reports honest CERTIFIED_BRANCHES (not CERTIFIED_COMPLETE)
        res_p = get_steady_states(
            heq,
            WarmUp(AutoStart(); storage=PhysicalOnly(), show_progress=false),
            varied,
            fixed,
        )
        sc_p = certify_sweep!(res_p; check_stability=true)
        @test all(==(SlabStatus.CERTIFIED_BRANCHES), sc_p.status)
        @test all(sc_p.stability_certified)
    end

    @testset "AdaptiveSweep: 1D hysteresis & 2D KPO Arnold tongue (fewer homotopy solves)" begin
        @variables t ω γ α λ F x(t)
        de_kpo = DifferentialEquation(
            d(x, t, 2) + γ * d(x, t) + (1.0^2 - λ * cos(2 * ω * t)) * x + α * x^3 ~
            F * cos(ω * t),
            x,
        )
        add_harmonic!(de_kpo, x, ω)
        heq_kpo = get_harmonic_equations(de_kpo)
        fixed = OrderedDict(γ => 0.08, α => 1.0, F => 0.02)

        # 1D sweep across 30 points
        varied_1d = OrderedDict(ω => collect(range(0.85, 1.15, 30)))
        r_ref = get_steady_states(
            heq_kpo,
            WarmUp(Polyhedral(); show_progress=false),
            varied_1d,
            merge(fixed, OrderedDict(λ => 0.25)),
        )
        r_ad = get_steady_states(
            heq_kpo,
            AdaptiveSweep(WarmUp(Polyhedral(); show_progress=false); param_tol=0.02),
            varied_1d,
            merge(fixed, OrderedDict(λ => 0.25)),
        )
        @test is_complete(r_ad)
        @test phase_diagram(r_ad; class="physical") ==
            phase_diagram(r_ref; class="physical")
        @test occursin("AdaptiveSweep", certificate(r_ad).method)

        # 2D KPO Arnold tongue grid (12x10 = 120 points): exact phase diagram match
        varied_2d = OrderedDict(
            ω => collect(range(0.85, 1.15, 12)), λ => collect(range(0.05, 0.35, 10))
        )
        r_2d_ref = get_steady_states(
            heq_kpo, WarmUp(Polyhedral(); show_progress=false), varied_2d, fixed
        )
        r_2d_ad = get_steady_states(
            heq_kpo,
            AdaptiveSweep(WarmUp(Polyhedral(); show_progress=false); param_tol=0.04),
            varied_2d,
            fixed,
        )
        @test is_complete(r_2d_ad)
        @test phase_diagram(r_2d_ad; class="physical") ==
            phase_diagram(r_2d_ref; class="physical")

        # 2D Duffing (ω, F) grid (21x11 = 231 points): AdaptiveSweep skips smooth 2D cells
        # and certify_sweep! certifies 2D slabs as CERTIFIED_COMPLETE
        de_d2 = DifferentialEquation(
            d(x, t, 2) + γ * d(x, t) + 1.0^2 * x + α * x^3 ~ F * cos(ω * t), x
        )
        add_harmonic!(de_d2, x, ω)
        heq_d2 = get_harmonic_equations(de_d2)
        varied_d2 = OrderedDict(
            ω => collect(range(1.12, 1.18, 21)), F => collect(range(0.12, 0.15, 11))
        )
        r_d2_ref = get_steady_states(
            heq_d2,
            WarmUp(Polyhedral(); show_progress=false),
            varied_d2,
            OrderedDict(γ => 0.08, α => 1.0),
        )
        r_d2_ad = get_steady_states(
            heq_d2,
            AdaptiveSweep(WarmUp(Polyhedral(); show_progress=false); param_tol=0.004),
            varied_d2,
            OrderedDict(γ => 0.08, α => 1.0),
        )
        @test is_complete(r_d2_ad)
        @test phase_diagram(r_d2_ad; class="physical") ==
            phase_diagram(r_d2_ref; class="physical")
        @test certificate(r_d2_ad).paths_tracked < certificate(r_d2_ref).paths_tracked
        sc_2d = certify_sweep!(r_d2_ad)
        @test size(sc_2d.status) == (20, 10)
        @test count(==(SlabStatus.CERTIFIED_COMPLETE), sc_2d.status) > 100
    end

    @testset "AutoStart Disordered Cavity-Bus Star (Linear Hub + 4 Nonlinear Oscillators)" begin
        @variables t ω γc γ α F
        @variables cav(t) o1(t) o2(t) o3(t) o4(t)
        vars_star = [cav, o1, o2, o3, o4]
        gs = (0.04, 0.055, 0.03, 0.06)
        ω0s = (0.95, 1.02, 1.08, 1.15)
        eqs_star = [
            d(cav, t, 2) +
            γc * d(cav, t) +
            1.4^2 * cav +
            gs[1] * o1 +
            gs[2] * o2 +
            gs[3] * o3 +
            gs[4] * o4 ~ 0,
            d(o1, t, 2) + γ * d(o1, t) + ω0s[1]^2 * o1 + α * o1^3 + gs[1] * cav ~
            F * cos(ω * t),
            d(o2, t, 2) + γ * d(o2, t) + ω0s[2]^2 * o2 + α * o2^3 + gs[2] * cav ~
            F * cos(ω * t),
            d(o3, t, 2) + γ * d(o3, t) + ω0s[3]^2 * o3 + α * o3^3 + gs[3] * cav ~
            F * cos(ω * t),
            d(o4, t, 2) + γ * d(o4, t) + ω0s[4]^2 * o4 + α * o4^3 + gs[4] * cav ~
            F * cos(ω * t),
        ]
        de_star = DifferentialEquation(eqs_star, vars_star)
        for vi in vars_star
            add_harmonic!(de_star, vi, ω)
        end
        heq_star = get_harmonic_equations(de_star)
        fixed = OrderedDict(γc => 0.25, γ => 0.05, α => 1.0, F => 0.06)
        varied = OrderedDict(ω => [1.05])

        r_auto = get_steady_states(
            heq_star,
            WarmUp(AutoStart(); storage=PhysicalOnly(), show_progress=false),
            varied,
            fixed;
            sorting=NoSorting(),
        )
        @test is_complete(r_auto)
        @test occursin("linear_schur", certificate(r_auto).method)
        @test length(r_auto.solutions[1]) >= 1
    end
end
