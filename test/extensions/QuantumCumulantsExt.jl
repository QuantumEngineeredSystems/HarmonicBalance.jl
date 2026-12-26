using QuantumCumulants, HarmonicBalance, HarmonicSteadyState, Symbolics
# using Plots
using Test

@testset "subscripted coupled modes" begin
    h = FockSpace(:cavity) ⊗ FockSpace(:cavity)
    @qnumbers a₁::Destroy(h, 1) a₂::Destroy(h, 2)
    parameters = @variables ω₁::Real ω₂::Real ω::Real K₁::Real K₂::Real g::Real F::Real
    H =
        -(ω - ω₁) * a₁' * a₁ + K₁ * a₁'^2 * a₁^2 + F * (a₁' + a₁) - (ω - ω₂) * a₂' * a₂ +
        K₂ * a₂'^2 * a₂^2 +
        g * (a₁' * a₂ + a₂' * a₁)
    equations = complete(meanfield([a₁, a₂], H; order=1))
    problem = HarmonicSteadyState.HomotopyContinuationProblem(
        equations,
        parameters,
        (ω => [0.9, 1.2], F => [0.01, 0.02]),
        (g => 0.001, ω₁ => 1.0, ω₂ => 1.1, K₁ => 1.0, K₂ => 1.0),
    )
    @test length(problem.variables) == 4
    @test Set(string.(problem.variables)) == Set(["a₁ᵣ", "a₁ᵢ", "a₂ᵣ", "a₂ᵢ"])
end

@testset "KPO" begin
    h = FockSpace(:cavity)
    @qnumbers a::Destroy(h)
    @variables Δ::Real U::Real F::Real G::Real κ::Real

    H_RWA = (-Δ + U) * a' * a + U * (a'^2 * a^2) / 2 - G * (a' * a' + a * a) / 2
    ops = [a, a']

    eqs_RWA = meanfield(ops, H_RWA, [a]; rates=[κ], order=1)
    eqs_completed_RWA = complete(eqs_RWA)

    fixed = (U => 0.001, κ => 0.00, Δ => 0.0)
    varied = (G => range(0.01, 0.02, 10))

    @testset "HomotopyContinuationProblem" begin
        problem = HarmonicSteadyState.HomotopyContinuationProblem(
            eqs_completed_RWA, [Δ, U, G, κ], varied, fixed
        )
        result = get_steady_states(problem, Pointwise(TotalDegree(); show_progress=false))
        @test sum(all.(get_class(result, "stable"))) == 2

        fixed = (U => 0.001, κ => 0.00, G => 0.01)
        varied = (Δ => range(-0.03, 0.03, 10))
        problem = HarmonicSteadyState.HomotopyContinuationProblem(
            eqs_completed_RWA, [Δ, U, G, κ], varied, fixed
        )
        result = get_steady_states(problem, Pointwise(TotalDegree(); show_progress=false))
        @test sum(any.(get_class(result, "stable"))) == 3
    end

    @testset "HarmonicEquation" begin
        harmonic_eq = HarmonicSteadyState.HarmonicEquation(eqs_completed_RWA, [Δ, U, G, κ])
        result = get_steady_states(harmonic_eq, varied, fixed)
        @test sum(any.(get_class(result, "stable"))) == 3
    end

    @testset "second order cumulant" begin
        eqs_RWA = meanfield(ops, H_RWA, [a]; rates=[κ], order=2)
        eqs_completed_RWA = complete(eqs_RWA)

        fixed = (U => 0.001, κ => 0.002, G => 0.01)
        varied = (Δ => range(-0.03, 0.01, 100))
        problem_c2 = HarmonicSteadyState.HomotopyContinuationProblem(
            eqs_completed_RWA, [Δ, U, G, κ], varied, fixed
        )
        @test length(problem_c2.variables) == 5

        result = get_steady_states(
            problem_c2, Pointwise(TotalDegree(); show_progress=false)
        )
        @test sum(any.(get_class(result, "stable"))) == 5
        classify_solutions!(result, "a⁺aᵣ < 0", "neg photon number")
        @test maximum(
            phase_diagram(result; not_class="neg photon number", class="stable")
        ) == 3
    end
end

@testset "work with rnumbers and cumber" begin
    @testset "complex parameters" begin
        h = FockSpace(:cavity)
        @qnumbers a::Destroy(h)
        @variables Δ U G κ
        param = [Δ, U, G, κ]

        H_RWA = -Δ * a' * a + U * (a'^2 * a^2) / 2 - G * (a' * a' + a * a) / 2
        ops = [a, a']

        eqs = meanfield(ops, H_RWA, [a]; rates=[κ], order=1)

        fixed = (U => 0.001, κ => 0.002)
        varied = (Δ => range(-0.03, 0.03, 10), G => range(1e-5, 0.02, 10))
        problem_c1 = HarmonicSteadyState.HomotopyContinuationProblem(
            complete(eqs), param, varied, fixed
        )
    end
    @testset "real parameters" begin
        h = FockSpace(:cavity)
        @qnumbers a::Destroy(h)
        @variables Δ::Real U::Real G::Real κ::Real
        param = [Δ, U, G, κ]

        H_RWA = -Δ * a' * a + U * (a'^2 * a^2) / 2 - G * (a' * a' + a * a) / 2
        ops = [a, a']

        eqs = meanfield(ops, H_RWA, [a]; rates=[κ], order=1)

        fixed = (U => 0.001, κ => 0.002)
        varied = (Δ => range(-0.03, 0.03, 50), G => range(1e-5, 0.02, 50))
        problem_c1 = HarmonicSteadyState.HomotopyContinuationProblem(
            complete(eqs), param, varied, fixed
        )
    end
end

@testset "complex drive, declared $declaration" for declaration in (:Number, :Complex)
    h = FockSpace(:cavity)
    @qnumbers a::Destroy(h)
    @variables Δ::Real U::Real κ::Real ηᵣ ηᵢ
    η = if declaration == :Number
        only(@variables η::Number) # one complex symbol, as SecondQuantizedAlgebra recommends
    else
        only(@variables η::Complex) # independent real and imaginary parts
    end
    H = -Δ * a' * a + U * (a'^2 * a^2) / 2 + η * a' + conj(η) * a
    eqs = complete(meanfield([a], H, [a]; rates=[κ], order=1))
    swept = (Δ => range(-0.03, 0.03, 5),)
    problem = HarmonicSteadyState.HomotopyContinuationProblem(
        eqs, [Δ, U, κ, η], swept, (U => 0.001, κ => 0.002, η => 0.01 + 0.005im)
    )
    @test string.(problem.parameters) == ["Δ", "U", "κ", "ηᵣ", "ηᵢ"]

    # the same as the drive written with real parameters
    H_real = -Δ * a' * a + U * (a'^2 * a^2) / 2 + (ηᵣ + im * ηᵢ) * a' + (ηᵣ - im * ηᵢ) * a
    reference = HarmonicSteadyState.HomotopyContinuationProblem(
        complete(meanfield([a], H_real, [a]; rates=[κ], order=1)),
        [Δ, U, κ, ηᵣ, ηᵢ],
        swept,
        (U => 0.001, κ => 0.002, ηᵣ => 0.01, ηᵢ => 0.005),
    )
    states(p) = map(get_steady_states(p, WarmUp(; show_progress=false)).solutions) do s
        return sort(filter(x -> all(isfinite, x), s); by=x -> real(x[1]))
    end
    @test states(problem) ≈ states(reference)

    @test_throws ArgumentError HarmonicSteadyState.HomotopyContinuationProblem(
        eqs, [Δ, U, κ, η], (η => [0.01, 0.02],), (U => 0.001, κ => 0.002, Δ => 0.0)
    )
end

@testset "Multiple modes" begin
    # Hilbertspace
    hc = FockSpace(:cavity)
    hm = FockSpace(:motion)
    h = hc ⊗ hm

    # Operators
    @qnumbers a::Destroy(h, 1) b::Destroy(h, 2)

    # Parameters
    @variables Δ::Real K::Real F::Real κ::Real ωm::Real g0::Real Γm::Real

    param = [Δ, K, F, κ, ωm, g0, Γm]

    H_RWA =
        -Δ * a' * a +
        ωm * b' * b +
        K / 2 * (a'^2 * a^2) +
        F * (a' + a) +
        g0 * a' * a * (b + b')
    ops = [a, a', b, b']

    eqs_RWA = meanfield(ops, H_RWA, [a, b]; rates=[κ, Γm], order=1)
    eqs_completed_RWA = complete(eqs_RWA)

    fixed = (K => -0.001, κ => 0.002, ωm => 0.01, g0 => 0.001, Γm => 0.0001)
    varied = (Δ => range(-0.03, 0.03, 100), F => range(1e-5, 0.02, 100))
    problem = HarmonicSteadyState.HomotopyContinuationProblem(
        eqs_completed_RWA, param, varied, fixed
    )
end

@testset "Lab-frame DifferentialEquation and averaging" begin
    h = FockSpace(:cavity)
    @qnumbers a::Destroy(h)
    @variables t::Real ω0::Real K::Real F::Real ω::Real κ::Real

    H = ω0 * a' * a + K * a'^2 * a^2 / 2 + F * cos(ω * t) * (a + a')

    @testset "Order 1: HB RWA and KB counter-rotating shift" begin
        eqs = complete(meanfield([a], H, [a]; rates=[κ], order=1, iv=t))
        de = DifferentialEquation(eqs)
        add_harmonic!(de, a, ω)

        eom_hb = get_harmonic_equations(de)
        eom_kb2 = get_krylov_equations(de; order=2)
        eom_kb3 = get_krylov_equations(de; order=3)

        # KB order 2 adds nothing beyond RWA; order 3 adds the K F^2 / (8 ω^2) shift
        u1, v1 = eom_kb3.variables[1].symbol, eom_kb3.variables[2].symbol
        diff_u = Symbolics.simplify(
            (eom_kb3.equations[1].lhs - eom_kb2.equations[1].lhs) -
            (K * F^2 / (8 * ω^2)) * v1,
        )
        diff_v = Symbolics.simplify(
            (eom_kb3.equations[2].lhs - eom_kb2.equations[2].lhs) +
            (K * F^2 / (8 * ω^2)) * u1,
        )
        @test isequal(diff_u, Symbolics.Num(0))
        @test isequal(diff_v, Symbolics.Num(0))

        # HB steady states match the hand-written RWA
        H_rwa = (ω0 - ω) * a' * a + K * a'^2 * a^2 / 2 + (F / 2) * (a + a')
        eqs_rwa = complete(meanfield([a], H_rwa, [a]; rates=[κ], order=1, iv=t))
        eom_rwa = HarmonicEquation(eqs_rwa, [ω0, ω, K, F, κ]; frequencies=Dict(a => ω))

        fixed = (ω0 => 1.0, K => 0.001, F => 0.02, κ => 0.01)
        swept = (ω => range(0.95, 1.05, 5),)
        res_hb = get_steady_states(
            eom_hb, Pointwise(TotalDegree(); show_progress=false), swept, fixed
        )
        res_rwa = get_steady_states(
            eom_rwa, Pointwise(TotalDegree(); show_progress=false), swept, fixed
        )
        ts = range(0.0, 2π, 5)
        b_hb = findfirst(res_hb.classes["stable"][1])
        b_rwa = findfirst(res_rwa.classes["stable"][1])
        @test HarmonicSteadyState.to_lab_frame(res_hb, a, ts; index=1, branch=b_hb) ≈
            HarmonicSteadyState.to_lab_frame(res_rwa, a, ts; index=1, branch=b_rwa) atol =
            1e-10
    end

    @testset "Order 2: Hamiltonian probe coupling through averaging" begin
        eqs2_lab = complete(meanfield([a], H, [a]; rates=[κ], order=2, iv=t))
        de2 = DifferentialEquation(eqs2_lab)
        add_harmonic!(de2, a, ω)
        add_harmonic!(de2, a * a, 2 * ω)
        add_harmonic!(de2, a' * a, 0)
        eom2_lab = get_krylov_equations(de2; order=1)

        H_rwa = (ω0 - ω) * a' * a + K * a'^2 * a^2 / 2 + (F / 2) * (a + a')
        eqs2_rwa = complete(meanfield([a], H_rwa, [a]; rates=[κ], order=2, iv=t))
        eom2_rwa = HarmonicEquation(eqs2_rwa, [ω0, ω, K, F, κ]; frequencies=Dict(a => ω))

        fixed = (ω0 => 1.0, K => 0.001, F => 0.02, κ => 0.01)
        swept = (ω => range(0.95, 1.05, 3),)
        res_lab = get_steady_states(
            eom2_lab, Pointwise(TotalDegree(); show_progress=false), swept, fixed
        )
        res_rwa = get_steady_states(
            eom2_rwa, Pointwise(TotalDegree(); show_progress=false), swept, fixed
        )
        b_lab = findfirst(res_lab.classes["stable"][1])
        b_rwa = findfirst(res_rwa.classes["stable"][1])

        Ω_lab = range(0.98, 1.02, 5)
        @test get_susceptibility(res_lab, a, b_lab, LabFrame(); Ω_range=Ω_lab) ≈
            get_susceptibility(res_rwa, a, b_rwa, LabFrame(); Ω_range=Ω_lab) atol = 1e-10
        @test get_susceptibility(
            res_lab, a * a, b_lab, LabFrame(); Ω_range=range(1.98, 2.02, 5)
        ) ≈ get_susceptibility(
            res_rwa, a * a, b_rwa, LabFrame(); Ω_range=range(1.98, 2.02, 5)
        ) atol = 1e-10
        @test get_susceptibility(
            res_lab, a' * a, b_lab, LabFrame(); Ω_range=range(-0.02, 0.02, 5)
        ) ≈ get_susceptibility(
            res_rwa, a' * a, b_rwa, LabFrame(); Ω_range=range(-0.02, 0.02, 5)
        ) atol = 1e-10
    end
end
