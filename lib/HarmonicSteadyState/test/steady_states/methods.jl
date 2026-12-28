using HarmonicSteadyState
using HarmonicBalance
using HarmonicSteadyState: OrderedDict
using HomotopyContinuation: HomotopyContinuation as HC
using Random: Random
using Test

@testset "HC v3 method aliases and WarmUp" begin
    @test TotalDegree === HC.TotalDegree
    @test Polyhedral === HC.Polyhedral

    @test @inferred(TotalDegree()) isa HC.TotalDegree
    @test @inferred(Polyhedral()) isa HC.Polyhedral
    @test @inferred(Polyhedral(; only_torus=true)) isa HC.Polyhedral
    @test @inferred(WarmUp()) isa WarmUp{AutoStart,AutoCoordinates}
    @test @inferred(WarmUp(Polyhedral())) isa WarmUp{HC.Polyhedral,AutoCoordinates}
    @test @inferred(WarmUp(TotalDegree())) isa WarmUp{HC.TotalDegree,AutoCoordinates}
    @test @inferred(WarmUp(; start_method=TotalDegree())) isa
        WarmUp{HC.TotalDegree,AutoCoordinates}
    @test @inferred(WarmUp(; start_parameters=[1, 2, 3])) isa
        WarmUp{AutoStart,AutoCoordinates}
    @test @inferred(Pointwise()) isa Pointwise{HC.TotalDegree,AutoCoordinates}
    @test @inferred(Pointwise(Polyhedral())) isa Pointwise{HC.Polyhedral,AutoCoordinates}
    @test_throws ArgumentError WarmUp(:invalid)

    @testset "zero-eval System lowering and deterministic RunSettings" begin
        @variables α ω ω0 λ γ t x(t)
        diff_eq = DifferentialEquation(
            d(d(x, t), t) + γ * d(x, t) + ω0^2 * (1 - λ * cos(2 * ω * t)) * x + α * x^3, x
        )
        add_harmonic!(diff_eq, x, ω)
        harmonic_eq = get_harmonic_equations(diff_eq)

        w0 = Base.get_world_counter()
        sys = HC.System(harmonic_eq)
        @test Base.get_world_counter() == w0
        @test HC.nvariables(sys) == 2

        fixed = OrderedDict((α => 1.0, ω0 => 1.1, λ => 0.01, γ => 0.01))
        varied = OrderedDict((ω => range(0.9, 1.1, 10),))
        prob = HarmonicSteadyState.HomotopyContinuationProblem(harmonic_eq, varied, fixed)

        unique_fixed, input_array = HarmonicSteadyState._prepare_input_params(
            prob, varied, fixed
        )
        @test length.(input_array) == fill(5, 10)

        # Deterministic SerialExecutor solves must not mutate Random.default_rng()
        # and must not depend on global RNG state.
        Random.seed!(12345)
        expected_draw = rand()
        Random.seed!(12345)
        r1 = get_steady_states(
            prob,
            WarmUp(; executor=HC.SerialExecutor(), seed=UInt32(7), show_progress=false);
            sorting=NoSorting(),
            classification=NoClassification(),
        )
        @test rand() == expected_draw
        Random.seed!(99999)
        r2 = get_steady_states(
            prob,
            WarmUp(; executor=HC.SerialExecutor(), seed=UInt32(7), show_progress=false);
            sorting=NoSorting(),
            classification=NoClassification(),
        )
        @test r1.solutions == r2.solutions
    end
end

@testset "Polyhedral and Wirtinger coordinates" begin
    @testset "only_torus in quadrature coordinates" begin
        @variables α ω ω0 λ γ t x(t)
        diff_eq = DifferentialEquation(
            d(d(x, t), t) + γ * d(x, t) + ω0^2 * (1 - λ * cos(2 * ω * t)) * x + α * x^3, x
        )
        add_harmonic!(diff_eq, x, ω)
        harmonic_eq = get_harmonic_equations(diff_eq)

        fixed = OrderedDict((α => 1.0, ω0 => 1.1, λ => 0.001, γ => 0.01))
        varied = OrderedDict((ω => range(0.9, 1.1, 10),))
        result = get_steady_states(
            harmonic_eq,
            Pointwise(
                Polyhedral(; only_torus=true);
                coordinates=QuadratureCoordinates(),
                show_progress=false,
            ),
            varied,
            fixed,
        )
        @test sum(reduce(vcat, get_class(result, "stable"))) == 0
    end

    @testset "2-Duffing mixed volume reduction (81 -> 9)" begin
        @variables t x1(t) x2(t) ω ω1 ω2 γ α F J
        eq1 = d(d(x1, t), t) + γ * d(x1, t) + ω1^2 * x1 + α * x1^3 - J * x2 ~ F * cos(ω * t)
        eq2 = d(d(x2, t), t) + γ * d(x2, t) + ω2^2 * x2 + α * x2^3 - J * x1 ~ 0
        de = DifferentialEquation([eq1, eq2], [x1, x2])
        add_harmonic!(de, x1, ω)
        add_harmonic!(de, x2, ω)
        heq = get_harmonic_equations(de)

        fixed = OrderedDict(ω1 => 1.0, ω2 => 1.05, γ => 0.2, α => 1.0, F => 0.3, J => 0.2)
        varied = OrderedDict(ω => range(0.95, 1.05, 5))
        prob = HarmonicSteadyState.HomotopyContinuationProblem(heq, varied, fixed)

        p0 = randn(Random.MersenneTwister(1), ComplexF64, HC.nparameters(prob.system))
        fixed_sys = HC.fix_parameters(prob.system, p0)
        wt = HarmonicSteadyState._wirtinger_transform(prob, AutoCoordinates())
        @test length(wt.pairs) == 2
        zw_sys, used = HarmonicSteadyState._apply_wirtinger(
            fixed_sys, wt, AutoCoordinates()
        )
        @test used
        @test HC.mixed_volume(fixed_sys) == 81
        @test HC.mixed_volume(zw_sys) == 9

        res_auto = get_steady_states(
            prob, WarmUp(Polyhedral(); seed=UInt32(1), show_progress=false)
        )
        res_quad = get_steady_states(
            prob,
            WarmUp(
                Polyhedral();
                coordinates=QuadratureCoordinates(),
                seed=UInt32(1),
                show_progress=false,
            ),
        )
        res_pw = get_steady_states(
            prob, Pointwise(Polyhedral(); seed=UInt32(1), show_progress=false)
        )
        @test length(res_auto.solutions[1]) == 9
        @test length(res_quad.solutions[1]) == 9
        @test length(res_pw.solutions[1]) == 9
        @test sum(reduce(vcat, get_class(res_auto, "stable"))) ==
            sum(reduce(vcat, get_class(res_quad, "stable")))
        @test sum(reduce(vcat, get_class(res_pw, "stable"))) ==
            sum(reduce(vcat, get_class(res_quad, "stable")))
    end

    @testset "2-KPO mixed volume reduction (80 -> 24)" begin
        @variables t x1(t) x2(t) ω ω0 γ α λ J
        eq1 =
            d(d(x1, t), t) +
            γ * d(x1, t) +
            ω0^2 * (1 - λ * cos(2 * ω * t)) * x1 +
            α * x1^3 - J * x2 ~ 0
        eq2 =
            d(d(x2, t), t) +
            γ * d(x2, t) +
            ω0^2 * (1 - λ * cos(2 * ω * t)) * x2 +
            α * x2^3 - J * x1 ~ 0
        de = DifferentialEquation([eq1, eq2], [x1, x2])
        add_harmonic!(de, x1, ω)
        add_harmonic!(de, x2, ω)
        heq = get_harmonic_equations(de)

        fixed = OrderedDict(ω0 => 1.0, γ => 0.2, α => 1.0, λ => 0.3, J => 0.2)
        varied = OrderedDict(ω => range(0.98, 1.02, 3))
        prob = HarmonicSteadyState.HomotopyContinuationProblem(heq, varied, fixed)

        p0 = randn(Random.MersenneTwister(1), ComplexF64, HC.nparameters(prob.system))
        fixed_sys = HC.fix_parameters(prob.system, p0)
        wt = HarmonicSteadyState._wirtinger_transform(prob, AutoCoordinates())
        zw_sys, used = HarmonicSteadyState._apply_wirtinger(
            fixed_sys, wt, AutoCoordinates()
        )
        @test used
        @test HC.mixed_volume(fixed_sys) == 80
        @test HC.mixed_volume(zw_sys) == 24

        res_kpo = get_steady_states(prob, WarmUp(; seed=UInt32(1), show_progress=false))
        @test length(res_kpo.solutions[1]) == 25
    end
end

@testset "random_start_parameters preserves zero fixed parameters" begin
    params = [[1.0, 0.0, -2.0], [3.0, 0.0, 1.0]]
    rng = Random.MersenneTwister(42)
    p0 = HarmonicSteadyState.random_start_parameters(params, rng)
    @test iszero(p0[2])
    @test !iszero(p0[1])
    @test !iszero(p0[3])
end

@testset "_check_zero! recovery, deduplication, and singularity filter" begin
    @variables u v p
    sys_reg = HC.System([u + u^3 + p, v + v^3], [u, v], [p])
    raw = [Vector{ComplexF64}[], [ComplexF64[0.0, 0.0]]]
    HarmonicSteadyState._check_zero!(raw, sys_reg, [[0.0], [0.0]], HC.SerialExecutor())
    @test length(raw[1]) == 1 && all(iszero, raw[1][1])
    @test length(raw[2]) == 1
    raw_driven = [Vector{ComplexF64}[]]
    HarmonicSteadyState._check_zero!(raw_driven, sys_reg, [[1.0]], HC.SerialExecutor())
    @test isempty(raw_driven[1])
    sys_sing = HC.System([u^2 + p, v^2], [u, v], [p])
    raw_sing = [Vector{ComplexF64}[]]
    HarmonicSteadyState._check_zero!(raw_sing, sys_sing, [[0.0]], HC.SerialExecutor())
    @test isempty(raw_sing[1])
end

@testset "Monodromy" begin
    @test @inferred(Monodromy()) isa
        Monodromy{Tuple{},typeof(HC.weighted_normal),HC.HeuristicDuplicates}
    @test @inferred(Monodromy(; group_actions=x -> -x)) isa Monodromy{<:Tuple{Function}}
    @test @inferred(WarmUp(Monodromy())) isa WarmUp{<:Monodromy}
    @test_throws ArgumentError Monodromy(Vector{ComplexF64}[], [1.0])
    @test_throws ArgumentError Monodromy([[1.0, 2.0]], ComplexF64[])
    @test_throws ArgumentError Monodromy(; target_solutions_count=0)
    @test_throws ArgumentError Monodromy(; max_loops_no_progress=-1)
    @test_throws ArgumentError WarmUp(
        Monodromy([[0.0, 0.0]], [1.0, 2.0]); start_parameters=[1.0, 2.0]
    )

    @testset "1-KPO standalone and Z2 symmetry" begin
        @variables α ω ω0 λ γ t x(t)
        de = DifferentialEquation(
            d(d(x, t), t) + γ * d(x, t) + ω0^2 * (1 - λ * cos(2 * ω * t)) * x + α * x^3, x
        )
        add_harmonic!(de, x, ω)
        heq = get_harmonic_equations(de)

        fixed = OrderedDict(α => 1.0, ω0 => 1.0, λ => 0.2, γ => 0.01)
        varied = OrderedDict(ω => range(0.95, 1.05, 5))

        res_mono = get_steady_states(
            heq,
            WarmUp(
                Monodromy(; target_solutions_count=5); seed=UInt32(1), show_progress=false
            ),
            varied,
            fixed,
        )
        @test length(res_mono.solutions[1]) == 5

        res_sym = get_steady_states(
            heq,
            WarmUp(
                Monodromy(; group_actions=x -> -x, target_solutions_count=3);
                seed=UInt32(1),
                show_progress=false,
            ),
            varied,
            fixed,
        )
        @test length(res_sym.solutions[1]) == 5
        @test sum(reduce(vcat, get_class(res_sym, "stable"))) ==
            sum(reduce(vcat, get_class(res_mono, "stable")))

        # Invalid group action must throw ArgumentError
        @test_throws ArgumentError get_steady_states(
            heq,
            WarmUp(
                Monodromy(; group_actions=x -> x .+ 1.0);
                seed=UInt32(1),
                show_progress=false,
            ),
            varied,
            fixed,
        )

        # Invalid start solution must throw ArgumentError (INVALID_STARTVALUE)
        @test_throws ArgumentError get_steady_states(
            heq,
            WarmUp(
                Monodromy([[10.0, 10.0]], [1.0, 1.0, 0.2, 0.01, 1.0]);
                seed=UInt32(1),
                show_progress=false,
            ),
            varied,
            fixed,
        )
    end

    @testset "2-KPO Z2 + swap symmetry with equal site parameters" begin
        @variables t x1(t) x2(t) ω ω1 ω2 γ α λ J
        eq1 =
            d(d(x1, t), t) +
            γ * d(x1, t) +
            ω1^2 * (1 - λ * cos(2 * ω * t)) * x1 +
            α * x1^3 - J * x2 ~ 0
        eq2 =
            d(d(x2, t), t) +
            γ * d(x2, t) +
            ω2^2 * (1 - λ * cos(2 * ω * t)) * x2 +
            α * x2^3 - J * x1 ~ 0
        de = DifferentialEquation([eq1, eq2], [x1, x2])
        add_harmonic!(de, x1, ω)
        add_harmonic!(de, x2, ω)
        heq = get_harmonic_equations(de)

        fixed = OrderedDict(ω1 => 1.0, ω2 => 1.0, γ => 0.2, α => 1.0, λ => 0.3, J => 0.2)
        varied = OrderedDict(ω => range(0.98, 1.02, 3))
        swap_12(x) = [x[3], x[4], x[1], x[2]]

        res_poly = get_steady_states(
            heq, WarmUp(Polyhedral(); seed=UInt32(1), show_progress=false), varied, fixed
        )
        res_mono = get_steady_states(
            heq,
            WarmUp(
                Monodromy(; group_actions=(x -> -x, swap_12));
                seed=UInt32(1),
                show_progress=false,
            ),
            varied,
            fixed,
        )
        @test length(res_mono.solutions[1]) == length(res_poly.solutions[1]) == 25
        @test sum(reduce(vcat, get_class(res_mono, "stable"))) ==
            sum(reduce(vcat, get_class(res_poly, "stable")))
    end

    @testset "transcendental phase parameters stay bounded" begin
        @variables Ω γ λ F θ ψ α ω t x(t)
        de = DifferentialEquation(
            d(d(x, t), t) +
            γ * d(x, t) +
            Ω^2 * (1 - λ * cos(2 * ω * t + ψ)) * x +
            α * x^3 +
            F * cos(ω * t + θ),
            x,
        )
        add_harmonic!(de, x, ω)
        heq = get_harmonic_equations(de)
        fixed = OrderedDict(
            Ω => 1.0, γ => 0.05, λ => 0.2, F => 0.05, α => 1.0, θ => 0.3, ψ => 0.4
        )
        varied = OrderedDict(ω => range(0.95, 1.05, 3))
        res = get_steady_states(
            heq,
            WarmUp(
                Monodromy(; target_solutions_count=5); seed=UInt32(1), show_progress=false
            ),
            varied,
            fixed,
        )
        @test length(res.solutions[1]) == 5
    end
end
