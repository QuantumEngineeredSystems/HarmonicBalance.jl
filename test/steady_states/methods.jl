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
    @test @inferred(WarmUp()) isa WarmUp{HC.TotalDegree}
    @test @inferred(WarmUp(Polyhedral())) isa WarmUp{HC.Polyhedral}
    @test @inferred(WarmUp(; warm_up_method=Polyhedral())) isa WarmUp{HC.Polyhedral}
    @test @inferred(WarmUp(; start_parameters=[1, 2, 3])) isa WarmUp{HC.TotalDegree}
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
            WarmUp();
            executor=HC.SerialExecutor(),
            seed=UInt32(7),
            show_progress=false,
            sorting=:none,
            classify_default=false,
        )
        @test rand() == expected_draw
        Random.seed!(99999)
        r2 = get_steady_states(
            prob,
            WarmUp();
            executor=HC.SerialExecutor(),
            seed=UInt32(7),
            show_progress=false,
            sorting=:none,
            classify_default=false,
        )
        @test r1.solutions == r2.solutions
    end
end

@testset "Polyhedral" begin
    @variables α ω ω0 λ γ t x(t)
    diff_eq = DifferentialEquation(
        d(d(x, t), t) + γ * d(x, t) + ω0^2 * (1 - λ * cos(2 * ω * t)) * x + α * x^3, x
    )
    add_harmonic!(diff_eq, x, ω)
    harmonic_eq = get_harmonic_equations(diff_eq)

    fixed = OrderedDict((α => 1.0, ω0 => 1.1, λ => 0.001, γ => 0.01))
    varied = OrderedDict((ω => range(0.9, 1.1, 10),))
    result = get_steady_states(
        harmonic_eq, Polyhedral(; only_torus=true), varied, fixed; show_progress=false
    )
    @test sum(reduce(vcat, get_class(result, "stable"))) == 0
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
    # Exact regular zero root at p = 0: recovered when missing, not duplicated when present
    raw = [Vector{ComplexF64}[], [ComplexF64[0.0, 0.0]]]
    HarmonicSteadyState._check_zero!(raw, sys_reg, [[0.0], [0.0]], HC.SerialExecutor())
    @test length(raw[1]) == 1 && all(iszero, raw[1][1])
    @test length(raw[2]) == 1
    # Driven (p = 1.0): origin is not a root
    raw_driven = [Vector{ComplexF64}[]]
    HarmonicSteadyState._check_zero!(raw_driven, sys_reg, [[1.0]], HC.SerialExecutor())
    @test isempty(raw_driven[1])
    # Singular zero root (J(0) = 0): rejected
    sys_sing = HC.System([u^2 + p, v^2], [u, v], [p])
    raw_sing = [Vector{ComplexF64}[]]
    HarmonicSteadyState._check_zero!(raw_sing, sys_sing, [[0.0]], HC.SerialExecutor())
    @test isempty(raw_sing[1])
end
