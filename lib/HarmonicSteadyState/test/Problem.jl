using HarmonicSteadyState
using HarmonicSteadyState: OrderedDict
using HomotopyContinuation: System, @var, evaluate
using QuestBase: NoSource
using Symbolics: Num, @variables
using Test

@testset "Problem without EOM" begin
    @var hc_x
    F = System([hc_x^2])

    @variables x y
    prob = HarmonicSteadyState.HomotopyContinuationProblem(
        [x, y],
        Num[],
        OrderedDict{Num,Vector{Float64}}(),
        OrderedDict{Num,Float64}(),
        F,
        HarmonicSteadyState.JacobianFunction(ComplexF64)(x -> x),
    )
    @test HarmonicSteadyState.source(prob) === NoSource()
    @test HarmonicSteadyState.source_type(prob) === NoSource
    @test_throws ErrorException HarmonicSteadyState.require_harmonic_equation(
        prob, "do a thing"
    )

    prob = HarmonicSteadyState.HomotopyContinuationProblem(
        [x, y], Num[], OrderedDict{Num,Vector{Float64}}(), OrderedDict{Num,Float64}(), F
    )
    @test_throws UndefRefError prob.jacobian
    @test HarmonicSteadyState.source(prob) === NoSource()
    @test HarmonicSteadyState.source_type(prob) === NoSource

    custom_J = HarmonicSteadyState.JacobianFunction(ComplexF64)(
        v -> ComplexF64[-1.0 0.0; 0.0 -1.0]
    )
    res_undef_prob = HarmonicSteadyState.Result(
        [Vector{ComplexF64}[[0.0, 0.0]]],
        OrderedDict{Num,Vector{Float64}}(),
        OrderedDict{Num,Float64}(),
        prob,
        Dict{String,Vector{BitVector}}(),
        zeros(Int64, 1),
        custom_J,
        HarmonicSteadyState.DEFAULT_SEED,
    )
    @test HarmonicSteadyState.stability_spectrum(res_undef_prob) isa
        HarmonicSteadyState.FirstOrderSpectrum
    @test HarmonicSteadyState.stability_spectrum(res_undef_prob).jacobian === custom_J
end

@testset "dictionary parameter inputs" begin
    using Symbolics: @variables, Num
    @variables u a b
    problem = HarmonicSteadyState.HomotopyContinuationProblem(
        [-u + a + b], [u], [a, b], Dict(a => Float32[1, 2]), Dict(b => 0.5)
    )
    @test problem.swept_parameters[a] == [1.0, 2.0]
    @test eltype(problem.swept_parameters[a]) == Float64
    @test problem.fixed_parameters[b] === 0.5
    result = get_steady_states(problem, Pointwise(TotalDegree(); show_progress=false))
    @test only(result.solutions[1]) ≈ [1.5]
    @test only(result.solutions[2]) ≈ [2.5]
end

@testset "Problem with self made system" begin
    using Symbolics
    @variables u1 v1 Δ F
    eqs = [Δ * u1 + F, -Δ * v1]
    vars = [u1, v1]
    pars = [Δ, F]
    fix = OrderedDict{Num,Float64}(F => 0.005)
    swept = OrderedDict{Num,Vector{Float64}}(Δ => range(0.0, 1.0; length=10))
    prob = HarmonicSteadyState.HomotopyContinuationProblem(eqs, vars, pars, swept, fix)
    @test all(string.(prob.variables) .== string.(vars))
    @test all(string.(prob.parameters) .== string.(pars))
    @test evaluate(prob.system, [2.0, 3.0], [4.0, 5.0]) ≈ [4.0 * 2.0 + 5.0, -4.0 * 3.0]
end

@testset "explicit symbol order with Unicode subscripts" begin
    using Symbolics: @variables, Num
    @variables a₂ᵣ b₁ᵢ p₁ᵣ
    problem = HarmonicSteadyState.HomotopyContinuationProblem(
        [a₂ᵣ - b₁ᵢ^2, b₁ᵢ - p₁ᵣ],
        [a₂ᵣ, b₁ᵢ],
        [p₁ᵣ],
        OrderedDict(p₁ᵣ => [1.0, 2.0]),
        OrderedDict{Num,Float64}(),
    )
    @test string.(problem.variables) == ["a₂ᵣ", "b₁ᵢ"]
    @test string.(problem.parameters) == ["p₁ᵣ"]
    result = get_steady_states(
        problem,
        Pointwise(TotalDegree(); show_progress=false);
        sorting=NoSorting(),
        classification=NoClassification(),
    )
    for (solutions, expected) in zip(result.solutions, ([1.0, 1.0], [4.0, 2.0]))
        finite = filter(solution -> all(isfinite, solution), solutions)
        @test !isempty(finite)
        @test all(solution -> isapprox(solution, expected; atol=1e-6), finite)
    end
end
