using HarmonicSteadyState, Test
using HarmonicBalance

@variables ω₀ γ λ α ω t x(t)

natural_equation = d(d(x, t), t) + γ * d(x, t) + (ω₀^2 - λ * cos(2 * ω * t)) * x + α * x^3
diff_eq = DifferentialEquation(natural_equation, x)

add_harmonic!(diff_eq, x, ω);

harmonic_eq = get_harmonic_equations(diff_eq)

fixed = (ω₀ => 1.0, γ => 0.002, α => 1.0)
varied = (ω => range(0.99, 1.01, 20), λ => range(1e-6, 0.03, 20))

result_2D = get_steady_states(harmonic_eq, WarmUp(; show_progress=false), varied, fixed)

@testset "filter solutions" begin
    result = deepcopy(result_2D)
    @test length(result.solutions[1]) == 5
    filter_result!(result, "stable")
    @test length(result.solutions[1]) == 3
end

@testset "Classifying solutions" begin
    result = deepcopy(result_2D)
    filter_result!(result, "stable")
    classify_solutions!(result, "sqrt(u1^2 + v1^2) >0.0", "not_zero")
    @test sum(any.(get_class(result, "not_zero"))) == 2
end

@testset "default classification keeps all solutions" begin
    @variables F
    duffing = d(d(x, t), t) + ω₀^2 * x + α * x^3 + γ * d(x, t) - F * cos(ω * t)
    eq = DifferentialEquation(duffing, x)
    add_harmonic!(eq, x, ω)
    heq = get_harmonic_equations(eq)
    fixed = (α => 1.0, ω₀ => 1.0, F => 0.01, γ => 0.01)
    for ωs in ([1.1], [1.1, 1.1001], [1.1, 1.1001, 1.1002], [0.9])
        result = get_steady_states(
            heq, Pointwise(TotalDegree(); show_progress=false), (ω => ωs,), fixed
        )
        @test all(==(3) ∘ length, result.solutions)
    end
end

@testset "classification strategies and per-result im_tol" begin
    res_none = get_steady_states(
        harmonic_eq,
        WarmUp(; show_progress=false),
        varied,
        fixed;
        classification=NoClassification(),
    )
    @test isempty(res_none.classes)
    @test res_none.im_tol == HarmonicSteadyState.DEFAULT_IM_TOL
    classify_solutions!(res_none, DefaultClassification(; im_tol=1e-4))
    @test res_none.im_tol == 1e-4
    @test haskey(res_none.classes, "physical")
    @test haskey(res_none.classes, "stable")

    res_custom = get_steady_states(
        harmonic_eq,
        WarmUp(; show_progress=false),
        varied,
        fixed;
        classification=DefaultClassification(; im_tol=1e-5),
    )
    @test res_custom.im_tol == 1e-5
end
