using HarmonicBalance
using Symbolics: @variables
using Test

@testset "HarmonicBalance Kernel Inference" begin
    @variables t ω ω0 γ F α x(t)
    diff_eq = DifferentialEquation(
        d(x, t, 2) + ω0^2 * x + γ * d(x, t) + α * x^3 ~ F * cos(ω * t), x
    )
    add_harmonic!(diff_eq, x, ω)

    heq = @inferred get_harmonic_equations(diff_eq)
    @test length(heq.equations) == 2

    keq = @inferred get_krylov_equations(diff_eq; order=2)
    @test length(keq.equations) == 2
end
