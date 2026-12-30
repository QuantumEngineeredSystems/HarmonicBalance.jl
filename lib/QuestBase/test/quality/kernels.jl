using QuestBase
using Symbolics: @variables
using SymbolicUtils: unwrap
using Test

@testset "QuestBase Kernel Inference" begin
    @variables t ω ω0 γ F α x(t)
    expr = ω0^2 * x + α * x^3 + F * cos(ω * t)
    node = unwrap(expr)
    tu = unwrap(t)

    @test @inferred(QuestBase.occurs_in(tu, node)) === true
    @test @inferred(QuestBase.is_harmonic(expr, t)) === true
    @test @inferred(QuestBase.is_polynomial(ω0^2 * x + α * x^3, [x])) === true
    @test @inferred(QuestBase.numerator_denominator(node)) isa Tuple
    @test @inferred(QuestBase.base_exponent(unwrap(x^3))) isa Tuple
    @test @inferred(QuestBase.is_negative_real(-2)) === true
    @test @inferred(QuestBase.is_negative_real(2)) === false
end
