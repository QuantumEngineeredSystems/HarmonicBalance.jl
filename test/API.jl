using HarmonicBalance
using HarmonicBalance: OrderedDict
using QuestBase: QuestBase
using Test

@testset "Equation{Vector}" begin
    # define equation of motion
    @variables ω1, ω2, t, ω, F, γ, α1, α2, k, x(t), y(t)
    rhs = [
        d(x, t, 2) + ω1^2 * x + γ * d(x, t) + α1 * x^3 - k * y,
        d(d(y, t), t) + ω2^2 * y + γ * d(y, t) + α2 * y^3 - k * x,
    ]
    eqs = rhs .~ [F * cos(ω * t), 0]

    @test eqs != (rhs ~ [F * cos(ω * t), 0])
    @test eqs == (rhs .~ [F * cos(ω * t), 0])
    @test_throws ArgumentError DifferentialEquation(rhs ~ [F * cos(ω * t), 0], [x, y])
end

@testset "variable without harmonics" begin
    @variables Ω γ λ F x θ η α ω0 ω t T ψ
    @variables x(t) y(t)

    natural_equation = [
        d(d(x, t), t) + γ * d(x, t) + Ω^2 * x + α * x^3 ~ F * cos(ω * t),
        d(d(y, t), t) + γ * d(y, t) + Ω^2 * y + α * y^3 ~ 0,
    ]
    dEOM = DifferentialEquation(natural_equation, [x, y])

    # a variable without harmonics is not rotated: harmonic balance takes its zero harmonic,
    # which would drop the drive of x
    @test_throws ArgumentError get_harmonic_equations(dEOM)

    add_harmonic!(dEOM, x, ω)
    @test [hv.kind for hv in get_harmonic_equations(dEOM).variables] == [QuestBase.CosineQuadrature, QuestBase.SineQuadrature, QuestBase.ZeroHarmonic]
end

@testset "explicit harmonic equation Jacobian is opt-in" begin
    using QuestBase: has_nan
    @variables ω1, t, ω, F, γ, λ, x(t), y(t)
    eqs = [d(x, t, 2) + (ω1^2 - λ * cos(2 * ω * t)) * x + γ * d(x, t)]
    diff_eq = DifferentialEquation(eqs, [x])

    add_harmonic!(diff_eq, x, ω)
    @test has_nan(get_harmonic_equations(diff_eq).jacobian)
    harmonic_eq = get_harmonic_equations(diff_eq; explicit_jacobian=false)
    @test has_nan(harmonic_eq.jacobian)
    explicit_eq = get_harmonic_equations(diff_eq; explicit_jacobian=true)
    @test !has_nan(explicit_eq.jacobian)
    @test isequal(explicit_eq.jacobian, HarmonicBalance.get_Jacobian(harmonic_eq))
    @test_throws MethodError get_harmonic_equations(diff_eq; jacobian=true)

    # with the second derivatives, the Jacobian is that of the lowered first-order flow
    @test size(HarmonicBalance.get_Jacobian(get_harmonic_equations(diff_eq; degree=3))) ==
        (4, 4)
    @test_throws ArgumentError get_harmonic_equations(
        diff_eq; degree=3, explicit_jacobian=true
    )
end
