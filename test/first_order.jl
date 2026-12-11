using HarmonicBalance
using HarmonicBalance: get_krylov_equations
using QuestBase: QuestBase, RealPart, ImaginaryPart, ZeroHarmonic
using Symbolics: Symbolics, Num, substitute
using Test

@variables t ω0 κ F ω K γ g Ωm T
@variables a(t)::Complex x(t)

residual(eq) = Symbolics.expand(eq.lhs - eq.rhs)
vanishes(x) = isequal(Num(Symbolics.expand(x)), Num(0))
# whether the equation `eq` reads `du/dT = f` up to its sign
function is_flow(eq, u, f)
    r = residual(eq)
    flow = Symbolics.expand(d(u, T) - f)
    return vanishes(r - flow) || vanishes(r + flow)
end
# the residuals of `eqs` at the slow variables `u1`, `v1`, `a1` and their zero derivatives
function evaluate(eqs, eom, values)
    vars = get_variables(eom)
    rules = Dict{Num,Any}(zip(vars, values))
    merge!(rules, Dict(d(v, T, k) => 0 for v in vars for k in 1:2))
    return [Symbolics.value(substitute(residual(eq), rules)) for eq in eqs]
end

@testset "complex resonator" begin
    kerr =
        d(a, t) ~ -im * ω0 * a - κ / 2 * a - im * K * conj(a) * a * a + F * exp(-im * ω * t)
    diff_eq = DifferentialEquation(kerr, a)
    add_harmonic!(diff_eq, a, ω)
    @variables u1(T) v1(T)
    # with z = u1 + i v1, ż = (i(ω - ω0) - κ/2 - iK|z|²) z + F
    z = u1 + im * v1
    field = (im * (ω - ω0 - K * (u1^2 + v1^2)) - κ / 2) * z + F
    expected = [real(field), imag(field)]
    for eom in (get_harmonic_equations(diff_eq), get_krylov_equations(diff_eq; order=1))
        @test [hv.kind for hv in eom.variables] == [RealPart, ImaginaryPart]
        natural = Num(only(Symbolics.arguments(Symbolics.unwrap(a.re))))
        @test all(hv -> isequal(hv.natural_variable, natural), eom.variables)
        @test all(is_flow.(eom.equations, [u1, v1], expected))
    end
end

@testset "unrotated variables" begin
    logistic = d(x, t) ~ γ * x - x^3 + F * cos(ω * t) * x
    diff_eq = DifferentialEquation(logistic, x)
    # harmonic balance would take the zero harmonic of a variable without harmonics, which
    # drops the drive
    @test_throws ArgumentError get_harmonic_equations(diff_eq)
    @test only(
        get_harmonic_equations(DifferentialEquation(d(x, t) ~ γ * x - x^3, x)).variables
    ).kind == ZeroHarmonic
    # Krylov-Bogoliubov averages it as it is, with the drive in the near-identity transformation
    for order in (1, 2)
        eom = get_krylov_equations(diff_eq; order)
        @variables a1(T)
        @test vanishes(only(eom.equations).lhs - (γ * a1 - a1^3))
        @test length(only(values(eom.ansatz))) == order
    end
    add_harmonic!(diff_eq, x, ω)
    @test_throws ErrorException get_krylov_equations(diff_eq; order=1)
end

@testset "mixed complex and second-order variables" begin
    optomechanics = [
        d(a, t) ~ -im * (ω0 - g * x) * a - κ / 2 * a + F * exp(-im * ω * t),
        d(x, t, 2) + γ * d(x, t) + Ωm^2 * x ~ g * conj(a) * a,
    ]
    diff_eq = DifferentialEquation(optomechanics, [a, x])
    add_harmonic!(diff_eq, a, ω)
    eom = get_harmonic_equations(diff_eq)
    @test [hv.kind for hv in eom.variables] == [RealPart, ImaginaryPart, ZeroHarmonic]
    # the radiation pressure g|a|² displaces the mechanics by g|z|²/Ωm²
    values = [0.3, -0.2, 0.1 * (0.3^2 + 0.2^2) / 0.5^2]
    p = Dict(g => 0.1, Ωm => 0.5, γ => 0.01, ω0 => 1.0, κ => 0.1, F => 0.0, ω => 1.0)
    residuals = substitute.(evaluate(eom.equations, eom, values), Ref(p))
    @test abs(Symbolics.value(residuals[3])) < 1e-12
end

@testset "higher and unrotated orders" begin
    @variables A
    # Kapitza: the fast drive stiffens the pendulum at third order, ẍ = -(g + A²ω²/2) x
    kapitza = DifferentialEquation(d(x, t, 2) ~ -(γ + A * ω^2 * cos(ω * t)) * x, x)
    eom = get_krylov_equations(kapitza; order=3)
    @variables a1(T) a2(T)
    @test all(is_flow.(eom.equations, [a1, a2], [a2, -(γ + A^2 * ω^2 / 2) * a1]))
    # the velocity the lowering adds is no variable of the system
    @test isequal(collect(keys(eom.ansatz)), [x])

    # an unrotated variable keeps every derivative, a rotated one none beyond the slow flow
    free = DifferentialEquation(d(x, t, 3) + d(x, t, 2) + d(x, t) + x + A * x^3 ~ 0, x)
    harmonic = get_harmonic_equations(free)
    @test vanishes(
        residual(only(harmonic.equations)) -
        (d(a1, T, 3) + d(a1, T, 2) + d(a1, T) + a1 + A * a1^3),
    )
    # its zero harmonic would drop a drive
    jerk = DifferentialEquation(
        d(x, t, 3) + d(x, t, 2) + d(x, t) + x + A * x^3 ~ F * cos(ω * t), x
    )
    @test_throws ArgumentError get_harmonic_equations(jerk)
    add_harmonic!(jerk, x, ω)
    harmonic = get_harmonic_equations(jerk)
    @test !any(
        eq -> Symbolics.hasnode(
            n -> Symbolics.is_derivative(n) && isequal(Symbolics.operation(n).x, t.val),
            Symbolics.unwrap(eq.lhs - eq.rhs),
        ),
        harmonic.equations,
    )
    @test_throws ErrorException get_krylov_equations(jerk; order=1)
end

@testset "variables that are not rotated" begin
    @variables a1(T) μ
    # the powers of the velocity of a variable that is not rotated are kept
    rayleigh = DifferentialEquation(d(x, t, 2) - μ * (1 - d(x, t)^2) * d(x, t) + x ~ 0, x)
    @test vanishes(
        residual(only(get_harmonic_equations(rayleigh).equations)) -
        (d(a1, T, 2) - μ * (1 - d(a1, T)^2) * d(a1, T) + a1),
    )
    # a zero harmonic rotates nothing, as no harmonic
    oscillator = d(x, t, 2) + γ * d(x, t) + x ~ F
    none = get_harmonic_equations(DifferentialEquation(oscillator, x))
    zero = DifferentialEquation(oscillator, x)
    add_harmonic!(zero, x, 0)
    @test vanishes(
        residual(only(get_harmonic_equations(zero).equations)) -
        residual(only(none.equations)),
    )
    @test isequal(
        get_variables(get_krylov_equations(zero; order=1)),
        get_variables(get_krylov_equations(DifferentialEquation(oscillator, x); order=1)),
    )
end
