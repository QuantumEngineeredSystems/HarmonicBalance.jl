using HarmonicBalance
using HarmonicBalance: get_krylov_equations
using QuestBase: QuestBase
using Random: Random
using Symbolics: Symbolics, Num, substitute
using Test

# Regression for the Symbolics 7 slow-flow bug. `trig_reduce` linearises the
# numerator of the averaged fraction but the exponential round-trip never reached
# the denominator, so the Pythagorean identity cos(ωt)² + sin(ωt)² survived there.
# `get_independent` then treated the whole fraction as time-dependent and returned
# 0, collapsing every slow-flow equation to `0 ~ d/dT`. `get_krylov_equations` was
# untested, so HB Tests stayed green. The fix lives in QuestBase's `trig_reduce`
# (denominator reduction); these integration tests guard the HB-facing behaviour.
function assert_nondegenerate(eom)
    @test length(eom.equations) == 2
    vars = Set(Symbolics.unwrap.(get_variables(eom)))
    for eq in eom.equations
        field = Symbolics.expand(Symbolics.unwrap(eq.lhs))
        # the slow-flow field must not have averaged away to 0 …
        # (`iszero` on a Num returns a symbolic `expr == 0`, so compare structurally)
        @test !isequal(field, 0)
        # … and must genuinely depend on the harmonic variables u1(T), v1(T)
        @test !isempty(intersect(Set(Symbolics.get_variables(field)), vars))
    end
end

@testset "damped driven oscillator" begin
    @variables t x(t) ω0 ω F γ
    diff_eom = DifferentialEquation(d(x, t, 2) + γ * d(x, t) + ω0^2 * x ~ F * cos(ω * t), x)
    add_harmonic!(diff_eom, x, ω)

    @testset "order $order" for order in (1, 2)
        assert_nondegenerate(get_krylov_equations(diff_eom; order=order))
    end
end

@testset "driven parametron with nonlinear damping (benchmark system)" begin
    # The benchmark-suite system: the η·ẋ·x² term makes the order-2 expressions
    # large enough that, without collapsing cos²+sin² in the equation denominators
    # first, averaging the Gₜ = Fₜ′·D₁ products runs for hours instead of seconds
    # (this is what stalled the Benchmark Tracking CI job).
    @variables ω₀ γ λ F η α ω t x(t)
    natural_equation =
        d(d(x, t), t) +
        γ * d(x, t) +
        (ω₀^2 - λ * cos(2 * ω * t)) * x +
        α * x^3 +
        η * d(x, t) * x^2
    diff_eom = DifferentialEquation(natural_equation + F * cos(ω * t), x)
    add_harmonic!(diff_eom, x, ω)
    assert_nondegenerate(get_krylov_equations(diff_eom; order=2))
end

@testset "commensurate frequencies (issue #251)" begin
    # `van_der_Pol` used to pick a single frequency off the front of the harmonics
    # dict and build the ansatz with it for *every* natural variable, so a system
    # with x at ω and y at 3ω got y = u2*cos(ωt) + v2*sin(ωt) and the whole 3ω
    # sector came out wrong. Each variable must rotate at its own harmonic.
    @variables t x(t) y(t) ω0 ω F α J
    eq1 = d(d(x, t), t) + ω0^2 * x + α * x^3 ~ F * cos(ω * t) + J * y
    eq2 = d(d(y, t), t) + ω0^2 * y + α * y^3 ~ F * cos(ω * t) + J * x
    diff_eom = DifferentialEquation([eq1, eq2], [x, y])
    add_harmonic!(diff_eom, x, ω)
    add_harmonic!(diff_eom, y, 3 * ω)

    krylov_eq = get_krylov_equations(diff_eom; order=1)
    rearranged = HarmonicBalance.rearrange_standard(get_harmonic_equations(diff_eom))

    # the ansatz itself must carry the two distinct harmonics
    @test Set(Symbolics.unwrap.(getfield.(krylov_eq.variables, :ω))) ==
        Set(Symbolics.unwrap.([ω, ω, 3 * ω, 3 * ω]))

    # to first order, KB and harmonic balance give the same slow flow
    lhss = [
        QuestBase.expand_fraction.(getfield.(eom.equations, :lhs)) for
        eom in (krylov_eq, rearranged)
    ]
    symbols = unique(
        reduce(vcat, [collect(Symbolics.get_variables(e)) for e in reduce(vcat, lhss)])
    )
    rng = Random.MersenneTwister(0x8f88209c)
    for _ in 1:3
        # keep the sample away from 0 so no denominator blows up
        subs = Dict(symbols .=> rand(rng, length(symbols)) .+ 0.5)
        for (k, h) in zip(lhss...)
            residual = Symbolics.value(substitute(k, subs) - substitute(h, subs))
            @test Float64(residual) ≈ 0.0 atol = 1e-10
        end
    end
end

@testset "three-wave mixing (large order-2 expressions)" begin
    # The example that exposed the bug: quadratic + cubic nonlinearity driven at 2ω.
    # Its order-2 equations are large enough that a naive `simplify`-the-whole-thing
    # fix sends the associative-commutative term matcher into a combinatorial
    # blow-up, so this also guards against reintroducing that hang.
    @variables β α ω ω0 F γ t x(t)
    diff_eom = DifferentialEquation(
        d(x, t, 2) + ω0^2 * x + β * x^2 + α * x^3 + γ * d(x, t) ~ F * cos(2ω * t), x
    )
    add_harmonic!(diff_eom, x, ω)
    assert_nondegenerate(get_krylov_equations(diff_eom; order=2))
end

@testset "arbitrary order: detuned harmonic oscillator" begin
    # The ansatz rotates at ω while the oscillator rotates at ω₀ = √(ω² + δ), so the
    # exact slow flow turns (u, v) at the rate ω₀ - ω. Averaging to order N must give
    # its Taylor series in δ to that order, a rate times v in du/dT and minus it in dv/dT.
    @variables t x(t) δ ω
    diff_eom = DifferentialEquation(d(x, t, 2) + (ω^2 + δ) * x ~ 0, x)
    add_harmonic!(diff_eom, x, ω)
    taylor = [1 // 2, -1 // 8, 1 // 16, -5 // 128]
    @testset "order $order" for order in 1:4
        eom = get_krylov_equations(diff_eom; order)
        u, v = get_variables(eom)
        rate = sum(taylor[n] * δ^n / ω^(2n - 1) for n in 1:order)
        expected = [rate * v, -rate * u]
        # exact rational arithmetic, any wrong coefficient leaves a nonzero residual
        point = Dict(δ => 3 // 7, ω => 5 // 3, u => 2 // 1, v => -1 // 3)
        for (eq, e) in zip(eom.equations, expected)
            @test Symbolics.value(substitute(eq.lhs - e, point)) == 0
        end
    end
end

@testset "arbitrary order: purely oscillating field averages to zero" begin
    # h(x) cos(ωt) is the derivative of a periodic function, a near-identity change of
    # variables removes it at every order
    @variables X1 X2 ω τ
    field = Num[(X1 ^ 2 + X2) * cos(ω * τ), (X1 * X2 - X2 ^ 3) * cos(ω * τ)]
    @testset "order $order" for order in 1:4
        averaged = HarmonicBalance.lie_transform_average(field, Num[X1, X2], τ, order)
        @test all(g -> isequal(Symbolics.expand(g), 0), averaged)
    end
end

@testset "ansatz of the natural variable" begin
    @variables t x(t) ω0 α ω
    diff_eq = DifferentialEquation(d(x, t, 2) + ω0^2 * x + α * x^3 ~ 0, x)
    add_harmonic!(diff_eq, x, ω)

    # to first order, the natural variable is the harmonic ansatz itself
    eom = get_krylov_equations(diff_eq; order=1)
    u, v = get_variables(eom)
    terms = only(values(eom.ansatz))
    @test isequal(sum(c -> c.cosine, terms), u)
    @test isequal(sum(c -> c.sine, terms), v)

    # to second order, x³ generates the third harmonic α u³ / (32 ω²) cos(3ωt)
    eom = get_krylov_equations(diff_eq; order=2)
    u, v = get_variables(eom)
    third = only(
        filter(
            c -> isequal(Symbolics.expand(c.frequency - 3ω), 0), only(values(eom.ansatz))
        ),
    )
    @test isequal(
        Symbolics.simplify(substitute(third.cosine, v => 0) - α * u^3 / (32ω^2)), 0
    )
end

@testset "frames of variables of any order" begin
    # one amplitude per state; the averaged flow of a linear system vanishes at its exact
    # steady state
    @variables t ω ω0 ω1 ω2 γ F G c k α y(t) b(t)::Complex
    flow(eom, values) = [
        Float64(Symbolics.value(substitute(eq.lhs, values; fold=Val(true)))) for
        eq in eom.equations
    ]
    amplitudes(eom, values) = Dict(get_variables(eom) .=> values)
    fourth = DifferentialEquation(
        d(y, t, 4) + (ω1^2 + ω2^2) * d(y, t, 2) + γ * d(y, t) + ω1^2 * ω2^2 * y ~
        F * cos(ω * t),
        y,
    )
    add_harmonic!(fourth, y, [ω, 3ω])
    eom = get_krylov_equations(fourth; order=1)
    response = 0.1 / (0.7^4 - 5 * 0.7^2 + 4 + 0.01im * 0.7)
    values = merge(
        Dict(ω => 0.7, ω1 => 1.0, ω2 => 2.0, γ => 0.01, F => 0.1),
        amplitudes(eom, [real(response), -imag(response), 0, 0]),
    )
    @test all(x -> abs(x) < 1e-12, flow(eom, values))

    # a complex oscillator rotates both ways
    complex = DifferentialEquation(d(b, t, 2) + γ * d(b, t) + ω0^2 * b ~ F * cos(ω * t), b)
    add_harmonic!(complex, b, [ω, -ω])
    eom = get_krylov_equations(complex; order=1)
    z₊, z₋ = 0.05 / (0.19 - 0.045im), 0.05 / (0.19 + 0.045im)
    values = merge(
        Dict(ω => 0.9, ω0 => 1.0, γ => 0.05, F => 0.1),
        amplitudes(eom, [real(z₊), imag(z₊), real(z₋), imag(z₋)]),
    )
    @test all(x -> abs(x) < 1e-12, flow(eom, values))

    # an odd order takes the zero harmonic
    third = DifferentialEquation(
        d(y, t, 3) + c * d(y, t, 2) + ω0^2 * d(y, t) + k * y ~ F * cos(ω * t) + G, y
    )
    add_harmonic!(third, y, [0, ω])
    eom = get_krylov_equations(third; order=1)
    response = 0.1 / ((1.3im)^3 + 0.2 * (1.3im)^2 + 1.3im + 0.5)
    values = merge(
        Dict(ω => 1.3, c => 0.2, ω0 => 1.0, k => 0.5, F => 0.1, G => 0.05),
        amplitudes(eom, [0.1, real(response), -imag(response)]),
    )
    @test all(x -> abs(x) < 1e-12, flow(eom, values))

    # at first order, averaging has the steady state of harmonic balance
    nonlinear = DifferentialEquation(
        d(y, t, 4) + (ω1^2 + ω2^2) * d(y, t, 2) + γ * d(y, t) + ω1^2 * ω2^2 * y + α * y^3 ~
        F * cos(ω * t),
        y,
    )
    add_harmonic!(nonlinear, y, [ω, 3ω])
    averaged = get_krylov_equations(nonlinear; order=1)
    values = merge(
        Dict(ω => 0.7, ω1 => 1.0, ω2 => 2.0, γ => 0.01, F => 0.1, α => 0.5),
        amplitudes(averaged, [0.05582551, 0.00021816, -1.552e-5, -4.1e-7]),
    )
    @test all(x -> abs(x) < 1e-7, flow(averaged, values))

    # a frame needs as many amplitudes as states
    oscillator = DifferentialEquation(d(y, t, 2) + y ~ 0, y)
    add_harmonic!(oscillator, y, [0, ω])
    @test_throws ErrorException get_krylov_equations(oscillator; order=1)
    one_way = DifferentialEquation(d(b, t, 2) + b ~ 0, b)
    add_harmonic!(one_way, b, ω)
    @test_throws ErrorException get_krylov_equations(one_way; order=1)
end

@testset "last_order of higher-order Krylov-Bogoliubov equations" begin
    @variables t x(t) ω0 α γ F ω
    diff_eq = DifferentialEquation(
        d(x, t, 2) + γ * d(x, t) + ω0^2 * x + α * x^3 ~ F * cos(ω * t), x
    )
    add_harmonic!(diff_eq, x, ω)

    eom1 = get_krylov_equations(diff_eq; order=1)
    eom2 = get_krylov_equations(diff_eq; order=2)
    eom3 = get_krylov_equations(diff_eq; order=3)

    @test isempty(eom1.last_order)
    @test length(eom2.last_order) == 2
    @test length(eom3.last_order) == 2

    u, v = get_variables(eom1)
    point = Dict(ω0 => 1.0, α => 1.0, γ => 0.01, F => 0.05, ω => 1.3, u => 0.7, v => -0.4)
    for (prev, cur) in ((eom1, eom2), (eom2, eom3))
        for i in 1:2
            diff_val = Symbolics.value(
                substitute(cur.equations[i].lhs - prev.equations[i].lhs, point)
            )
            last_val = Symbolics.value(substitute(cur.last_order[i], point))
            @test diff_val ≈ last_val atol = 1e-12
        end
    end
end
