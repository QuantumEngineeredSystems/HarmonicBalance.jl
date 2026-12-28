
using Test
using Symbolics
using OrderedCollections
using QuestBase:
    d,
    derivative_order,
    natural_variable,
    natural_variables,
    DifferentialEquation,
    @eqtest,
    get_variables,
    is_harmonic,
    get_independent_variables,
    add_harmonic!,
    rearrange_standard,
    rearrange_standard!,
    get_equations,
    is_rearranged_standard,
    rearrange,
    substitute_all,
    remove_brackets,
    declare_variables,
    placeholder_jacobian,
    has_probe,
    get_all_terms

# Setup common variables
@variables t x(t) y(t) ω0 ω F k

@testset "Constructor Tests" begin
    # Single equation constructor
    diff_eq1 = DifferentialEquation(d(x, t, 2) + ω0^2 * x ~ F * cos(ω * t), x)
    @test length(diff_eq1.equations) == 1
    @test !has_probe(diff_eq1)
    @eqtest first(keys(diff_eq1.equations)) == x

    # Multiple equations constructor
    eqs =
        [d(x, t, 2) + ω0^2 * x - k * y, d(y, t, 2) + ω0^2 * y - k * x] .~
        [F * cos(ω * t), 0]
    vars = [x, y]
    diff_eq2 = DifferentialEquation(eqs, vars)
    @test length(diff_eq2.equations) == 2
    @eqtest collect(keys(diff_eq2.equations)) == vars

    # Expression to equation constructor
    expr = d(x, t, 2) + ω0^2 * x
    diff_eq3 = DifferentialEquation(expr, x)
    @test length(diff_eq3.equations) == 1
    @test isequal(Num(diff_eq3.equations[x].rhs), Num(0))

    # Test empty constructor
    diff = DifferentialEquation()
    @test isempty(diff.equations)
    @test isempty(diff.harmonics)
end

@testset "Helper Functions" begin
    diff_eq = DifferentialEquation(d(x, t, 2) + ω0^2 * x ~ F * cos(ω * t), x)

    # Test get_variables
    @eqtest get_variables(diff_eq) == [x]

    # Test is_harmonic
    @test is_harmonic(diff_eq, t)

    # Test get_independent_variables
    @eqtest [t] == get_independent_variables(diff_eq)
end

@testset "Harmonic Manipulation" begin
    diff_eq = DifferentialEquation(d(x, t, 2) + ω0^2 * x ~ F * cos(ω * t), x)

    # Test add_harmonic!
    @test isempty(diff_eq.harmonics[x])
    add_harmonic!(diff_eq, x, ω)
    @eqtest ω == first(diff_eq.harmonics[x])
end

@testset "Equation Rearrangement" begin
    diff_eq = DifferentialEquation(d(x, t, 2) + ω0^2 * x ~ F * cos(ω * t), x)

    # Test is_rearranged_standard
    @test !is_rearranged_standard(diff_eq)

    # The non-mutating form leaves its input untouched
    standard = rearrange_standard(diff_eq)
    @test is_rearranged_standard(standard)
    @test !is_rearranged_standard(diff_eq)

    # Test rearrange_standard!, which returns the mutated system
    @test rearrange_standard!(diff_eq) === diff_eq
    @test is_rearranged_standard(diff_eq)
    @eqtest get_equations(diff_eq) == get_equations(standard)

    # Test rearrange
    new_eq = rearrange(diff_eq, [x])
    @test new_eq !== diff_eq  # Should be a new instance
    @eqtest new_eq != diff_eq
end

@testset "State-dependent derivative mass matrix" begin
    @variables α β μ γx γy kx ky Fx Fy
    ẍ = d(x, t, 2)
    ÿ = d(y, t, 2)
    ẋ = d(x, t)
    ẏ = d(y, t)

    m11 = 1 + α * x^2
    m12 = μ * x
    m21 = μ * y
    m22 = 1 + β * y^2
    force_x = Fx * cos(ω * t) - γx * ẋ - kx * x
    force_y = Fy * sin(ω * t) - γy * ẏ - ky * y
    equations = [m11 * ẍ + m12 * ÿ ~ force_x, m21 * ẍ + m22 * ÿ ~ force_y]
    system = DifferentialEquation(equations, [x, y])

    rearrange_standard!(system)
    rearranged = collect(values(system.equations))
    determinant = m11 * m22 - m12 * m21

    @eqtest rearranged[1].lhs == ẍ
    @eqtest rearranged[2].lhs == ÿ
    @eqtest rearranged[1].rhs ==
        Symbolics.expand(m22 * force_x - m12 * force_y) / Symbolics.expand(determinant)
    @eqtest rearranged[2].rhs ==
        Symbolics.expand(m11 * force_y - m21 * force_x) / Symbolics.expand(determinant)
end

@testset "Error Cases" begin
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
        @test_throws ArgumentError DifferentialEquation([rhs[1]] ~ [F * cos(ω * t)], [x, y])
    end

    # Test invalid equation format
    @test_throws ArgumentError DifferentialEquation([d(x, t, 2) ~ F * cos(ω * t)], [x, y])
end

@testset "complex and first-order variables" begin
    @variables t Δ κ g F γ ω0 ω
    @variables a(t)::Complex x(t)
    # a cavity a, complex and of first order, drives a mechanical x, real and of second order
    eqs = [
        d(a, t) ~ -im * Δ * a - κ / 2 * a - im * g * a * x + F,
        d(x, t, 2) + γ * d(x, t) + ω0^2 * x ~ g * conj(a) * a,
    ]
    diff_eq = DifferentialEquation(eqs, [a, x])
    aᵣ, aᵢ = only(values(diff_eq.complex_variables))
    @test isequal(get_variables(diff_eq), [aᵣ, aᵢ, x])
    @eqtest diff_eq.equations[aᵣ].rhs == F + Δ * aᵢ - κ / 2 * aᵣ + g * aᵢ * x
    @eqtest diff_eq.equations[x].rhs == g * aᵣ^2 + g * aᵢ^2

    # each variable in standard form for its highest order in the system
    @test [derivative_order(diff_eq, v) for v in get_variables(diff_eq)] == [1, 1, 2]
    @test isequal(
        [eq.lhs for eq in values(rearrange_standard(diff_eq).equations)],
        [d(aᵣ, t), d(aᵢ, t), d(x, t, 2)],
    )
    @test is_rearranged_standard(rearrange_standard(diff_eq))

    # a complex variable carries its harmonics as a natural variable, not by its parts
    natural = natural_variable(a)
    @test isequal(natural_variables(diff_eq), [natural, x])
    add_harmonic!(diff_eq, a, ω)
    @test isequal(collect(diff_eq.harmonics[natural]), [ω])
    @test_throws ArgumentError add_harmonic!(diff_eq, aᵣ, ω)
    @test isequal(copy(diff_eq).complex_variables, diff_eq.complex_variables)

    # a real variable cannot have an imaginary equation
    @test_throws ArgumentError DifferentialEquation([d(x, t) ~ im * x], [x])

    # the parts of a complex variable carry its derivatives of any order
    jerk = DifferentialEquation(d(a, t, 3) ~ -im * a, a)
    @test derivative_order(jerk, aᵣ) == 3
    @test isequal(
        [eq.lhs for eq in values(rearrange_standard(jerk).equations)],
        [d(aᵣ, t, 3), d(aᵢ, t, 3)],
    )

    # the order of a variable counts its derivatives in every equation, such as in the
    # Schrödinger form, whose real part holds the derivative of the imaginary part
    schrodinger = rearrange_standard(DifferentialEquation(im * d(a, t) ~ Δ * a, a))
    @test isequal([eq.lhs for eq in values(schrodinger.equations)], [d(aᵣ, t), d(aᵢ, t)])
    @eqtest schrodinger.equations[aᵣ].rhs == Δ * aᵢ
    crossed = DifferentialEquation([d(y, t, 2) + x ~ 0, d(x, t, 2) + y ~ 0], [x, y])
    @test isequal(
        [eq.lhs for eq in values(rearrange_standard(crossed).equations)],
        [d(x, t, 2), d(y, t, 2)],
    )

    # a real force written with complex exponentials is real
    coupled = [
        d(x, t, 2) + x ~ g * (exp(im * ω * t) * a + exp(-im * ω * t) * conj(a)),
        d(a, t) ~ -im * Δ * a,
    ]
    @test haskey(DifferentialEquation(coupled, [x, a]).equations, x)
end
