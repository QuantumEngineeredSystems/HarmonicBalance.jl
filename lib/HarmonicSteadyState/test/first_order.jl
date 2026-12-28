using HarmonicBalance
using HarmonicSteadyState
using HarmonicSteadyState: to_lab_frame
using LinearAlgebra: eigvals
using OrdinaryDiffEqTsit5: ODEProblem, Tsit5, solve
using Test

@variables t ω0 κ F ω K g Ωm γ μ ω_lc
@variables a(t)::Complex x(t)

@testset "Kerr resonator" begin
    kerr =
        d(a, t) ~ -im * ω0 * a - κ / 2 * a - im * K * conj(a) * a * a - im * F * cos(ω * t)
    diff_eq = DifferentialEquation(kerr, a)
    add_harmonic!(diff_eq, a, ω)
    fixed = (ω0 => 1.0, κ => 0.1, K => 0.05, F => 0.1)
    f(z, p, τ) = -im * z - 0.05z - im * 0.05 * abs2(z) * z - im * 0.1 * cos(1.05τ)
    period = 2π / 1.05
    times = range(0, period, 50)
    # the counter-rotating half of the drive enters Krylov-Bogoliubov at second order
    @testset "$label" for (label, eom, tolerance) in (
        ("harmonic balance", get_harmonic_equations(diff_eq), 0.05),
        ("Krylov-Bogoliubov", get_krylov_equations(diff_eq; order=2), 5e-3),
    )
        result = get_steady_states(eom, WarmUp(; show_progress=false), ω => [1.05], fixed)
        branch = argmin(b -> abs(result.solutions[1][b][1]), eachindex(result.solutions[1]))
        trace = to_lab_frame(result, a, times; index=1, branch)
        @test eltype(trace) == ComplexF64
        sol = solve(
            ODEProblem(f, trace[1], (0.0, 120period)), Tsit5(); abstol=1e-10, reltol=1e-10
        )
        @test maximum(abs, [sol(τ + 119period) for τ in times] .- trace) < tolerance
        velocity = to_lab_frame(result, d(a, t), times; index=1, branch)
        @test maximum(abs, velocity .- f.(trace, nothing, times)) < 2tolerance
    end

    @testset "linear susceptibility" begin
        linear = (ω0 => 1.0, κ => 0.1, K => 0.0, F => 0.1)
        Ω_range = [0.9, 1.0, 1.1]
        exact = 1 ./ (0.05 .- im .* (Ω_range .- 1.0))
        for eom in (get_harmonic_equations(diff_eq), get_krylov_equations(diff_eq; order=1))
            result = get_steady_states(
                eom, WarmUp(; show_progress=false), ω => [1.05], linear
            )
            χ = get_susceptibility(result, a, 1, LabFrame(); Ω_range)
            @test vec(χ) ≈ exact
        end
    end
end

@testset "optomechanical stability" begin
    optomechanics = [
        d(a, t) ~ -im * (ω0 - g * x) * a - κ / 2 * a - im * F * exp(-im * ω * t),
        d(x, t, 2) + γ * d(x, t) + Ωm^2 * x ~ g * conj(a) * a,
    ]
    diff_eq = DifferentialEquation(optomechanics, [a, x])
    add_harmonic!(diff_eq, a, ω)
    # the mechanics is not rotated, so it keeps its second derivative and its own oscillation
    eom = get_harmonic_equations(diff_eq)
    ωs = range(0.9, 1.5, 13)
    result = get_steady_states(
        eom,
        WarmUp(; show_progress=false),
        ω => ωs,
        (ω0 => 1.0, κ => 0.1, F => 0.3, g => 0.1, Ωm => 0.3, γ => 0.01),
    )
    # in the frame of the drive the equations are autonomous, with an exact Jacobian
    function stable(s, ωd)
        zr, zi, X = real.(s)
        Δ = ωd - 1.0 + 0.1X
        J = [
            -0.05 -Δ -0.1zi 0
            Δ -0.05 0.1zr 0
            0 0 0 1
            0.2zr 0.2zi -0.09 -0.01
        ]
        return maximum(real, eigvals(J)) < 0
    end
    for (i, ωd) in enumerate(ωs), (b, s) in enumerate(result.solutions[i])
        result.classes["physical"][i][b] || continue
        @test result.classes["stable"][i][b] == stable(s, ωd)
    end
end

@testset "complex van der Pol limit cycle" begin
    diff_eq = DifferentialEquation(d(a, t) ~ (μ - conj(a) * a) * a - im * ω0 * a, a)
    add_harmonic!(diff_eq, a, ω_lc)
    eom = get_harmonic_equations(diff_eq)
    result = get_limit_cycles(
        eom, WarmUp(; show_progress=false), μ => [0.5, 1.0], (ω0 => 1.3,), ω_lc
    )
    for (μ_value, solutions) in zip([0.5, 1.0], result.solutions), s in solutions
        @test real(s[1]) ≈ 1.3
        @test abs(s[2]) ≈ sqrt(μ_value)
    end
    # the ansatz rotates at the frequency of the cycle, with its phase fixed
    trace = to_lab_frame(result, a, [0.0, 1.0]; index=2, branch=1)
    @test abs.(trace) ≈ [1.0, 1.0]
    @test trace[2] ≈ trace[1] * cis(-1.3)
end

@testset "limit cycle with second derivatives" begin
    vdp = DifferentialEquation(d(x, t, 2) - μ * (1 - x^2) * d(x, t) + x ~ 0, x)
    add_harmonic!(vdp, x, [ω_lc, 3ω_lc])
    eom = get_harmonic_equations(vdp; degree=3)
    result = get_limit_cycles(eom, WarmUp(; show_progress=false), μ => [0.3, 0.5], (), ω_lc)
    spectrum = HarmonicSteadyState.stability_spectrum(result)
    @test spectrum isa HarmonicSteadyState.PolynomialSpectrum
    # the phase mode and the decay of the amplitude, whose rate the period average of
    # μ(1 - x²) gives along the cycle of the full equation
    for (i, (μ_value, decay)) in enumerate(((0.3, -0.30178), (0.5, -0.50704)))
        branch = findfirst(cycle -> cycle[i], get_class(result, "unique_cycle"))
        exponents = sort(real.(spectrum([real.(result.solutions[i][branch]); μ_value])))
        @test exponents ≈ [decay, 0.0] atol = 1e-3
        @test get_class(result, "stable")[branch][i]
    end
end

@testset "third-order equation" begin
    @variables c
    # x⁽³⁾ + 2ẍ + 2ẋ + x = 0 decays with the exponents -1 and (-1 ± i√3)/2
    jerk = DifferentialEquation(d(x, t, 3) + 2d(x, t, 2) + 2d(x, t) + x + c * x^3 ~ 0, x)
    result = get_steady_states(
        get_harmonic_equations(jerk), WarmUp(; show_progress=false), c => [1.0], ()
    )
    spectrum = HarmonicSteadyState.stability_spectrum(result)
    @test spectrum isa HarmonicSteadyState.PolynomialSpectrum
    # the spectrum takes the solution and the swept parameter `c`
    exponents = sort(spectrum([0.0, 1.0]); by=imag)
    @test exponents ≈ [(-1 - im * sqrt(3)) / 2, -1, (-1 + im * sqrt(3)) / 2]
    origin = findfirst(s -> abs(s[1]) < 1e-10, result.solutions[1])
    @test result.classes["stable"][1][origin]
end

@testset "lab-frame derivatives" begin
    diff_eq = DifferentialEquation(d(x, t, 2) + γ * d(x, t) + x ~ F * cos(ω * t), x)
    add_harmonic!(diff_eq, x, ω)
    result = get_steady_states(
        get_harmonic_equations(diff_eq),
        WarmUp(; show_progress=false),
        ω => [1.2],
        (γ => 0.1, F => 1.0),
    )
    times = range(0, 5, 11)
    traces = [to_lab_frame(result, d(x, t, k), times; index=1, branch=1) for k in 0:2]
    # the harmonic solves the equation in the lab frame
    @test traces[3] .+ 0.1 .* traces[2] .+ traces[1] ≈ cos.(1.2 .* times)
end

@testset "time evolution of a mechanical mode" begin
    optomechanics = [
        d(a, t) ~ -im * (ω0 - g * x) * a - κ / 2 * a - im * F * exp(-im * ω * t),
        d(x, t, 2) + γ * d(x, t) + Ωm^2 * x ~ g * conj(a) * a,
    ]
    diff_eq = DifferentialEquation(optomechanics, [a, x])
    add_harmonic!(diff_eq, a, ω)
    eom = get_harmonic_equations(diff_eq)
    fixed = Dict(ω0 => 1.0, κ => 0.1, F => 0.05, g => 0.1, Ωm => 0.3, γ => 0.01)
    result = get_steady_states(eom, WarmUp(; show_progress=false), ω => [0.95], fixed)
    branch = findfirst(identity, result.classes["stable"][1])
    steady = get_single_solution(result; branch, index=1)
    # the state holds the mechanical velocity besides the three variables
    problem = ODEProblem(
        eom,
        merge(fixed, Dict(ω => 0.95), steady);
        timespan=(0.0, 3000.0),
        perturb_initial=0.05,
    )
    @test length(problem.u0) == 4
    final = solve(problem, Tsit5()).u[end]
    @test final[1:3] ≈ real.(collect(values(steady))[1:3]) rtol = 1e-3
    # the state needs the velocity too
    @test_throws ArgumentError ODEProblem(
        eom, merge(fixed, Dict(ω => 0.95)); u0=[0.1, 0.0, 0.0], timespan=(0.0, 1.0)
    )
end

@testset "exponents of rotated and unrotated variables" begin
    @variables y(t) Γ
    # a driven oscillator x next to an uncoupled mode y that is not rotated
    pair = [
        d(x, t, 2) + γ * d(x, t) + x ~ F * cos(ω * t),
        d(y, t, 2) + Γ * d(y, t) + Ωm^2 * y ~ 0,
    ]
    diff_eq = DifferentialEquation(pair, [x, y])
    add_harmonic!(diff_eq, x, ω)
    for degree in (2, 3), Γ_value in (-0.3, 0.3), Ωm_value in (0.3, 3.0)
        fixed = (γ => 0.1, F => 1.0, Γ => Γ_value, Ωm => Ωm_value)
        result = get_steady_states(
            get_harmonic_equations(diff_eq; degree),
            WarmUp(; show_progress=false),
            ω => [1.1],
            fixed,
        )
        # the exponents of y, -Γ/2 ± i Ωm, decide stability, even above the copies of x
        @test only(only(result.classes["stable"])) == (Γ_value > 0)
        exponents = HarmonicSteadyState.stability_spectrum(result)(
            real.(vcat(only(only(result.solutions)), 1.1))
        )
        @test length(exponents) == 4
        @test count(λ -> real(λ) ≈ -Γ_value / 2, exponents) == 2
    end
end

@testset "first-order variable with several harmonics" begin
    diff_eq = DifferentialEquation(d(x, t) + γ * x + K * x^3 ~ F * cos(ω * t), x)
    add_harmonic!(diff_eq, x, ω)
    add_harmonic!(diff_eq, x, 3ω)
    result = get_steady_states(
        get_harmonic_equations(diff_eq),
        WarmUp(; show_progress=false),
        F => [0.01],
        (γ => 0.1, ω => 1.0, K => 1.0),
    )
    spectrum = HarmonicSteadyState.stability_spectrum(result)
    # one Floquet exponent, not one per quadrature
    @test length(spectrum(real.(vcat(first(only(result.solutions)), 0.01)))) == 1
end
