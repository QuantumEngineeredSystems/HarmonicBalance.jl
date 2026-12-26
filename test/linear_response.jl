using HarmonicSteadyState, Symbolics, HarmonicBalance
# PlotsExt loads only once both Plots and Latexify are loaded.
using Latexify: Latexify
using Test
using Plots: Plots
using OrderedCollections: OrderedDict
using OrdinaryDiffEqTsit5: ODEProblem, Tsit5, solve

@variables α, ω, ω0, F, γ, t, x(t);

diff_eq = DifferentialEquation(
    d(x, t, 2) + ω0 * x + α * x^3 + γ * d(x, t) ~ F * cos(ω * t), x
)
add_harmonic!(diff_eq, x, ω)
harmonic_eq = get_harmonic_equations(diff_eq)

fixed = (α => 1, ω0 => 1.0, γ => 1e-2, F => 1e-6)
varied = ω => range(0.9, 1.1, 10)

result = get_steady_states(harmonic_eq, WarmUp(; show_progress=false), varied, fixed)

Ω_range = range(0.9, 1.1, 201)

@testset "susceptibility" begin
    χ = get_susceptibility(result, x, 1, LabFrame(); Ω_range)
    @test size(χ) == (length(Ω_range), size(result)...)
    stable = get_class(result, 1, "stable")
    @test all(isfinite, χ[:, stable]) && all(isnan, χ[:, .!stable])

    # in the lab frame, a single harmonic ω is its rotating frame shifted by ω
    ω6 = result.swept_parameters[ω][6]
    χ_rot = get_susceptibility(result, x, 1, HarmonicFrame(); Ω_range=Ω_range .- ω6)
    @test χ_rot[:, 6] ≈ χ[:, 6]

    # `Harmonic` selects one harmonic, here the only one
    @test get_susceptibility(result, Harmonic(x, ω), 1, LabFrame(); Ω_range) ≈ χ nans = true
end

@testset "errors" begin
    u1 = first(result.problem.variables)
    frame = LabFrame()
    # a harmonic variable, or a parameter, is not a natural variable
    @test_throws ErrorException get_susceptibility(result, u1, 1, frame; Ω_range)
    @test_throws ErrorException get_susceptibility(result, α, 1, frame; Ω_range)
    @test_throws ErrorException get_susceptibility(
        result, Harmonic(x, 2ω), 1, frame; Ω_range
    )
    @test_throws ErrorException get_susceptibility(result, x, 1, frame; Ω_range, class="a")
    @test_throws ErrorException get_noise_spectrum(result, x, fill(1, 3), frame; Ω_range)
    # no point of the branch in the class
    @test_throws ErrorException get_noise_spectrum(
        result, x, 1, frame; Ω_range, class="unstable"
    )
    # a problem of explicit equations does not retain the harmonic equations
    @variables u p
    explicit = get_steady_states(
        HarmonicSteadyState.HomotopyContinuationProblem(
            [u - p], [u], [p], OrderedDict(p => [1.0]), OrderedDict{Num,Float64}()
        ),
        Pointwise(TotalDegree(); show_progress=false),
    )
    @test_throws ErrorException get_susceptibility(explicit, u, 1, frame; Ω_range)
    # nor do harmonic equations that do not record their probe
    unprobed = copy(harmonic_eq)
    unprobed.probe = zeros(Num, length(unprobed.equations), 0)
    unprobed_result = get_steady_states(
        unprobed, WarmUp(; show_progress=false), varied, fixed
    )
    @test_throws ErrorException get_susceptibility(unprobed_result, x, 1, frame; Ω_range)
end

@testset "exact response of a linear oscillator" begin
    @variables ω, ω0, F, γ, t, x(t)
    diff_eq = DifferentialEquation(d(x, t, 2) + ω0^2 * x + γ * d(x, t) ~ F * cos(ω * t), x)
    add_harmonic!(diff_eq, x, ω)
    fixed = (ω0 => 1.0, γ => 0.05, F => 0.1)
    varied = ω => range(0.2, 1.8, 9)
    # keeping the second slow-time derivatives, the response is exact at any drive
    result = get_steady_states(
        get_harmonic_equations(diff_eq; degree=3),
        WarmUp(; show_progress=false),
        varied,
        fixed,
    )
    Ω_range = range(0.5, 1.5, 51)
    exact = [1 / (1 - Ω^2 - 0.05im * Ω) for Ω in Ω_range]
    @test get_susceptibility(result, x, 1, LabFrame(); Ω_range) ≈ repeat(exact, 1, 9)
end

@testset "noise spectrum" begin
    psd = get_noise_spectrum(result, x, 1, LabFrame(); Ω_range)
    stable = get_class(result, 1, "stable")
    @test all(≥(0), psd[:, stable])
    # the peak sits at the exponents of the steady state, shifted by the harmonic
    for i in findall(stable)
        λs = eigenvalues(result, 1)[i]
        ωi = result.swept_parameters[ω][i]
        peak = Ω_range[argmax(psd[:, i])]
        @test minimum(λ -> abs(ωi + imag(λ) - peak), λs) ≤ step(Ω_range)
    end

    # a branch followed through the sweep picks a branch at each point
    followed = fill(1, size(result))
    @test get_noise_spectrum(result, x, followed, LabFrame(); Ω_range) ≈ psd nans = true

    # a real variable responds at -Ω through the mirror harmonic, as the conjugate
    χ = get_susceptibility(result, x, 1, LabFrame(); Ω_range)
    @test get_susceptibility(result, x, 1, LabFrame(); Ω_range=(-Ω_range)) ≈ conj.(χ) nans =
        true
    @test get_noise_spectrum(result, x, 1, LabFrame(); Ω_range=(-Ω_range)) ≈ psd nans = true
end

@testset "response in the time domain" begin
    # a weak probe ε cos(Ωt) on a driven Duffing oscillator moves x by Re[χ ε e^{-iΩt}]
    @variables α, ω, ω0, F, γ, t, x(t)
    diff_eq = DifferentialEquation(
        d(x, t, 2) + ω0^2 * x + α * x^3 + γ * d(x, t) ~ F * cos(ω * t), x
    )
    add_harmonic!(diff_eq, x, ω)
    fixed = (ω0 => 1.0, α => 0.5, γ => 0.1, F => 0.05)
    result = get_steady_states(
        get_harmonic_equations(diff_eq; degree=3),
        WarmUp(; show_progress=false),
        ω => [1.0],
        fixed,
    )
    branch = findfirst(
        b -> only(get_class(result, b, "stable")), 1:length(only(result.solutions))
    )
    u, v = real.(only(result.solutions)[branch])

    # the window holds whole periods of the drive, the probe and the idler at 2ω - Ω
    T, settle, dt, ε = 8π / 0.1, 300.0, 0.01, 1e-4
    function displacement(Ω, q)
        f(y, q, s) = [y[2], -y[1] - 0.5y[1]^3 - 0.1y[2] + 0.05cos(s) + q * cos(Ω * s)]
        problem = ODEProblem(f, [u, v], (0.0, settle + T), q)
        solution = solve(
            problem, Tsit5(); abstol=1e-11, reltol=1e-11, saveat=settle:dt:(settle + T)
        )
        return first.(solution.u)[1:(end - 1)], solution.t[1:(end - 1)]
    end
    # Krylov-Bogoliubov equations read the response out through their full ansatz, which
    # improves on first order by an order of the detuning from the harmonic
    krylov = map((1, 2)) do order
        r = get_steady_states(
            get_krylov_equations(diff_eq; order),
            WarmUp(; show_progress=false),
            ω => [1.0],
            fixed,
        )
        b = argmin(map(s -> abs(real(s[1]) - u) + abs(real(s[2]) - v), only(r.solutions)))
        return r, b
    end
    for Ω in (0.9, 1.1, 1.3)
        (probed, ts), (unprobed, _) = displacement(Ω, ε), displacement(Ω, 0.0)
        measured = 2 / T * sum((probed .- unprobed) .* cis.(Ω .* ts)) * dt / ε
        χ = only(get_susceptibility(result, x, branch, LabFrame(); Ω_range=[Ω]))
        @test χ ≈ measured rtol = 1e-2
        first_order, second_order = map(krylov) do (r, b)
            return abs(
                only(get_susceptibility(r, x, b, LabFrame(); Ω_range=[Ω])) - measured
            )
        end
        @test second_order < first_order / 4
        @test second_order < 4e-2 * abs(measured)
    end
end

@testset "several harmonics" begin
    @variables α, ω, ω0, F, γ, t, x(t)
    diff_eq = DifferentialEquation(
        d(x, t, 2) + ω0 * x + α * x^3 + γ * d(x, t) ~ F * cos(ω * t), x
    )
    add_harmonic!(diff_eq, x, [ω, 3ω])
    harmonic_eq = get_harmonic_equations(diff_eq)
    fixed = (α => 1, ω0 => 1.0, γ => 1e-2, F => 1e-3)
    result = get_steady_states(
        harmonic_eq, WarmUp(; show_progress=false), ω => range(0.9, 1.1, 5), fixed
    )
    @test all(
        isfinite, filter(!isnan, get_noise_spectrum(result, x, 1, LabFrame(); Ω_range))
    )
    @test_throws ErrorException get_susceptibility(result, x, 1, HarmonicFrame(); Ω_range)

    # in the lab frame, the harmonic closest to the probe carries the response
    Ωs = range(0.5, 3.5, 61)
    χ = get_susceptibility(result, x, 1, LabFrame(); Ω_range=Ωs)
    χ1 = get_susceptibility(result, Harmonic(x, ω), 1, LabFrame(); Ω_range=Ωs)
    χ3 = get_susceptibility(result, Harmonic(x, 3ω), 1, LabFrame(); Ω_range=Ωs)
    for i in findall(get_class(result, 1, "stable"))
        ωi = result.swept_parameters[ω][i]
        near = abs.(Ωs .- ωi) .≤ abs.(Ωs .- 3ωi) # a tie goes to the first
        @test χ[near, i] ≈ χ1[near, i]
        @test χ[.!near, i] ≈ χ3[.!near, i]
    end
    # branch order varies between runs, so compare at a stable point of branch 1
    i = findfirst(get_class(result, 1, "stable"))
    ω3 = result.swept_parameters[ω][i]
    χ3_rot = get_susceptibility(result, Harmonic(x, 3ω), 1, HarmonicFrame(); Ω_range)
    χ3_lab = get_susceptibility(
        result, Harmonic(x, 3ω), 1, LabFrame(); Ω_range=Ω_range .+ 3ω3
    )
    @test χ3_rot[:, i] ≈ χ3_lab[:, i]
end

@testset "plot" begin
    @test plot_linear_response(result, x, 1, LabFrame(); Ω_range, transform=log10) isa
        Plots.Plot
    @test plot_linear_response(result, x, 1, HarmonicFrame(); Ω_range=Ω_range .- 1) isa
        Plots.Plot
end

@testset "second order krylov" begin
    @variables α, ω, ω0, F, γ, t, x(t)
    diff_eq = DifferentialEquation(d(x, t, 2) + ω0^2 * x + α * x^3 ~ F * cos(ω * t), x)
    add_harmonic!(diff_eq, x, ω)
    kylov_eq = get_krylov_equations(diff_eq; order=1)

    fixed = (α => 1.0, ω0 => 1.0, F => 0.002)
    varied = ω => range(0.95, 1.1, 10)
    result = get_steady_states(kylov_eq, varied, fixed)

    @test size(get_noise_spectrum(result, x, 1, LabFrame(); Ω_range)) ==
        (length(Ω_range), 10)

    # at second order, the probe depends on the steady state
    second = get_steady_states(
        get_krylov_equations(diff_eq; order=2), WarmUp(; show_progress=false), varied, fixed
    )
    @test all(
        isfinite, filter(!isnan, get_susceptibility(second, x, 1, LabFrame(); Ω_range))
    )
end

@testset "probe of transformed equations" begin
    # Krylov-Bogoliubov and rearranged equations are no projections of the natural equation;
    # their probe makes a slow flow exact at the drive for a linear oscillator, with a mass
    @variables ω, ω0, F, γ, m, t, x(t)
    diff_eq = DifferentialEquation(
        m * d(x, t, 2) + ω0^2 * x + γ * d(x, t) ~ F * cos(ω * t), x
    )
    add_harmonic!(diff_eq, x, ω)
    fixed = (ω0 => 1.0, γ => 0.05, F => 0.1, m => 2.0)
    drives = range(0.6, 0.8, 5)
    exact = [1 / (1 - 2ωd^2 - 0.05im * ωd) for ωd in drives]
    for eom in (
        get_krylov_equations(diff_eq; order=1),
        get_krylov_equations(diff_eq; order=2),
        rearrange_standard(get_harmonic_equations(diff_eq)),
    )
        result = get_steady_states(eom, WarmUp(; show_progress=false), ω => drives, fixed)
        χ = [
            only(get_susceptibility(result, x, 1, LabFrame(); Ω_range=[ωd])[:, i]) for
            (i, ωd) in enumerate(drives)
        ]
        @test χ ≈ exact
    end
end

@testset "eigenvalues" begin
    plot_eigenvalues(result, 1)
    plot_eigenvalues(result, 1; type=:re, class="all")

    @testset "eigenvalue plot with physical filtering" begin
        @variables α λ ω0 ω ωₚ γ F t x(t)
        diff_eq = DifferentialEquation(
            d(x, t, 2) + (ω0^2 - λ * cos(2 * ω * t)) * x + α * x^3 + γ * d(x, t), x
        )

        add_harmonic!(diff_eq, x, ω)
        harmonic_eq = get_harmonic_equations(diff_eq)

        fixed = (γ => 0.002, ω0 => 1.0, α => 1.0, λ => 0.016)
        varied = (ω => range(0.995, 1.005, 20))
        result_ω = get_steady_states(harmonic_eq, varied, fixed)
        Plots.plot(result_ω; y="u1")
        @test plot_eigenvalues(result_ω, 1) isa Plots.Plot
    end
end

@testset "eigenvalue plots skip absent and excluded states" begin
    using Symbolics: @variables, Num
    using OrderedCollections: OrderedDict
    using Plots: Plots
    @variables u p
    problem = HarmonicSteadyState.HomotopyContinuationProblem(
        [p * u^2 + u + 1],
        [u],
        [p],
        OrderedDict(p => [0.0, -1.0, 1.0]),
        OrderedDict{Num,Float64}(),
    )
    result = get_steady_states(problem, Pointwise(TotalDegree(); show_progress=false))
    branch = findfirst(1:length(first(result.solutions))) do branch
        any(solutions -> any(isnan, solutions[branch]), result.solutions)
    end
    @test !isnothing(branch)
    physical = get_class(result, branch, "physical")
    @test any(physical) && any(.!physical)
    calls = Ref(0)
    projection = vector -> begin
        @test all(isfinite, vector)
        calls[] += 1
        1.0
    end
    @test plot_eigenvalues(result, branch; projection) isa Plots.Plot
    @test calls[] == count(physical)
    calls[] = 0
    @test plot_eigenvalues(result, branch; class="all", projection) isa Plots.Plot
    available = count(solutions -> all(isfinite, solutions[branch]), result.solutions)
    @test calls[] == available
    # where the branch has no solution, the eigenvalues are `NaN` instead of an error
    λs = eigenvalues(result, branch; class="all")
    @test all(
        i -> all(isnan, λs[i]) != all(isfinite, result.solutions[i][branch]), eachindex(λs)
    )
end
