using HarmonicBalance, HarmonicSteadyState, Test
using HarmonicSteadyState: stability_spectrum, FirstOrderSpectrum, PolynomialSpectrum

# x'' + γx' + x³ = F cos(ωt) with an [ω, 3ω] ansatz. The references are the Floquet exponents
# of the periodic orbits of this equation itself, found by shooting on it: at ω = 0.8 its
# only orbit is stable with both exponents at -γ/2 = -0.025, and at ω = 1.36 the middle of
# its three orbits is a saddle with exponent 0.323.
@variables α ω ω0 F γ η μ m t x(t) y(t)

function duffing(harmonics; degree)
    eq = DifferentialEquation(
        d(x, t, 2) + ω0^2 * x + α * x^3 + γ * d(x, t) ~ F * cos(ω * t), x
    )
    add_harmonic!(eq, x, harmonics)
    return get_harmonic_equations(eq; degree)
end
fixed = (α => 1.0, ω0 => 0.0, F => 1.0, γ => 0.05)

"The stability spectra of the physical branches of the single-point sweep `res`."
spectra(res) = [only(eigenvalues(res, b)) for b in findall(only(res.classes["physical"]))]

@testset "slow flow misjudges a stable orbit" begin
    res = get_steady_states(
        duffing([ω, 3ω]; degree=2), WarmUp(; show_progress=false), ω => [0.8], fixed
    )
    @test stability_spectrum(res) isa FirstOrderSpectrum
    @test count(res.classes["physical"][1]) == 1
    @test !any(res.classes["stable"][1]) # the orbit is stable, see above
end

@testset "second-order spectrum gives the Floquet exponents" begin
    res = get_steady_states(
        duffing([ω, 3ω]; degree=3), WarmUp(; show_progress=false), ω => [0.8], fixed
    )
    @test stability_spectrum(res) isa PolynomialSpectrum
    @test stability_spectrum(res).spacing == 2 # the copies lie 2ω apart
    @test count(res.classes["stable"][1]) == 1
    @test !any(res.classes["Hopf"][1])
    λs = only(spectra(res))
    @test length(λs) == 2 # one per Floquet exponent of x
    @test all(λ -> isapprox(real(λ), -0.025; atol=1e-6), λs)

    res = get_steady_states(
        duffing([ω, 3ω]; degree=3), WarmUp(; show_progress=false), ω => [1.36], fixed
    )
    @test count(res.classes["physical"][1]) == 3
    @test count(res.classes["stable"][1]) == 2
    saddle = maximum(λs -> maximum(real, λs), spectra(res))
    @test saddle ≈ 0.323 atol = 0.005
end

@testset "first-order variables leave the pencil singular" begin
    # y relaxes towards x and is first order, so it has no second slow-time derivatives
    eqs = DifferentialEquation(
        [
            d(x, t, 2) + ω0^2 * x + α * x^3 + γ * d(x, t) + η * y ~ F * cos(ω * t),
            d(y, t) + y ~ x,
        ],
        [x, y],
    )
    add_harmonic!(eqs, x, ω)
    add_harmonic!(eqs, y, ω)
    heq = get_harmonic_equations(eqs; degree=3)
    res = get_steady_states(
        heq,
        WarmUp(; show_progress=false),
        ω => [1.2],
        (α => 1.0, ω0 => 1.0, F => 0.1, γ => 0.05, η => 0.01),
    )
    @test stability_spectrum(res) isa PolynomialSpectrum
    # two Floquet exponents of x, one of y
    @test all(λs -> length(λs) == 3, spectra(res))
end

@testset "a mass fixed at zero leaves no second derivative" begin
    eq = DifferentialEquation(
        m * d(x, t, 2) + γ * d(x, t) + ω0^2 * x + α * x^3 ~ F * cos(ω * t), x
    )
    add_harmonic!(eq, x, ω)
    res = get_steady_states(
        get_harmonic_equations(eq; degree=3),
        WarmUp(; show_progress=false),
        ω => [0.5],
        (m => 0.0, α => 1.0, ω0 => 1.0, F => 0.1, γ => 1.0),
    )
    @test stability_spectrum(res) isa FirstOrderSpectrum
    @test all(λs -> length(λs) == 2 && all(λ -> real(λ) < 0, λs), spectra(res))
end

@testset "copies of an exponent past the highest harmonic are discarded" begin
    # x'' + 0.005x' + x + x³ = 0.0025 cos(ωt) with [ω, 2ω, 3ω]: near the fold of the upper
    # branch, a copy of the stable exponent -γ/2 shifted by 2ω turns unstable in the
    # truncated quadratic problem; shooting confirms the orbit is stable.
    eq = DifferentialEquation(
        d(x, t, 2) + ω0^2 * x + α * x^3 + γ * d(x, t) ~ F * cos(ω * t), x
    )
    add_harmonic!(eq, x, [ω, 2ω, 3ω])
    res = get_steady_states(
        get_harmonic_equations(eq; degree=3),
        Pointwise(TotalDegree(); show_progress=false),
        ω => [1.0779],
        (α => 1.0, ω0 => 1.0, F => 0.0025, γ => 0.005),
    )
    @test stability_spectrum(res).spacing == 1
    upper = argmax(
        b -> abs(real(res.solutions[1][b][2])), findall(res.classes["physical"][1])
    )
    @test maximum(real, only(eigenvalues(res, upper))) ≈ -0.0025 atol = 1e-8
    @test res.classes["stable"][1][upper]

    # [ω, 3ω] at ω = 0.68: the orbit breaks its symmetry through a real Floquet multiplier,
    # which an odd ansatz sees as a conjugate pair near the edge Im λ = ±ω of the strip. Its
    # exponent is 0.139 by shooting; the ansatz resolves 0.114, and [ω, 3ω, 5ω] gives 0.138
    res = get_steady_states(
        duffing([ω, 3ω]; degree=3), WarmUp(; show_progress=false), ω => [0.68], fixed
    )
    @test count(res.classes["physical"][1]) == 1
    λs = only(spectra(res))
    @test count(λ -> real(λ) > 0, λs) == 1 # one exponent, not a pair
    @test maximum(real, λs) ≈ 0.114 atol = 0.005
    @test !any(res.classes["stable"][1])
    @test !any(res.classes["Hopf"][1]) # a real exponent, not a Hopf pair
end

@testset "Hopf instability from the second-order spectrum" begin
    # a driven van der Pol oscillator off its locking range sits on a Hopf-unstable focus
    vdp = DifferentialEquation(
        d(x, t, 2) - μ * (1 - x^2) * d(x, t) + ω0^2 * x ~ F * cos(ω * t), x
    )
    add_harmonic!(vdp, x, ω)
    heq = get_harmonic_equations(vdp; degree=3)
    res = get_steady_states(
        heq, WarmUp(; show_progress=false), ω => [1.1], (μ => 0.1, ω0 => 1.0, F => 0.01)
    )
    @test stability_spectrum(res) isa PolynomialSpectrum
    @test count(res.classes["Hopf"][1]) == count(res.classes["physical"][1]) == 1

    # detuned by more than a quarter of the spacing 2ω, the pair lies inside the strip, so
    # both its members are exponents and the focus is still Hopf-unstable
    res = get_steady_states(
        heq, WarmUp(; show_progress=false), ω => [0.6], (μ => 0.1, ω0 => 1.0, F => 0.01)
    )
    @test count(res.classes["Hopf"][1]) == count(res.classes["physical"][1]) == 1
    λs = only(spectra(res))
    @test λs[1] ≈ conj(λs[2])
    @test 0.3 < abs(imag(λs[1])) < 0.6

    # driven above twice its frequency, the focus oscillates slower than Δ/4 in the lab frame
    res = get_steady_states(
        heq, WarmUp(; show_progress=false), ω => [2.5], (μ => 0.1, ω0 => 1.0, F => 0.01)
    )
    @test count(res.classes["Hopf"][1]) == count(res.classes["physical"][1]) == 1
    λs = only(spectra(res))
    @test λs[1] ≈ conj(λs[2])

    # a saddle has a real unstable exponent, however many complex copies it has
    res = get_steady_states(
        duffing([ω, 3ω]; degree=3), WarmUp(; show_progress=false), ω => [1.36], fixed
    )
    @test !any(res.classes["Hopf"][1])
end

@testset "linear response from the second-order spectrum" begin
    single = (α => 1.0, ω0 => 1.0, F => 0.01, γ => 0.01)
    res = get_steady_states(
        duffing(ω; degree=3), WarmUp(; show_progress=false), ω => [0.9], single
    )
    λs = only(eigenvalues(res, 1))
    @test length(λs) == 2
    modes = only(eigenmodes(res, 1))
    @test isequal(modes.values, λs)
    @test size(modes.vectors) == (2, 2)

    # the noise peaks at the exponents in the lab frame, which the slow flow misses
    Ω_range = range(0.85, 1.15, 301)
    exact = vec(get_noise_spectrum(res, x, 1, LabFrame(); Ω_range))
    @test minimum(λ -> abs(0.9 + imag(λ) - Ω_range[argmax(exact)]), λs) ≤ step(Ω_range)
    slow = get_steady_states(
        duffing(ω; degree=2), WarmUp(; show_progress=false), ω => [0.9], single
    )
    slow_flow = vec(get_noise_spectrum(slow, x, 1, LabFrame(); Ω_range))
    @test argmax(slow_flow) != argmax(exact)

    # the susceptibility has its poles at the exponents
    Ωs = range(-0.3, 0.3, 6001)
    χ = vec(get_susceptibility(res, x, 1, HarmonicFrame(); Ω_range=Ωs))
    peak = Ωs[argmax(abs.(χ))]
    @test minimum(λ -> abs(abs(imag(λ)) - abs(peak)), λs) < 2step(Ωs)
end
