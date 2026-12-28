# [Linear response](@id linresp_man)

This module calculates the stability spectrum of a steady state, and from it the linear response of the steady state to a weak probe or to white noise. The computation uses the derivatives of the harmonic equations of a [`Result`](@ref HarmonicSteadyState.Result), so it works uniformly whether the equations come from the harmonic balance method, Krylov-Bogoliubov averaging, or QuantumCumulants.jl mean-field equations.

The methodology used is explained in [Jan Kosata phd thesis](https://www.doi.org/10.3929/ethz-b-000589190).

## Stability

Stability is decided by the eigenvalues of the slow-flow Jacobian by default, or by the Floquet exponents of the polynomial eigenvalue problem when the harmonic equations keep higher slow-time derivatives (`degree=3`, recommended for multi-harmonic ansätze; see the [background](@ref linresp_background)). The eigenvalues and the linear response below all use the same spectrum.

The slow-flow Jacobian can be shown explicitly:

```@docs; canonical=false
QuestBase.get_Jacobian
```

## Conventions and frames

A probe is an infinitesimal force ``\xi`` added to the right-hand side of the natural equation of a variable. Unlike a drive, it leaves the steady state unchanged. It enters the harmonic equations linearised around the steady state, ``\sum_k J_k \, d^k \delta\mathbf{u} / dT^k``. For harmonic balance equations it is the probe projected onto each harmonic. Krylov-Bogoliubov equations divide it by the mass and rotate it, and rearranging the equations mixes it between them. For mean-field equations, an average ``\langle O \rangle`` is probed by the perturbation of the Hamiltonian that couples to it, ``i(\xi O^\dagger - \xi^* O)`` if it is complex and ``-f O`` if it is real. For a mode ``a``, this is the input ``\dot{a} = \dots + \xi`` of input-output theory, which also drives the higher moments of ``a``, such as ``\langle a^\dagger a \rangle``. Time dependences go as ``e^{-i\Omega t}``. A pair of quadratures ``(u, v)`` of a harmonic ``\omega`` describes the complex amplitude ``z = u + i v`` of the real variable ``\mathrm{Re}[z\, e^{-i\omega t}]``, and of the complex variable ``z\, e^{-i\omega t}``. For mean-field equations, ``\langle a \rangle = a_r + i a_i`` is that of ``\langle a \rangle e^{-i\omega t}``, in the frame ``\omega`` of ``a``.

The variable is a natural variable such as `x` or a complex `a`, with all its harmonics, or one of them, selected as [`Harmonic`](@ref)`(x, 3ω)`. For mean-field equations, it is the operator whose average is probed, such as `a`. The frame of the probe frequency is a type and is always given:

- [`LabFrame`](@ref): a probe at ``\Omega`` is detuned by ``\Omega - \omega_k`` from the harmonic ``\omega_k`` of the variable closest to it, which carries the response there. The harmonics are not added up: the equations of each harmonic carry the whole response of a linear system, so a sum would count it more than once.
- [`HarmonicFrame`](@ref): ``\Omega`` is the detuning from a single harmonic, the frame the harmonic equations are written in.

Mean-field equations are written in a rotating frame whose frequency they do not contain. Their response is therefore in the [`HarmonicFrame`](@ref), unless the frame frequencies are given (see [Mean-field lab frame](#Mean-field-lab-frame) below); a frame that is unknown never defaults to a value and [`LabFrame`](@ref) throws an error.

[`get_susceptibility`](@ref) gives the complex response ``\chi(\Omega)`` of a variable to a force on its own equation, for instance to compute a transmission ``S_{21}``. [`get_noise_spectrum`](@ref) gives its power spectral density under white noise, which includes the noise the steady state converts to ``\Omega`` from the mirror frequency and from the other harmonics of the variable. Both return an array of size `(length(Ω_range), size(result)...)`, with `NaN` where the steady state is not in the requested class.

## Noise spectrum and transmission of a Kerr cavity

Take a coherently driven Kerr cavity in the frame of the drive, with detuning ``\Delta``, Kerr nonlinearity ``K``, drive ``F`` and loss rate ``\kappa``:

```@example linear_response
using HarmonicSteadyState, QuantumCumulants, Plots

h = FockSpace(:cavity)
@qnumbers a::Destroy(h)
@variables Δ::Real K::Real F::Real κ::Real

H = -Δ * a' * a + K / 2 * a'^2 * a^2 + F * (a + a')
eqs = complete(meanfield([a, a'], H, [a]; rates=[κ], order=1))
harmonic_eq = HarmonicEquation(eqs, [Δ, K, F, κ])

varied = Δ => range(-0.03, 0.1, 261)
fixed = (K => 0.001, F => 0.05, κ => 0.02)
result = get_steady_states(
    harmonic_eq, Pointwise(TotalDegree(); show_progress=false), varied, fixed
)
plot(result; y="aᵣ^2 + aᵢ^2", class="stable")
```

The cavity is bistable. The noise spectrum of ``\langle a \rangle`` on each stable branch shows the cavity mode, which softens to ``\Omega = 0`` where the branch ends at a saddle-node bifurcation:

```@example linear_response
Ω_range = range(-0.1, 0.1, 401)
frame = HarmonicFrame()
plot(
    plot_linear_response(result, a, 1, frame; Ω_range, transform=log10, title="branch 1"),
    plot_linear_response(result, a, 2, frame; Ω_range, transform=log10, title="branch 2");
    size=(800, 350),
)
```

Points of the sweep where the branch is not stable stay blank. A branch can also be given per point of the sweep to compute the input-output transmission ``S_{21} = 1 - \kappa_{\mathrm{ext}} \chi / 2``:

```@example linear_response
branches = [stable ? 1 : 2 for stable in get_class(result, 1, "stable")]
χ = get_susceptibility(result, a, branches, HarmonicFrame(); Ω_range)
κ_ext = 0.01
S21 = 1 .- κ_ext / 2 .* χ
heatmap(
    result.swept_parameters[Δ], Ω_range, 20 .* log10.(abs.(S21));
    xlabel="Δ", ylabel="Ω", colorbar_title="S21 (dB)", c=:matter, clims=(-10, 5),
)
```

Close to the end of a branch, the soft mode amplifies the probe and the transmission exceeds one. See also the [Forward Transmission](../examples/forward_transmission.md) example for magnon three-wave mixing.

## Mean-field lab frame

The Hamiltonian above is written in the frame of the drive, at ``\omega_d = \omega_c + \Delta`` for a cavity at ``\omega_c``. Giving this frequency to the harmonic equations turns ``\langle a \rangle`` into a harmonic at ``\omega_d``, defining its response in the [`LabFrame`](@ref). Each average rotates at the sum of the frequencies of its operators, with a minus sign for adjoints, so ``\langle a^\dagger a \rangle`` stays a zero harmonic:

```@example linear_response
@variables ωc::Real
harmonic_eq = HarmonicEquation(eqs, [Δ, K, F, κ, ωc]; frequencies=Dict(a => ωc + Δ))
result = get_steady_states(
    harmonic_eq,
    Pointwise(TotalDegree(); show_progress=false),
    varied,
    (fixed..., ωc => 1.0),
)
plot_linear_response(
    result, a, 1, LabFrame(); Ω_range=range(0.9, 1.1, 401), transform=log10, title="branch 1"
)
```

## Scope

The response is as accurate as the harmonic equations. The slow flow drops the second slow-time derivatives and misplaces the response far from the harmonics of the ansatz; harmonic equations with `degree=3` keep them and give the exact response of a linear system at any probe frequency (in general, a rotated variable whose equation is of order ``n`` needs `degree = n + 1`).

A real variable ``\mathrm{Re}[z\, e^{-i\omega t}]`` also has the harmonic ``-\omega``, carried by ``z^*``, so that its response obeys ``\chi(-\Omega) = \chi(\Omega)^*``. The noise spectrum includes every frequency the steady state converts to ``\Omega``: for a variable with harmonics ``\omega`` and ``3\omega``, the spectrum close to ``3\omega`` also holds the noise close to ``\omega`` converted by ``2\omega``, adding incoherently.

Krylov-Bogoliubov equations beyond first order are in averaged variables, from which the natural variable follows by the near-identity transformation of the averaging, as in [`HarmonicSteadyState.to_lab_frame`](@ref). A problem built from explicitly entered equations does not retain the harmonic variables, so its response is undefined. The linear response of a limit cycle is not implemented.

## API

```@docs; canonical=false
get_susceptibility
get_noise_spectrum
HarmonicSteadyState.LinearResponse.ResponseFrame
LabFrame
HarmonicFrame
Harmonic
eigenvalues
eigenmodes
plot_linear_response
plot_eigenvalues
```
