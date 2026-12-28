# Linear response

A steady state responds to a weak probe at frequency ``\Omega`` through the linearised
equations of motion around it. HarmonicSteadyState.jl computes this response from the
derivatives of the harmonic equations of a [`Result`](@ref HarmonicSteadyState.Result), the
same derivatives that decide its stability. The computation is therefore the same whether
the equations come from the harmonic balance method, Krylov-Bogoliubov averaging or
QuantumCumulants.jl mean-field equations.

Three functions cover it:

- [`get_susceptibility`](@ref) gives the complex response ``\chi(\Omega)`` of a variable to a probe on its own equation.
- [`get_noise_spectrum`](@ref) gives the power spectral density of a variable driven by white noise.
- [`plot_linear_response`](@ref) plots the noise spectrum over a one dimensional sweep.

## Conventions

A probe is an infinitesimal force ``\xi`` added to the right-hand side of the natural
equation of a variable. Unlike a drive, it leaves the steady state unchanged. It enters the
harmonic equations linearised around the steady state,
``\sum_k J_k \, d^k \delta\mathbf{u} / dT^k``. For harmonic balance equations it is the probe
projected onto each harmonic. Krylov-Bogoliubov equations divide it by the mass and rotate it, and
rearranging the equations mixes it between them. For mean-field equations, an average
``\langle O \rangle`` is probed by the perturbation of the Hamiltonian that couples to it,
``i(\xi O^\dagger - \xi^* O)`` if it is complex and ``-f O`` if it is real. For a mode
``a``, this is the input ``\dot{a} = \dots + \xi`` of input-output theory, which also
drives the higher moments of ``a``, such as ``\langle a^\dagger a \rangle``. Time dependences
go as ``e^{-i\Omega t}``. A pair of quadratures ``(u, v)`` of a harmonic ``\omega`` describes
the complex amplitude ``z = u + i v`` of the real variable
``\mathrm{Re}[z\, e^{-i\omega t}]``, and of the complex variable ``z\, e^{-i\omega t}``,
passed as itself, `get_susceptibility(result, a, …)`. For mean-field equations,
``\langle a \rangle = a_r + i a_i`` is that of ``\langle a \rangle e^{-i\omega t}``, in the
frame ``\omega`` of ``a``.

The variable is a natural variable, such as `x`, with all its harmonics, or one harmonic of
it, [`Harmonic`](@ref)`(x, 3ω)`. For mean-field equations, it is the operator whose average
is probed, such as `a`. The frame of the probe frequency is a type, and is always given:

- [`LabFrame`](@ref): a probe at ``\Omega`` is detuned by ``\Omega - \omega_k`` from the harmonic ``\omega_k`` of the variable closest to it, which carries the response there.
- [`HarmonicFrame`](@ref): ``\Omega`` is the detuning from the harmonic itself. This requires a single harmonic.

For harmonic balance results the two differ by the frequency of the harmonic, see the
[linear response tutorial of HarmonicBalance.jl](https://quantumengineeredsystems.github.io/HarmonicBalance.jl/stable/tutorials/linear_response).
Mean-field equations are written in a rotating frame whose frequency they do not contain. Their
response is therefore in the [`HarmonicFrame`](@ref), unless the frame frequencies are given,
see [The lab frame](#The-lab-frame) below. A frame that is unknown never defaults to a
value: the [`LabFrame`](@ref) then throws an error.

## Noise spectrum of a Kerr cavity

Take a coherently driven Kerr cavity in the frame of the drive, with detuning ``\Delta``,
Kerr nonlinearity ``K``, drive ``F`` and loss rate ``\kappa``:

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

The cavity is bistable. The noise spectrum of ``\langle a \rangle`` on each stable branch shows
the cavity mode, which softens to ``\Omega = 0`` where the branch ends at a saddle-node
bifurcation:

```@example linear_response
Ω_range = range(-0.1, 0.1, 401)
frame = HarmonicFrame()
plot(
    plot_linear_response(result, a, 1, frame; Ω_range, transform=log10, title="branch 1"),
    plot_linear_response(result, a, 2, frame; Ω_range, transform=log10, title="branch 2");
    size=(800, 350),
)
```

Points of the sweep where the branch is not stable stay blank.

## Susceptibility and transmission

[`get_susceptibility`](@ref) returns ``\chi(\Omega)`` as an array of size
`(length(Ω_range), size(result)...)`, with `NaN` where the steady state is not in the class.
A branch can also be given per point of the sweep, for instance to follow the high
amplitude branch up to its end and the low amplitude branch beyond:

```@example linear_response
branches = [stable ? 1 : 2 for stable in get_class(result, 1, "stable")]
χ = get_susceptibility(result, a, branches, HarmonicFrame(); Ω_range)
size(χ)
```

For a cavity coupled to a transmission line at rate ``\kappa_{\mathrm{ext}}``, input-output
theory gives the transmission ``S_{21} = 1 - \kappa_{\mathrm{ext}} \chi / 2``:

```@example linear_response
κ_ext = 0.01
S21 = 1 .- κ_ext / 2 .* χ
heatmap(
    result.swept_parameters[Δ], Ω_range, 20 .* log10.(abs.(S21));
    xlabel="Δ", ylabel="Ω", colorbar_title="S21 (dB)", c=:matter, clims=(-10, 5),
)
```

Close to the end of a branch, the soft mode amplifies the probe and the transmission exceeds
one.

The [forward transmission example](examples/forward_transmission.md) applies this to magnon
three-wave mixing.

## The lab frame

The Hamiltonian above is written in the frame of the drive, at ``\omega_d = \omega_c + \Delta``
for a cavity at ``\omega_c``. Giving this frequency to the harmonic equations turns
``\langle a \rangle`` into a harmonic at ``\omega_d``, as in a harmonic ansatz, and so
defines its response in the [`LabFrame`](@ref). Each average rotates at the sum of the
frequencies of its operators, with a minus sign for adjoints, so ``\langle a^\dagger a \rangle``
stays a zero harmonic. An average such as ``\langle a^\dagger b \rangle`` of two modes in
the same frame does not rotate either, yet stays complex.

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

The cavity mode now stays close to ``\omega_c = 1``, pulled by the Kerr shift of the populated
branch. The mean-field equations rest on a rotating-wave approximation, so this response is
valid close to the frame frequencies only.

## Scope

The response is as accurate as the harmonic equations. The slow flow drops the second
slow-time derivatives and so misplaces the response far from the harmonics of the ansatz.
Harmonic equations that keep them (`degree=3` in HarmonicBalance.jl) give the exact response
of a linear system at any probe frequency.

The equations of each harmonic hold close to that harmonic, and for a linear system they carry
the whole response on their own. The [`LabFrame`](@ref) therefore reads the response at
``\Omega`` from the closest harmonic, instead of adding up the harmonics, which would count
it more than once. A real variable ``\mathrm{Re}[z\, e^{-i\omega t}]`` also has the harmonic
``-\omega``, carried by ``z^*``, so that its response obeys ``\chi(-\Omega) = \chi(\Omega)^*``.
The harmonic equations hold for probes detuned from the closest harmonic by much less than the
harmonic itself; further away, the response is that of the harmonic equations, not of the
natural ones. The noise spectrum includes every frequency the steady state converts to
``\Omega``: for a variable with harmonics ``\omega`` and ``3\omega``, the spectrum close to
``3\omega`` also holds the noise close to ``\omega``, converted by ``2\omega``. These
frequencies differ, so their contributions add up incoherently.

The response is read out from the harmonics of the natural variable. Krylov-Bogoliubov
equations beyond first order are
in averaged variables, from which the natural variable follows by the near-identity
transformation of the averaging, as in `to_lab_frame`.

A problem built from explicitly entered equations does not retain the harmonic variables, so
its response is undefined. The linear response of a limit cycle is not implemented.

## API

```@docs; canonical=false
get_susceptibility
get_noise_spectrum
HarmonicSteadyState.LinearResponse.ResponseFrame
LabFrame
HarmonicFrame
Harmonic
plot_linear_response
```
