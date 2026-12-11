# [Linear response](@id linresp_man)

This module calculates the stability spectrum of a steady state, and from it the linear response of the steady state to a weak probe or to white noise.

The methodology used is explained in [Jan Kosata phd thesis](https://www.doi.org/10.3929/ethz-b-000589190).

## Stability

Stability is decided by the eigenvalues of [`stability_spectrum`](@ref HarmonicSteadyState.stability_spectrum): the slow-flow Jacobian by default, or the Floquet exponents of the polynomial eigenvalue problem when the harmonic equations keep higher slow-time derivatives (`degree=3`, recommended for multi-harmonic ansätze; see the [background](@ref linresp_background)). The eigenvalues and the linear response below all use the same spectrum.

```@docs; canonical=false
HarmonicSteadyState.stability_spectrum
HarmonicSteadyState.FirstOrderSpectrum
HarmonicSteadyState.PolynomialSpectrum
```

The slow-flow Jacobian can be shown explicitly,

```@docs; canonical=false
HarmonicBalance.get_Jacobian
```

## Linear response

The response follows from the harmonic equations linearised around the steady state, ``\sum_k J_k \, d^k \delta\mathbf{u} / dT^k = \mathbf{f}``, with the same derivatives that decide stability. A force at frequency ``\Omega`` on the natural equation of a variable is projected onto each of its harmonics. The slow flow drops the second derivatives of the rotated variables, so its response is inaccurate far from the harmonics of the ansatz; harmonic equations with `degree=3` keep them and give the exact response of a linear system at any probe frequency.

[`get_susceptibility`](@ref) gives the complex response ``\chi(\Omega)`` of a variable to a force on its own equation, for instance to compute a transmission ``S_{21}``. [`get_noise_spectrum`](@ref) gives its power spectral density under white noise, which includes the noise the steady state converts to ``\Omega`` from the mirror frequency and from the other harmonics of the variable. Both return an array of size `(length(Ω_range), size(result)...)`, with `NaN` where the steady state is not in the requested class.

```@docs; canonical=false
get_susceptibility
get_noise_spectrum
```

## Frames

The variable is a natural variable such as `x` or a complex `a`, with all its harmonics, or one of them, selected as [`Harmonic`](@ref)`(x, 3ω)`. The frame of the probe frequency is a type and is always given. In the [`LabFrame`](@ref), which is what an experiment observes, a probe at ``\Omega`` is detuned by ``\Omega - \omega_k`` from the harmonic ``\omega_k`` of the variable closest to it, which carries the response there. The harmonics are not added up: the equations of each harmonic carry the whole response of a linear system, so a sum would count it more than once. In the [`HarmonicFrame`](@ref), ``\Omega`` is the detuning from a single harmonic, the frame the harmonic equations are written in.

```@docs; canonical=false
HarmonicSteadyState.LinearResponse.ResponseFrame
LabFrame
HarmonicFrame
Harmonic
```

## Eigenvalues

```@docs; canonical=false
eigenvalues
eigenmodes
```

## Plotting

```@docs; canonical=false
plot_linear_response
plot_eigenvalues
```
