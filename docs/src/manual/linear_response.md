# [Linear response](@id linresp_man)

This module calculates the stability spectrum of a steady state, and from it the linear response of the steady state to a weak probe or to white noise.

The methodology used is explained in [Jan Kosata phd thesis](https://www.doi.org/10.3929/ethz-b-000589190).

## Stability

Stability is decided by the eigenvalues of [`stability_spectrum`](@ref HarmonicSteadyState.stability_spectrum): the slow-flow Jacobian by default, or the Floquet exponents of the quadratic eigenvalue problem when the harmonic equations keep the second slow-time derivatives (`degree=3`, recommended for multi-harmonic ansätze; see the [background](@ref linresp_background)). The eigenvalues and the linear response below all use the same spectrum.

```@docs; canonical=false
HarmonicSteadyState.stability_spectrum
HarmonicSteadyState.FirstOrderSpectrum
HarmonicSteadyState.SecondOrderSpectrum
```

The slow-flow Jacobian can be shown explicitly,

```@docs; canonical=false
HarmonicBalance.get_Jacobian
```

## Linear response

The response follows from the harmonic equations linearised around the steady state, $J_2 \delta\ddot{\mathbf{u}} + J_1 \delta\dot{\mathbf{u}} + J_0 \delta\mathbf{u} = \mathbf{f}$, with the same derivatives that decide stability. A force at frequency $\Omega$ on the natural equation of a variable is projected onto each of its harmonics. The slow flow drops $J_2$, so its response is inaccurate far from the harmonics of the ansatz; harmonic equations with `degree=3` keep it and give the exact response of a linear system at any probe frequency.

[`get_susceptibility`](@ref) gives the complex response $\chi(\Omega)$ of a variable to a force on its own equations, for instance to compute a transmission $S_{21}$. [`get_noise_spectrum`](@ref) gives its power spectral density under white noise, which includes the noise converted from the mirror frequency by the steady state. Both return an array of size `(length(Ω_range), size(result)...)`, with `NaN` where the steady state is not in the requested class.

```@docs; canonical=false
get_susceptibility
get_noise_spectrum
```

## Frames

The frame of the probe frequency is chosen with a type. In the [`LabFrame`](@ref) (default), a probe at $\Omega$ is detuned by $\Omega - \omega_k$ from each harmonic $\omega_k$ of the variable, which is what an experiment observes. In the [`HarmonicFrame`](@ref), $\Omega$ is the detuning from the single harmonic of the variable, the frame the harmonic equations are written in.

```@docs; canonical=false
HarmonicSteadyState.LinearResponse.ResponseFrame
LabFrame
HarmonicFrame
```

## Eigenvalues

```@docs; canonical=false
eigenvalues
eigenvectors
```

## Plotting

```@docs; canonical=false
plot_linear_response
plot_eigenvalues
```
