```@meta
CurrentModule = QuestBase
```

# Internals

This page describes how the equation types store a system, for developers of the packages
built on QuestBase. Users work with the functions in the [API](@ref doc-API).

## DifferentialEquation

A [`DifferentialEquation`](@ref) stores its `equations` keyed by real variables. A complex
variable `a(t)::Complex` is held by its real and imaginary parts `aᵣ(t)` and `aᵢ(t)`, each
with the real or imaginary part of the equation of `a`; `complex_variables` maps `a` to them.
The `harmonics` are keyed by the natural variables: each real variable, and each complex
variable in place of its parts. [`natural_variables`](@ref) lists them and [`parts`](@ref)
returns the variables that hold one.

## HarmonicEquation

A [`HarmonicEquation`](@ref) holds the harmonic `equations` in the harmonic `variables`, with
their `parameters` and the symbolic `jacobian`. The system it was derived from is kept in
`source_equations`, retrievable with [`source`](@ref) and [`source_type`](@ref).

The remaining fields serve linear response. A probe is an infinitesimal force ``\xi`` on the
right-hand side of a natural equation, along one term of its ansatz: ``\xi \cos\omega t``,
``\xi \sin\omega t`` or ``\xi``. Unlike a drive, which is part of the equations, it leaves the
steady states unchanged.

- `probe`: how a probe enters the harmonic equations. Column `j` is
  ``-\partial(\mathrm{lhs} - \mathrm{rhs})/\partial\xi`` for the probe along the ansatz term of
  `variables[j]`. The linearised response solves
  ``\sum_k J_k \, d^k \delta\mathbf{u} / dT^k = P \xi`` with ``P`` = `probe`. It has no columns
  when the equations were derived without probes, and it follows the equations through
  [`rearrange!`](@ref) and [`substitute_all`](@ref).
- `ansatz`: each natural variable as a Fourier series in the harmonic variables, from which
  the response is read out. For `x = u cos ωt + v sin ωt` it is
  `x => [FourierComponent(ω, u, v)]`. Krylov-Bogoliubov equations beyond first order differ:
  there `u` and `v` are averaged variables, and the near-identity transformation adds
  harmonics in them.
- `ansatz_probe`: the probe that enters `ansatz` directly, as it does the near-identity
  transformation of Krylov-Bogoliubov equations. Entry `[i, j]` is the derivative of the
  `i`-th component by the `j`-th probe. It vanishes for harmonic balance and mean-field
  equations.

The response of a natural variable is then
``\delta x = (\partial\,\mathrm{ansatz} / \partial \mathbf{u}) \, \delta\mathbf{u} + \mathrm{ansatz\_probe} \, \xi``.
For mean-field equations, the probe of an average ``\langle a \rangle`` is the input of
input-output theory and also enters the equations of the higher moments of ``a``.
