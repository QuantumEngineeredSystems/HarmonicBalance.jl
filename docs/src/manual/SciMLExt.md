# Extension to the SciML ecosystem

The [SciML ecosystem](https://sciml.ai/) provides a rich set of tools to solve (non)-linear equations, differential equations and inverse problems. We provide an interface (in the form of [Package extensions](https://pkgdocs.julialang.org/v1/creating-packages/#Conditional-loading-of-code-in-packages-(Extensions))) to export the the derived harmonic equations computed with [harmonic balance method](@ref Harmonic_Balance) or [krylov-bogoliubov method](@ref Krylov-Bogoliubov) to the SciML ecosystem.

## ModeligToolkit.jl

The [`ModelingToolkit.jl`](https://github.com/SciML/ModelingToolkit.jl) (MTK) package provides a symbolic framework for defining and simplifying mathematical models. Through, MTK SciML provides a symbolic interface for their ecosystem

A `HarmonicEquation` or a `DifferentialEquation` converts to a `System`, from which
ModelingToolkit builds any SciML problem, e.g. `ODEProblem(System(harmonic_eq), values, tspan)`
or `SteadyStateProblem(System(harmonic_eq), values)` with `values` mapping the unknowns and
parameters to their values. A `DifferentialEquation` also converts to an `ODEProblem` directly.
The time evolution of a `HarmonicEquation` itself, with adiabatic sweeps, is the
`ODEProblem` of HarmonicSteadyState, see [Time evolution](@ref Time-evolution).

```@docs; canonical=false
ODEProblem(eom::DifferentialEquation,
    u0,
    tspan::Tuple,
    p;
    kwargs...
)
ModelingToolkit.System
```
