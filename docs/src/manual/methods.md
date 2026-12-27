# Methods

We offer several methods for solving the nonlinear algebraic equations that arise from the harmonic balance procedure. Each method has different tradeoffs between speed, robustness, and completeness.

## Warm-Up Sweep (`WarmUp`)

`WarmUp` solves a single generic start system (using `Polyhedral()`, `TotalDegree()`, or `Monodromy(...)`) and tracks all target parameter points from that start system.

```@docs; canonical=false
WarmUp
```

## Pointwise Sweep (`Pointwise`)

`Pointwise` solves each parameter point independently using a start-system solver (`TotalDegree()` or `Polyhedral()`, both re-exported from `HomotopyContinuation`).

```@docs; canonical=false
Pointwise
```

## Monodromy Start System (`Monodromy`)

Pass `Monodromy(...)` inside `WarmUp(Monodromy(...))` to discover start solutions via monodromy loops, optionally exploiting system symmetries.

```@docs; canonical=false
Monodromy
```
