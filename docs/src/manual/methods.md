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

## Automatic Start-System Selection (`AutoStart`)

`AutoStart` inspects the polynomial structure of the system and picks an appropriate homotopy start system automatically.

```@docs; canonical=false
AutoStart
```

## Contractive Reduction (`ContractiveReduction`)

`ContractiveReduction` combines a verified contraction / reduced-order formulation with homotopy solving for larger coupled oscillator systems.

```@docs; canonical=false
ContractiveReduction
```

## Adaptive Continuation (`AdaptiveSweep`)

`AdaptiveSweep` tracks branches across a parameter sweep using adaptive step control, optionally paired with certified algebraic verification via [`certify_sweep!`](@ref).

```@docs; canonical=false
AdaptiveSweep
```
