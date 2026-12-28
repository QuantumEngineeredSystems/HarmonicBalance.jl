# [API](@id doc-API)

## Table of contents

[[toc]] <!-- the level setting is in ".vitepress/config.mts" -->

## System objects and types

```@docs
d
DifferentialEquation
QuestBase.HarmonicVariable
HarmonicEquation
```

```@docs
rearrange_standard
rearrange_standard!
first_order_transform!
is_rearranged_standard
get_equations
```

```@docs
get_harmonic_equations
get_krylov_equations
add_harmonic!
QuestBase.add_jacobian!
```

```@docs
get_independent_variables
get_variables
```

## Solving and transforming solutions

```@docs
get_steady_states
```

### Homotopy Continuation

```@docs
HarmonicSteadyState.SteadyStateMethod
WarmUp
Pointwise
AutoStart
Monodromy
AutoCoordinates
WirtingerCoordinates
QuadratureCoordinates
ImplicitJacobian
ADJacobian
NearestSorting
HilbertSorting
NoSorting
DefaultClassification
NoClassification
AllSolutions
PhysicalOnly
HarmonicSteadyState.PhysicalPointSolutions
```

`TotalDegree` and `Polyhedral` are re-exported from `HomotopyContinuation`.

### Contractive Reduction and Adaptive Continuation

```@docs
ContractiveReduction
AdaptiveSweep
```

### Access solutions

```@docs
HarmonicSteadyState.Result
swept_parameter
swept_parameters
get_solutions
get_branches
attractors
phase_diagram
get_single_solution
transform_solutions
HarmonicSteadyState.sort_solutions
HarmonicSteadyState.sort_solutions!
```

### Classify and certify

```@docs
classify_solutions!
certify_solutions!
certify_sweep!
RadiiPolynomial
AlgebraicKrawczyk
is_complete
is_box_complete
HarmonicSteadyState.CompletenessLevel
HarmonicSteadyState.CompletenessCertificate
HarmonicSteadyState.certificate
HarmonicSteadyState.SlabStatus
HarmonicSteadyState.SweepCertificate
get_class
filter_result!
```

### Plotting

```@docs
plot
plot!
plot_phase_diagram
plot_spaghetti
plot_eigenvalues
plot_linear_response
```

## Limit cycles

```@docs
get_limit_cycles
get_cycle_variables
add_pairs!
```

## Linear Response

```@autodocs
Modules = [HarmonicSteadyState.LinearResponse]
Private = false
Order = [:type, :function]
```

```@docs
QuestBase.get_Jacobian
```

## Extensions

### OrdinaryDiffEq

```@docs
AdiabaticSweep
follow_branch
plot_1D_solutions_branch
```

```@autodocs; canonical=false
Modules = [Base.get_extension(HarmonicSteadyState, :TimeEvolution)]
Private = false
Order = [:function]
```

### SteadyStateSweep

```@docs
steady_state_sweep
```

### ModelingToolkit

```@docs
ODEProblem
ModelingToolkit.System
```
