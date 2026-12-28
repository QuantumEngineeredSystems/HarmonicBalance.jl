# [API](@id doc-API)

## Table of contents

[[toc]] <!-- the level setting is in ".vitepress/config.mts" -->

## System objects and types

```@docs
d
DifferentialEquation
QuestBase.HarmonicVariable
QuestBase.HarmonicKind
QuestBase.kind_label
HarmonicEquation
QuestBase.source
QuestBase.source_type
```

```@docs
rearrange_standard
rearrange_standard!
QuestBase.rearrange
QuestBase.rearrange!
first_order_transform!
is_rearranged_standard
QuestBase.is_rearranged
get_equations
QuestBase.derivative_order
QuestBase.derivative_orders
QuestBase.natural_variables
QuestBase.natural_variable
QuestBase.parts
QuestBase.substitute_all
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

### Symbolic utilities (`QuestBase`)

```@docs
QuestBase.is_polynomial
QuestBase.nonpolynomial_terms
QuestBase.trig_reduce
QuestBase.is_trig
QuestBase.fourier_terms
QuestBase.fourier_series
QuestBase.FourierComponent
```

## Solving and transforming solutions

```@docs
get_steady_states
HarmonicSteadyState.SteadyStateProblem
HarmonicSteadyState.HomotopyContinuationProblem
HarmonicSteadyState.SteadyStateMethod
HarmonicSteadyState.HomotopyContinuationMethod
```

### Homotopy Continuation

```@docs
WarmUp
Pointwise
AutoStart
Monodromy
HarmonicSteadyState.AbstractStoragePolicy
AllSolutions
PhysicalOnly
HarmonicSteadyState.PhysicalPointSolutions
HarmonicSteadyState.AbstractCoordinates
AutoCoordinates
WirtingerCoordinates
QuadratureCoordinates
HarmonicSteadyState.AbstractJacobianMethod
ImplicitJacobian
ADJacobian
HarmonicSteadyState.AbstractSorting
NearestSorting
HilbertSorting
NoSorting
HarmonicSteadyState.AbstractClassification
DefaultClassification
NoClassification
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
HarmonicSteadyState.AbstractCertifier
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
HarmonicSteadyState.to_lab_frame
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
