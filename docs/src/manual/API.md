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
QuestBase.source
QuestBase.source_type
```

```@docs
rearrange_standard
rearrange_standard!
QuestBase.rearrange!
first_order_transform!
is_rearranged_standard
get_equations
QuestBase.substitute_all
```

```@docs
get_harmonic_equations
get_krylov_equations
add_harmonic!
QuestBase.natural_variables
QuestBase.parts
HarmonicBalance.add_jacobian!
```

```@docs
get_independent_variables
get_variables
```

## Solving and transforming solutions

```@docs
get_steady_states
```

### Methods

```@docs
WarmUp
TotalDegree
Polyhedral
```

### Access solutions

```@docs
get_solutions
get_branches
attractors
phase_diagram
get_single_solution
transform_solutions
```

### Classify

```@docs
classify_solutions!
get_class
filter_result!
```

### Plotting

```@docs
plot
plot!
plot_phase_diagram
plot_spaghetti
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
HarmonicBalance.get_Jacobian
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
ModelingToolkit.SciMLBase.SteadyStateProblem
ModelingToolkit.SciMLBase.NonlinearProblem
```
