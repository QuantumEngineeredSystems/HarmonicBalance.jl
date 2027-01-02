# Changelog

All notable user-facing changes to [`HarmonicBalance.jl`](https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl) (including `QuestBase.jl` and `HarmonicSteadyState.jl`) are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- **Monorepo workspace:** Consolidated `HarmonicBalance.jl`, `QuestBase.jl` (`lib/QuestBase`), and `HarmonicSteadyState.jl` (`lib/HarmonicSteadyState`) into a single Julia 1.13 workspace repository ([#565]).
- **Arbitrary-order Krylov-Bogoliubov averaging:** `get_krylov_equations` supports arbitrary perturbation orders via Hori-Deprit Lie transforms, as well as variables of any derivative order and multiple harmonics ([#540], [#558]).
- **First-order and complex equations of motion:** `DifferentialEquation`, `get_harmonic_equations`, `get_krylov_equations`, stability analysis, linear response, and limit cycles support first-order and complex variables, including variables without assigned harmonics ([#548]).
- **Second-order stability and Floquet exponents:** Harmonic equations derived with `degree = 3` retain second slow-time derivatives; stability, Hopf classification, and linear response use the quadratic eigenvalue problem (`PolynomialSpectrum`) to select physical Floquet exponents.
- **Unified linear response:** Added `get_susceptibility`, `get_noise_spectrum`, `plot_linear_response`, and response frames `LabFrame()` and `HarmonicFrame()` built on `stability_spectrum`, working uniformly across harmonic balance, Krylov-Bogoliubov, and `QuantumCumulants` equations.
- **Homotopy solvers and storage policies:** Added `AutoStart` structural homotopy, validated scale-aware `Monodromy`, `WirtingerCoordinates` and `AutoCoordinates` coordinate reduction, `ContractiveReduction`, `AdaptiveSweep`, and `PhysicalOnly` solution storage alongside `AllSolutions`.
- **Certified periodic orbits and parameter sweeps:** Added `certify_solutions!` with `RadiiPolynomial` (Fourier l1 verification for periodic orbits) and `AlgebraicKrawczyk`, plus continuous-slab sweep certification via `certify_sweep!`, `is_complete`, and `is_box_complete`.
- **Phase diagrams and QuantumCumulants extensions:** Added `phase_diagram` and `plot_phase_diagram` coloring by solution count, lab-frame `DifferentialEquation` and `add_harmonic!` support for `QuantumCumulants.MeanfieldEquations`, and complex parameters in `QuantumCumulantsExt`.

### Changed (breaking)

- **Julia 1.13 and HomotopyContinuation v3:** Minimum supported Julia version is now `1.13`, and `HarmonicSteadyState` targets `HomotopyContinuation` v3.
- **Decoupled `HarmonicBalance` and `HarmonicSteadyState`:** `HarmonicBalance` no longer loads or reexports `HarmonicSteadyState` ([#553]); load `using HarmonicSteadyState` explicitly for steady-state solving, plotting, linear response, and `ODEProblem` construction on `HarmonicEquation` ([#547]).
- **Static dispatch API in `HarmonicSteadyState`:**
  - `get_steady_states` accepts sweep strategies `WarmUp(...)` (default, using `Polyhedral()`) or `Pointwise(...)` (using `TotalDegree()`); bare `TotalDegree()`, `Polyhedral()`, and `Monodromy()` are no longer passed directly as the sweep method.
  - Coordinate modes use concrete types `AutoCoordinates()`, `WirtingerCoordinates()`, and `QuadratureCoordinates()`.
  - Jacobian strategies (`ImplicitJacobian()`, `ADJacobian(backend)`) are configured on `HomotopyContinuationProblem` instead of `get_steady_states`, and symbolic Jacobians are explicit opt-in ([#524]).
  - Branch sorting uses `NearestSorting()`, `HilbertSorting()`, and `NoSorting()` instead of `:nearest`, `:hilbert`, and `:none`.
  - Classification uses `DefaultClassification(; im_tol = 1e-6)` and `NoClassification()` instead of `classify_default::Bool` and the removed global `IM_TOL` / `set_imaginary_tolerance` state.
- **Removed legacy linear response and time-domain stability:** Removed `get_jacobian_response`, `get_rotframe_jacobian_response`, `get_linear_response`, `get_forward_transmission_response`, `plot_rotframe_jacobian_response`, `Lorentzian`, `JacobianSpectrum`, `ResponseMatrix`, and the time-domain `is_stable`.
- **Mean-field quadrature sign convention:** `QuantumCumulants` mean-field averages now use `⟨a⟩ = aᵣ + i aᵢ`, flipping the sign of the imaginary quadrature.
- **Harmonic variable roles and weak dependencies:** `QuestBase` stores harmonic variable roles as a `HarmonicKind` enum (`CosineQuadrature`, `SineQuadrature`, `ZeroHarmonic`, `RealPart`, `ImaginaryPart`, `LimitCycleFrequency`, `Unassigned`), and `ModelingToolkitBase` is now a weak dependency of `QuestBase` ([#562]).

### Changed

- Replaced `Nemo.jl` with a pure-Julia Bareiss linear solver in `QuestBase` and replaced runtime-generated functions (`eval`) with `StraightLinePrograms` in `HarmonicSteadyState`, reducing package load time, time-to-first-execution, and steady-state evaluation overhead ([#585], [#586]).
- Spurious higher-order Krylov-Bogoliubov and harmonic-balance roots are filtered out of the default physical classification.
- `ODEProblem` and adiabatic sweep dynamics compile once per sweep instead of substituting symbolic expressions on every evaluation, and accept dictionary parameter inputs ([#516]).

### Fixed

- Fixed sign reflection of `v` quadratures in `get_krylov_equations` so first-order Krylov-Bogoliubov matches `get_harmonic_equations` ([#540]).
- Rejected equations that are not polynomial in the dependent variables with a clear error instead of failing silently ([#520]).
- Fixed van der Pol ansatz assignment so each natural variable receives its own harmonic ([#521]), preserved derivatives of unrotated variables in `slow_flow` ([#554]), and fixed Jacobians of harmonic equations with higher slow-time derivatives ([#557]).
- Fixed padding for parameter points with no solutions when the first sweep point is empty, and returned `NaN` eigenmodes where a branch has no solution.

## [v0.18.0]

### Changed (breaking)

- Replaced `HarmonicEquation`'s `natural_equation::DifferentialEquation` field with a type-parameterized `source_equations` field (via `QuestBase` 0.5 and `HarmonicSteadyState` 0.6). Read the source system with `QuestBase.source(eom)` instead of `eom.natural_equation`, and account for the extra type parameter when annotating `HarmonicEquation` ([#513]).


<!-- Links generated by Changelog.jl -->

[v0.18.0]: https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/releases/tag/v0.18.0
[#513]: https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/issues/513
[#516]: https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/issues/516
[#520]: https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/issues/520
[#521]: https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/issues/521
[#524]: https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/issues/524
[#540]: https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/issues/540
[#547]: https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/issues/547
[#548]: https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/issues/548
[#553]: https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/issues/553
[#554]: https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/issues/554
[#557]: https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/issues/557
[#558]: https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/issues/558
[#562]: https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/issues/562
[#565]: https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/issues/565
[#585]: https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/issues/585
[#586]: https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl/issues/586
