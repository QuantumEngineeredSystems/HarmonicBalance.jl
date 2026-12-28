# HarmonicSteadyState.jl

[![docsdev](https://img.shields.io/badge/docs-dev-lightblue.svg)](https://quantumengineeredsystems.github.io/HarmonicBalance.jl/dev)
[![docsstable](https://img.shields.io/badge/docs-stable-blue.svg)](https://quantumengineeredsystems.github.io/HarmonicBalance.jl/stable)
[![codecov](https://codecov.io/gh/QuantumEngineeredSystems/HarmonicBalance.jl/branch/main/graph/badge.svg?flag=HarmonicSteadyState)](https://codecov.io/gh/QuantumEngineeredSystems/HarmonicBalance.jl)

[![Code Style: Blue](https://img.shields.io/badge/code%20style-blue-4495d1.svg)](https://github.com/invenia/BlueStyle)
[![Aqua QA](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)
[![JET](https://img.shields.io/badge/%E2%9C%88%EF%B8%8F%20tested%20with%20-%20JET.jl%20-%20red)](https://github.com/aviatesk/JET.jl)

`HarmonicSteadyState.jl` is an independently registered Julia package hosted in the [`HarmonicBalance.jl`](https://github.com/QuantumEngineeredSystems/HarmonicBalance.jl) monorepo (`lib/HarmonicSteadyState`). Given autonomous equations of motion in a rotating frame, it provides steady-state solvers and analysis tools:

- Fixed-point steady states with Homotopy Continuation (`WarmUp`, `Pointwise`, `AutoStart`, `ContractiveReduction`, `AdaptiveSweep`)
- Certified solution verification (`RadiiPolynomial`, `AlgebraicKrawczyk`, `certify_sweep!`)
- Limit-cycle finding with Homotopy Continuation
- Stability analysis and linear response in the rotating and lab frames
- Parameter sweeps and plotting utilities
