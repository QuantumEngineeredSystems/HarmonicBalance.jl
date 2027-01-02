JULIA:=julia

default: help

setup:
	${JULIA} -e 'import Pkg; Pkg.add(["JuliaFormatter", "Changelog"])'

format:
	${JULIA} -e 'using JuliaFormatter; format(".")'

changelog:
	${JULIA} -e 'using Changelog; Changelog.generate(Changelog.CommonMark(), "Changelog.md"; repo = "QuantumEngineeredSystems/HarmonicBalance.jl")'

test:
	${JULIA} --project -e 'using Pkg; Pkg.resolve(); Pkg.test()'

jet:
	${JULIA} --startup-file=no scripts/run_quality.jl . jet test/quality/JET.jl

quality:
	${JULIA} --startup-file=no test/quality/hygiene.jl
	${JULIA} --startup-file=no scripts/run_quality.jl lib/QuestBase static lib/QuestBase/test/quality/static.jl
	${JULIA} --startup-file=no scripts/run_quality.jl lib/QuestBase kernels lib/QuestBase/test/quality/kernels.jl
	${JULIA} --startup-file=no scripts/run_quality.jl . static test/quality/static.jl
	${JULIA} --startup-file=no scripts/run_quality.jl . kernels test/quality/kernels.jl
	${JULIA} --startup-file=no scripts/run_quality.jl lib/HarmonicSteadyState static lib/HarmonicSteadyState/test/quality/static.jl
	${JULIA} --startup-file=no scripts/run_quality.jl lib/HarmonicSteadyState kernels lib/HarmonicSteadyState/test/quality/kernels.jl

benchmark:
	${JULIA} --startup-file=no --project=benchmarks -e 'using Pkg; Pkg.instantiate()'
	${JULIA} --startup-file=no --project=benchmarks --threads=1 --gcthreads=1 benchmarks/run.jl

docs:
	${JULIA} --startup-file=no --project=docs -e 'using Pkg; Pkg.instantiate()'
	${JULIA} --startup-file=no --project=docs docs/make.jl

vitepress:
	npm --prefix docs i
	npm --prefix docs run docs:dev

all: setup format changelog test docs vitepress

help:
	@echo "The following make commands are available:"
	@echo " - make setup: install the dependencies for make command"
	@echo " - make format: format codes with JuliaFormatter"
	@echo " - make changelog: generate changelog"
	@echo " - make test: run the tests"
	@echo " - make jet: run the JET analysis"
	@echo " - make quality: run hygiene, static, and kernel quality gates"
	@echo " - make benchmark: run the benchmark suite and compare with the previous run"
	@echo " - make docs: instantiate and build the documentation"
	@echo " - make vitepress: start Vitepress site of documentation"
	@echo " - make all: run every commands in the above order"

.PHONY: default setup format jet quality benchmark changelog test docs vitepress all help