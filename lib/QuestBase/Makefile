JULIA:=julia

default: help

format:
	${JULIA} -e 'using JuliaFormatter; format(".")'

test:
	${JULIA} --project=. -e 'using Pkg; Pkg.test()'

jet:
	${JULIA} --project=../.. -e 'using Pkg; Pkg.instantiate()'
	${JULIA} --project=test test/quality/JET.jl

help:
	@echo "The following make commands are available:"
	@echo " - make format: format code with JuliaFormatter"
	@echo " - make test: run the package test suite"
	@echo " - make jet: run the JET analysis"

.PHONY: default format jet test help
