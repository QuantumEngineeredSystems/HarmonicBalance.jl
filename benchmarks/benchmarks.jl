using BenchmarkTools: BenchmarkGroup, @benchmarkable

const SUITE = BenchmarkGroup()

include("KPO.jl")

benchmark_kpo!(SUITE)
