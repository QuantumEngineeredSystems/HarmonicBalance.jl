using HarmonicSteadyState
using ParallelTestRunner: ParallelTestRunner

# Start with autodiscovered tests
testsuite = ParallelTestRunner.find_tests(@__DIR__)

# Parse arguments
args = ParallelTestRunner.parse_args(ARGS)

if ParallelTestRunner.filter_tests!(testsuite, args)
    delete!(testsuite, "quality/JET")
    delete!(testsuite, "quality/static")
    delete!(testsuite, "quality/kernels")
    # Not part of the suite: MTKHomotopy needs packages outside the test
    # environment, and the Krylov file is unfinished.
    delete!(testsuite, "MTKHomotopy")
    delete!(testsuite, "steady_states/krylov")
end

function filter_shard!(testsuite, spec::AbstractString)
    trimmed = strip(spec)
    isempty(trimmed) && return testsuite
    parts = split(trimmed, '/')
    length(parts) == 2 ||
        throw(ArgumentError("HSS_SHARD is $spec, expected k/n with 1 <= k <= n"))
    shard = parse(Int, parts[1])
    num_shards = parse(Int, parts[2])
    1 <= shard <= num_shards ||
        throw(ArgumentError("HSS_SHARD is $spec, expected k/n with 1 <= k <= n"))
    selected = Set(
        name for (i, name) in enumerate(sort!(collect(keys(testsuite)))) if
        mod(i - 1, num_shards) == shard - 1
    )
    filter!(pair -> pair.first in selected, testsuite)
    return testsuite
end

filter_shard!(testsuite, get(ENV, "HSS_SHARD", ""))

ParallelTestRunner.runtests(HarmonicSteadyState, args; testsuite)
