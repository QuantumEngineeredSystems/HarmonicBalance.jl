# Run the benchmark suite and write one entry per benchmark in the customSmallerIsBetter
# format of github-action-benchmark (`name`, `value`, `unit`, `extra`), with the CPU model
# recorded in `extra`.
#
# Pull requests, the main tracker, and `make benchmark` all run this script with the same
# flags:
#     julia --project=benchmarks --threads=1 --gcthreads=1 benchmarks/run.jl [--filter=names.txt] [output.json]
#
# The suite is loaded from the active project directory (`dirname(Base.active_project())`),
# so a PR comparison runs `base`'s own suite through `head`'s runner. Without an output
# path, entries are saved under `benchmarks/results/` and compared against the previous run.

# `@benchmarkable` is imported for backward compatibility with older `base` commits' `KPO.jl`.
using BenchmarkTools:
    BenchmarkGroup, BenchmarkTools, @benchmarkable, allocs, gctime, leaves, median, memory
using Dates: format, now
using JSON: JSON

const SUITE_DIRECTORY = dirname(Base.active_project())
include(joinpath(@__DIR__, "compare.jl"))

struct AllBenchmarks end

struct FilteredBenchmarks
    names::Set{String}
end

struct LocalResultsOutput end

struct FileOutput
    path::String
end

function parse_run_args(args::Vector{String})
    filter_spec = AllBenchmarks()
    output_target = LocalResultsOutput()
    for arg in args
        if startswith(arg, "--filter=")
            filter_path = String(split(arg, '='; limit=2)[2])
            names = Set{String}(
                strip(line) for line in eachline(filter_path) if !isempty(strip(line))
            )
            filter_spec = FilteredBenchmarks(names)
        elseif output_target isa LocalResultsOutput
            output_target = FileOutput(arg)
        else
            throw(ArgumentError("Unexpected argument: $arg"))
        end
    end
    return filter_spec, output_target
end

apply_filter!(group::BenchmarkGroup, ::AllBenchmarks) = group

function apply_filter!(group::BenchmarkGroup, filter_spec::FilteredBenchmarks)
    filter_group!(group, filter_spec.names, "")
    return group
end

function filter_group!(group::BenchmarkGroup, allowed::Set{String}, prefix::String)::Bool
    for key in collect(keys(group))
        name = isempty(prefix) ? string(key) : string(prefix, "/", key)
        val = group[key]
        if val isa BenchmarkGroup
            filter_group!(val, allowed, name) || delete!(group, key)
        elseif !(name in allowed)
            delete!(group, key)
        end
    end
    return !isempty(group)
end

filter_entries(entries, ::AllBenchmarks) = entries
function filter_entries(entries, filter_spec::FilteredBenchmarks)
    return filter(entry -> entry["name"] in filter_spec.names, entries)
end

function benchmark_entries(estimates)
    cpu = Sys.cpu_info()[1].model
    return map(sort(collect(leaves(estimates)); by=first)) do (path, est)
        extra = "gctime=$(gctime(est))\nmemory=$(memory(est))\nallocs=$(allocs(est))\ncpu=$(cpu)"
        return Dict{String,Any}(
            "name" => join(path, "/"),
            "value" => BenchmarkTools.time(est),
            "unit" => "ns",
            "extra" => extra,
        )
    end
end

const RESULTS_DIR = joinpath(@__DIR__, "results")

function previous_entries()
    isdir(RESULTS_DIR) || return Dict{String,Any}()
    files = sort(
        filter(
            file -> occursin(r"^\d{4}-\d{2}-\d{2}_\d{6}_.*\.json$", basename(file)),
            readdir(RESULTS_DIR; join=true),
        ),
    )
    return isempty(files) ? Dict{String,Any}() : read_entries(last(files))
end

function save_and_print(::LocalResultsOutput, entries)
    previous = previous_entries()
    commit = readchomp(Cmd(`git rev-parse --short HEAD`; dir=SUITE_DIRECTORY))
    mkpath(RESULTS_DIR)
    write(
        joinpath(RESULTS_DIR, format(now(), "yyyy-mm-dd_HHMMSS") * "_" * commit * ".json"),
        JSON.json(entries),
    )
    print(
        comparison(previous, Dict{String,Any}(entry["name"] => entry for entry in entries))
    )
    return nothing
end

function save_and_print(target::FileOutput, entries)
    write(target.path, JSON.json(entries))
    print(
        comparison(
            Dict{String,Any}(),
            Dict{String,Any}(entry["name"] => entry for entry in entries),
        ),
    )
    return nothing
end

filter_spec, output_target = parse_run_args(copy(ARGS))
suite = if isfile(joinpath(SUITE_DIRECTORY, "benchmarks.jl"))
    include(joinpath(SUITE_DIRECTORY, "benchmarks.jl"))
    SUITE
elseif isfile(joinpath(SUITE_DIRECTORY, "KPO.jl"))
    # Older base revisions define benchmark_kpo!(SUITE) in KPO.jl.
    local_suite = BenchmarkGroup()
    include(joinpath(SUITE_DIRECTORY, "KPO.jl"))
    benchmark_kpo!(local_suite)
    local_suite
else
    error("No benchmark suite found in $SUITE_DIRECTORY")
end
apply_filter!(suite, filter_spec)

estimates = if isempty(suite)
    BenchmarkGroup()
else
    BenchmarkTools.tune!(suite)
    median(BenchmarkTools.run(suite; verbose=false))
end

entries = filter_entries(benchmark_entries(estimates), filter_spec)
save_and_print(output_target, entries)
