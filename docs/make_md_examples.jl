### Process examples in parallel across isolated Julia worker processes.
const EXAMPLES_IN = joinpath(@__DIR__, "..", "examples")
const OUTPUT_MD_DIR = joinpath(@__DIR__, "src", "examples")
const LITERATE_RUNNER = joinpath(@__DIR__, "run_literate_example.jl")
const DOCS_PROJECT = abspath(@__DIR__)

# Plots/GR must stay headless in both local builds and CI.
get!(ENV, "GKSwstype", "100")

# Heaviest examples run first so workers stay balanced with minimal tail latency.
const PRIORITY_EXAMPLES = (
    "ab_initio_noise.jl",
    "steady_state_sweep.jl",
    "state_dependent_perturbation.jl",
    "cumulants_KPO.jl",
)

function example_priority(path::AbstractString)
    name = basename(path)
    rank = something(findfirst(==(name), PRIORITY_EXAMPLES), length(PRIORITY_EXAMPLES) + 1)
    return (rank, -filesize(path), name)
end

examples = filter!(file -> endswith(file, ".jl"), readdir(EXAMPLES_IN; join=true))
filter!(file -> !contains(file, "make_nb_examples"), examples)
sort!(examples; by=example_priority)
const EXAMPLE_STEMS = Set(first(splitext(basename(example))) for example in examples)

function parse_positive_int_env(name::AbstractString, default::AbstractString)
    val = try
        parse(Int, get(ENV, name, default))
    catch
        error("$name must be a positive integer")
    end
    val > 0 || error("$name must be a positive integer")
    return val
end

const LITERATE_WORKERS = parse_positive_int_env("DOCUMENTER_LITERATE_WORKERS", "2")
const LITERATE_THREADS = parse_positive_int_env("DOCUMENTER_LITERATE_THREADS", "2")

function generated_output(name)
    return any(
        startswith(name, stem * ".") || startswith(name, stem * "-") for
        stem in EXAMPLE_STEMS
    )
end

# Remove only artifacts belonging to the pages generated below. This also clears
# images left behind when an example changes its output blocks, while preserving
# hand-written files (such as index.md) and thumbnails.
mkpath(OUTPUT_MD_DIR)
for file in readdir(OUTPUT_MD_DIR)
    generated_output(file) && rm(joinpath(OUTPUT_MD_DIR, file); force=true)
end

# Each task owns a separate Julia process, so asyncmap gives us bounded
# concurrency without sharing modules, execution state, or output files.
function generate_example(example)
    run(
        `$(Base.julia_cmd()) --startup-file=no --project=$(DOCS_PROJECT) --threads=$(LITERATE_THREADS) $(LITERATE_RUNNER) $(example) $(OUTPUT_MD_DIR)`,
    )
    return example
end

if !isempty(examples)
    asyncmap(generate_example, examples; ntasks=min(LITERATE_WORKERS, length(examples)))
end
