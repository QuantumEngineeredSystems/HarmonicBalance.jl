# Measure all four latency tiers of HarmonicBalance.jl + HarmonicSteadyState.jl in fresh
# Julia processes and write a TOML report for same-runner A/B comparison:
#
#   1. precompile  (Base.compilecache for QuestBase, HarmonicSteadyState, HarmonicBalance)
#   2. load        (using HarmonicBalance, HarmonicSteadyState, median of fresh processes)
#   3. cold        (first symbolic/solve call in a fresh process, median of fresh processes)
#   4. warm        (steady-state repeat call in the same process)
#
# Usage:
#   julia --startup-file=no benchmarks/four_timings.jl \
#     --project=<env_dir> --output=<out.toml> [--filter=<flagged.txt>]

using Printf: @printf
using Statistics: median
using TOML: TOML

const PACKAGES = ("QuestBase", "HarmonicSteadyState", "HarmonicBalance")
const WORKLOADS = ("HarmonicEq", "KrylovEq", "WarmUp", "Default3Arg", "PointwisePoly")

const RESULT_PREFIX = "FOUR_TIMINGS_RESULT"
const LOAD_REPEATS = 3
const WORKLOAD_REPEATS = 3
const WARM_REPEATS = 3

struct AllMetrics end

struct FilteredMetrics
    names::Set{String}
end

struct RunConfig{F}
    project::String
    output::String
    filter_spec::F
    load_repeats::Int
    workload_repeats::Int
end

function child_cpu_seconds()::Float64
    Sys.islinux() || return 0.0
    buf = zeros(Int64, 18)
    rc = ccall(:getrusage, Cint, (Cint, Ptr{Int64}), Cint(-1), buf)
    rc == 0 || return 0.0
    return (buf[1] + buf[2] * 1.0e-6) + (buf[3] + buf[4] * 1.0e-6)
end

function package_uuid(project::String, pkg_name::String)::Base.UUID
    project_toml = TOML.parsefile(joinpath(project, "Project.toml"))
    if get(project_toml, "name", "") == pkg_name && haskey(project_toml, "uuid")
        return Base.UUID(project_toml["uuid"])
    end
    deps = get(project_toml, "deps", Dict{String,Any}())
    if haskey(deps, pkg_name)
        return Base.UUID(deps[pkg_name])
    end
    manifest_path = joinpath(project, "Manifest.toml")
    isfile(manifest_path) || error("Manifest.toml not found in $project")
    manifest = TOML.parsefile(manifest_path)
    mdeps = get(manifest, "deps", Dict{String,Any}())
    haskey(mdeps, pkg_name) || error("Package $pkg_name not found in $manifest_path")
    entries = mdeps[pkg_name]
    isempty(entries) && error("Empty manifest entry for $pkg_name")
    return Base.UUID(entries[1]["uuid"])
end

function run_child_precompile(pkg_name::String, uuid_str::String)::Nothing
    pkgid = Base.PkgId(Base.UUID(uuid_str), pkg_name)
    cpu0 = child_cpu_seconds()
    t0 = time_ns()
    Base.compilecache(pkgid)
    wall_ns = Float64(time_ns() - t0)
    cpu_s = max(0.0, child_cpu_seconds() - cpu0)

    cachefiles = Base.find_all_in_cache_path(pkgid)
    so_mb = 0.0
    if !isempty(cachefiles)
        sort!(cachefiles; by=mtime, rev=true)
        so_path = replace(cachefiles[1], r"\.ji$" => ".so")
        isfile(so_path) && (so_mb = filesize(so_path) / 1.0e6)
    end
    println(RESULT_PREFIX, " ", wall_ns, " ", cpu_s, " ", so_mb)
    return nothing
end

function run_child_load()::Nothing
    t0 = time_ns()
    @eval using HarmonicBalance, HarmonicSteadyState
    elapsed_ns = Float64(time_ns() - t0)
    println(RESULT_PREFIX, " ", elapsed_ns)
    return nothing
end

function run_child_workload(name::String)::Nothing
    @eval using HarmonicBalance, HarmonicSteadyState
    @eval begin
        @variables t ω ω0 γ F α x(t)
        diff_eq = DifferentialEquation(
            d(x, t, 2) + ω0^2 * x + γ * d(x, t) + α * x^3 ~ F * cos(ω * t), x
        )
        add_harmonic!(diff_eq, x, ω)
    end

    cold_ns = 0.0
    warm_samples = Vector{Float64}(undef, WARM_REPEATS)

    if name == "HarmonicEq"
        t0 = time_ns()
        @eval get_harmonic_equations(diff_eq)
        cold_ns = Float64(time_ns() - t0)
        for i in 1:WARM_REPEATS
            tw = time_ns()
            @eval get_harmonic_equations(diff_eq)
            warm_samples[i] = Float64(time_ns() - tw)
        end
    elseif name == "KrylovEq"
        t0 = time_ns()
        @eval get_krylov_equations(diff_eq; order=2)
        cold_ns = Float64(time_ns() - t0)
        for i in 1:WARM_REPEATS
            tw = time_ns()
            @eval get_krylov_equations(diff_eq; order=2)
            warm_samples[i] = Float64(time_ns() - tw)
        end
    elseif name in ("WarmUp", "Default3Arg", "PointwisePoly")
        @eval begin
            heq = get_harmonic_equations(diff_eq)
            sw = Dict(ω => range(0.9, 1.1, 20))
            fx = Dict(ω0 => 1.0, γ => 0.01, F => 0.01, α => 1.0)
        end
        if name == "WarmUp"
            t0 = time_ns()
            @eval get_steady_states(heq, WarmUp(; show_progress=false), sw, fx)
            cold_ns = Float64(time_ns() - t0)
            for i in 1:WARM_REPEATS
                tw = time_ns()
                @eval get_steady_states(heq, WarmUp(; show_progress=false), sw, fx)
                warm_samples[i] = Float64(time_ns() - tw)
            end
        elseif name == "Default3Arg"
            t0 = time_ns()
            @eval get_steady_states(heq, sw, fx)
            cold_ns = Float64(time_ns() - t0)
            for i in 1:WARM_REPEATS
                tw = time_ns()
                @eval get_steady_states(heq, sw, fx)
                warm_samples[i] = Float64(time_ns() - tw)
            end
        else
            t0 = time_ns()
            @eval get_steady_states(
                heq, Pointwise(Polyhedral(); show_progress=false), sw, fx
            )
            cold_ns = Float64(time_ns() - t0)
            for i in 1:WARM_REPEATS
                tw = time_ns()
                @eval get_steady_states(
                    heq, Pointwise(Polyhedral(); show_progress=false), sw, fx
                )
                warm_samples[i] = Float64(time_ns() - tw)
            end
        end
    else
        error("Unknown workload: $name")
    end

    warm_ns = median(warm_samples)
    println(RESULT_PREFIX, " ", cold_ns, " ", warm_ns)
    return nothing
end

function spawn_and_read(cmd::Cmd)::Vector{String}
    io = IOBuffer()
    proc = run(pipeline(ignorestatus(cmd); stdout=io, stderr=io))
    output = String(take!(io))
    if !success(proc)
        println(stderr, "Child command failed: ", cmd)
        println(stderr, output)
        error("Child measurement failed")
    end
    for line in eachline(IOBuffer(output))
        if startswith(line, RESULT_PREFIX)
            return split(line)[2:end]
        end
    end
    println(stderr, output)
    return error("No result line found from child command: $cmd")
end

want_metric(::AllMetrics, ::String)::Bool = true
want_metric(f::FilteredMetrics, name::String)::Bool = name in f.names

want_any_precompile(::AllMetrics)::Bool = true
want_any_precompile(f::FilteredMetrics)::Bool =
    any(n -> startswith(n, "precompile/"), f.names)

function parse_args(args::Vector{String})
    project = ""
    output = ""
    filter_path = ""
    load_repeats = LOAD_REPEATS
    workload_repeats = WORKLOAD_REPEATS

    for arg in args
        if startswith(arg, "--project=")
            project = abspath(String(split(arg, '='; limit=2)[2]))
        elseif startswith(arg, "--output=")
            output = abspath(String(split(arg, '='; limit=2)[2]))
        elseif startswith(arg, "--filter=")
            filter_path = String(split(arg, '='; limit=2)[2])
        elseif startswith(arg, "--load-repeats=")
            load_repeats = parse(Int, split(arg, '='; limit=2)[2])
        elseif startswith(arg, "--workload-repeats=")
            workload_repeats = parse(Int, split(arg, '='; limit=2)[2])
        else
            error("Unexpected argument: $arg")
        end
    end
    isempty(project) && error("--project=<dir> is required")
    isempty(output) && error("--output=<file.toml> is required")
    if isempty(filter_path)
        return RunConfig(project, output, AllMetrics(), load_repeats, workload_repeats)
    end
    names = Set{String}(
        strip(line) for line in eachline(filter_path) if !isempty(strip(line))
    )
    return RunConfig(
        project, output, FilteredMetrics(names), load_repeats, workload_repeats
    )
end

function run_measurements(cfg::RunConfig)::Nothing
    julia_bin = first(Base.julia_cmd().exec)
    script = abspath(@__FILE__)
    metrics = Dict{String,Dict{String,Any}}()

    # Measure load, cold, and warm BEFORE precompile so a filtered upstream
    # `Base.compilecache` cannot invalidate downstream caches before `using`.

    if want_metric(cfg.filter_spec, "load/using")
        samples = Float64[]
        for _ in 1:(cfg.load_repeats)
            cmd = `$julia_bin --startup-file=no --project=$(cfg.project) $script --child-load`
            parts = spawn_and_read(cmd)
            push!(samples, parse(Float64, parts[1]))
        end
        med_ns = median(samples)
        metrics["load/using"] = Dict{String,Any}("tier" => "load", "value_ns" => med_ns)
        @printf(
            "  %-28s %7.1f ms (median of %d)\n",
            "load/using",
            med_ns / 1.0e6,
            cfg.load_repeats,
        )
    end

    for wl in WORKLOADS
        cold_name = "cold/" * wl
        warm_name = "warm/" * wl
        want_cold = want_metric(cfg.filter_spec, cold_name)
        want_warm = want_metric(cfg.filter_spec, warm_name)
        (want_cold || want_warm) || continue
        cold_samples = Float64[]
        warm_samples = Float64[]
        for _ in 1:(cfg.workload_repeats)
            cmd = `$julia_bin --startup-file=no --project=$(cfg.project) $script --child-workload $wl`
            parts = spawn_and_read(cmd)
            push!(cold_samples, parse(Float64, parts[1]))
            push!(warm_samples, parse(Float64, parts[2]))
        end
        cold_ns = median(cold_samples)
        warm_ns = median(warm_samples)
        if want_cold
            metrics[cold_name] = Dict{String,Any}(
                "tier" => "cold",
                "value_ns" => cold_ns,
                "warm_ns" => warm_ns,
                "cold_minus_warm_ns" => max(0.0, cold_ns - warm_ns),
            )
        end
        if want_warm
            metrics[warm_name] = Dict{String,Any}("tier" => "warm", "value_ns" => warm_ns)
        end
        @printf(
            "  %-28s cold=%7.1f ms  warm=%6.2f ms (median of %d)\n",
            wl,
            cold_ns / 1.0e6,
            warm_ns / 1.0e6,
            cfg.workload_repeats,
        )
    end

    if want_any_precompile(cfg.filter_spec)
        need_total = want_metric(cfg.filter_spec, "precompile/total")
        total_wall_ns = 0.0
        total_cpu_s = 0.0
        total_so_mb = 0.0
        for pkg in PACKAGES
            metric_name = "precompile/" * pkg
            if need_total || want_metric(cfg.filter_spec, metric_name)
                uuid = package_uuid(cfg.project, pkg)
                cmd = `$julia_bin --startup-file=no --project=$(cfg.project) $script --child-precompile $pkg $(string(uuid))`
                parts = spawn_and_read(cmd)
                wall_ns = parse(Float64, parts[1])
                cpu_s = parse(Float64, parts[2])
                so_mb = parse(Float64, parts[3])
                total_wall_ns += wall_ns
                total_cpu_s += cpu_s
                total_so_mb += so_mb
                if want_metric(cfg.filter_spec, metric_name)
                    metrics[metric_name] = Dict{String,Any}(
                        "tier" => "precompile",
                        "value_ns" => wall_ns,
                        "cpu_s" => cpu_s,
                        "so_mb" => so_mb,
                    )
                end
                @printf(
                    "  %-28s wall=%6.2f s  cpu=%6.2f s  .so=%5.2f MB\n",
                    metric_name,
                    wall_ns / 1.0e9,
                    cpu_s,
                    so_mb,
                )
            end
        end
        if need_total
            metrics["precompile/total"] = Dict{String,Any}(
                "tier" => "precompile",
                "value_ns" => total_wall_ns,
                "cpu_s" => total_cpu_s,
                "so_mb" => total_so_mb,
            )
            @printf(
                "  %-28s wall=%6.2f s  cpu=%6.2f s  .so=%5.2f MB\n",
                "precompile/total",
                total_wall_ns / 1.0e9,
                total_cpu_s,
                total_so_mb,
            )
        end
    end

    report = Dict{String,Any}(
        "metadata" => Dict{String,Any}(
            "julia_version" => string(VERSION),
            "cpu" => Sys.cpu_info()[1].model,
            "project" => cfg.project,
        ),
        "metrics" => metrics,
    )
    mkpath(dirname(cfg.output))
    open(cfg.output, "w") do io
        return TOML.print(io, report)
    end
    return nothing
end

function main(args::Vector{String})::Nothing
    if !isempty(args) && args[1] == "--child-precompile"
        run_child_precompile(args[2], args[3])
        return nothing
    elseif !isempty(args) && args[1] == "--child-load"
        run_child_load()
        return nothing
    elseif !isempty(args) && args[1] == "--child-workload"
        run_child_workload(args[2])
        return nothing
    end
    run_measurements(parse_args(args))
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(copy(ARGS))
end
