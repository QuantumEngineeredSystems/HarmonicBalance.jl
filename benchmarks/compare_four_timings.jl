# Compare two TOML reports produced by `four_timings.jl`, emit a priority-ordered
# Markdown summary table (4. Warm > 3. Cold > 2. Load > 1. Precompile), and gate CI
# on confirmed regressions across all four timings.
#
# Strict thresholds (confirmed in reverse order: head then base):
#   4. Warm       : head / base > 1.25 and head - base >= 1 us
#   3. Cold (TTFX): (head / base > 1.25 and head - base >= 15 ms) or (cold - warm > 1.0 s)
#   2. Load       : head / base > 1.15 and head - base >= 50 ms
#   1. Precompile : head / base > 1.20 and head - base >= 2.0 s
#
# Usage:
#   julia --startup-file=no benchmarks/compare_four_timings.jl [options] base.toml head.toml
# Options:
#   --write-flagged=FILE       Write flagged metric names (one per line) to FILE
#   --confirm-base=FILE        Reverse-order confirmation base TOML
#   --confirm-head=FILE        Reverse-order confirmation head TOML
#   --check                    Exit with status 1 if any confirmed regression is present

using Printf: @sprintf
using TOML: TOML

struct TierPolicy
    priority::Int
    label::String
    fail_ratio::Float64
    min_delta_ns::Float64
    max_cold_minus_warm_ns::Float64
end

const TIER_POLICIES = Dict{String,TierPolicy}(
    "warm" => TierPolicy(4, "4. Warm", 1.25, 1.0e3, Inf),
    "cold" => TierPolicy(3, "3. Cold (TTFX)", 1.25, 15.0e6, 1.0e9),
    "load" => TierPolicy(2, "2. Load", 1.15, 50.0e6, Inf),
    "precompile" => TierPolicy(1, "1. Precompile", 1.20, 2.0e9, Inf),
)

const TIER_ORDER = ("warm", "cold", "load", "precompile")

struct NoConfirmation end

struct ConfirmationRuns
    base::Dict{String,Any}
    head::Dict{String,Any}
end

struct MetricFailure
    is_failure::Bool
    reason::String
end

function read_report(path::AbstractString)::Tuple{Dict{String,Any},Dict{String,Any}}
    data = TOML.parsefile(path)
    meta = get(data, "metadata", Dict{String,Any}())
    metrics = get(data, "metrics", Dict{String,Any}())
    return meta, metrics
end

function format_duration(ns::Float64)::String
    abs_ns = abs(ns)
    if abs_ns >= 1.0e9
        return @sprintf("%.2f s", ns / 1.0e9)
    elseif abs_ns >= 1.0e6
        return @sprintf("%.1f ms", ns / 1.0e6)
    elseif abs_ns >= 1.0e3
        return @sprintf("%.1f us", ns / 1.0e3)
    end
    return @sprintf("%.0f ns", ns)
end

function format_signed_delta(ns::Float64)::String
    prefix = ns >= 0.0 ? "+" : "-"
    return prefix * format_duration(abs(ns))
end

function evaluate_pair(
    base_entry::Dict{String,Any}, head_entry::Dict{String,Any}
)::MetricFailure
    tier = String(head_entry["tier"])
    policy = TIER_POLICIES[tier]
    base_ns = Float64(base_entry["value_ns"])
    head_ns = Float64(head_entry["value_ns"])
    ratio_reg =
        base_ns > 0.0 &&
        (head_ns / base_ns > policy.fail_ratio) &&
        ((head_ns - base_ns) >= policy.min_delta_ns)
    if ratio_reg
        return MetricFailure(true, "REGRESSION")
    end
    if tier == "cold" && haskey(head_entry, "cold_minus_warm_ns")
        gap_ns = Float64(head_entry["cold_minus_warm_ns"])
        if gap_ns > policy.max_cold_minus_warm_ns
            return MetricFailure(true, "cold-warm > 1s")
        end
    end
    return MetricFailure(false, "")
end

function evaluate_confirmation(
    ::NoConfirmation, ::String, first_failure::MetricFailure
)::Tuple{String,String,Bool}
    return "", first_failure.reason, true
end

function evaluate_confirmation(
    confirm::ConfirmationRuns, name::String, first_failure::MetricFailure
)::Tuple{String,String,Bool}
    if !(haskey(confirm.base, name) && haskey(confirm.head, name))
        return "", first_failure.reason, true
    end
    cb = confirm.base[name]
    ch = confirm.head[name]
    b_ns = Float64(cb["value_ns"])
    h_ns = Float64(ch["value_ns"])
    confirm_str = b_ns > 0.0 ? @sprintf("%.3fx", h_ns / b_ns) : ""
    second = evaluate_pair(cb, ch)
    if second.is_failure
        return confirm_str, second.reason, true
    end
    return confirm_str, "noise (unconfirmed)", false
end

function sorted_metric_names(
    base_metrics::Dict{String,Any}, head_metrics::Dict{String,Any}
)::Vector{String}
    all_names = collect(union(keys(base_metrics), keys(head_metrics)))
    tier_rank = Dict(t => i for (i, t) in enumerate(TIER_ORDER))
    sort!(
        all_names;
        by=name -> begin
            entry = haskey(head_metrics, name) ? head_metrics[name] : base_metrics[name]
            t = String(entry["tier"])
            is_total = endswith(name, "/total") ? 1 : 0
            (get(tier_rank, t, 99), is_total, name)
        end,
    )
    return all_names
end

function flagged_metrics(
    base_metrics::Dict{String,Any}, head_metrics::Dict{String,Any}
)::Vector{String}
    flagged = String[]
    for name in sorted_metric_names(base_metrics, head_metrics)
        if haskey(base_metrics, name) && haskey(head_metrics, name)
            res = evaluate_pair(base_metrics[name], head_metrics[name])
            res.is_failure && push!(flagged, name)
        end
    end
    return flagged
end

function extra_note(entry::Dict{String,Any})::String
    tier = String(entry["tier"])
    if tier == "precompile" && haskey(entry, "so_mb")
        cpu_s = Float64(get(entry, "cpu_s", 0.0))
        so_mb = Float64(entry["so_mb"])
        return @sprintf("cpu %.1fs, %.1f MB", cpu_s, so_mb)
    elseif tier == "cold" && haskey(entry, "cold_minus_warm_ns")
        gap = Float64(entry["cold_minus_warm_ns"])
        return "cold-warm " * format_duration(gap)
    end
    return ""
end

function build_report(
    base_meta::Dict{String,Any},
    head_meta::Dict{String,Any},
    base_metrics::Dict{String,Any},
    head_metrics::Dict{String,Any},
    confirm,
)::Tuple{String,Vector{String}}
    io = IOBuffer()
    base_cpu = get(base_meta, "cpu", "unknown")
    head_cpu = get(head_meta, "cpu", "unknown")
    julia_ver = get(head_meta, "julia_version", string(VERSION))
    println(io, "### Four-Timing A/B Comparison (Julia ", julia_ver, ")")
    println(io)
    println(io, "CPU: base `", base_cpu, "`, head `", head_cpu, "`")
    println(io)

    has_confirm = confirm isa ConfirmationRuns
    if has_confirm
        println(
            io,
            "| Priority | Metric | Base | Head | Head / Base | Delta | Notes | Confirm | Status |",
        )
        println(io, "| :--- | :--- | ---: | ---: | ---: | ---: | :--- | ---: | :--- |")
    else
        println(
            io, "| Priority | Metric | Base | Head | Head / Base | Delta | Notes | Status |"
        )
        println(io, "| :--- | :--- | ---: | ---: | ---: | ---: | :--- | :--- |")
    end

    confirmed_regressions = String[]
    for name in sorted_metric_names(base_metrics, head_metrics)
        has_base = haskey(base_metrics, name)
        has_head = haskey(head_metrics, name)
        entry_ref = has_head ? head_metrics[name] : base_metrics[name]
        tier = String(entry_ref["tier"])
        policy = TIER_POLICIES[tier]

        base_str = has_base ? format_duration(Float64(base_metrics[name]["value_ns"])) : ""
        head_str = has_head ? format_duration(Float64(head_metrics[name]["value_ns"])) : ""
        ratio_str = ""
        delta_str = ""
        notes_str = has_head ? extra_note(head_metrics[name]) : ""
        confirm_str = ""
        status = ""

        if has_base && has_head
            b_ns = Float64(base_metrics[name]["value_ns"])
            h_ns = Float64(head_metrics[name]["value_ns"])
            if b_ns > 0.0
                ratio_str = @sprintf("%.3fx", h_ns / b_ns)
            end
            delta_str = format_signed_delta(h_ns - b_ns)

            first_fail = evaluate_pair(base_metrics[name], head_metrics[name])
            if first_fail.is_failure
                confirm_str, status, confirmed = evaluate_confirmation(
                    confirm, name, first_fail
                )
                confirmed && push!(confirmed_regressions, "$name ($status)")
            elseif b_ns > 0.0 &&
                (h_ns / b_ns < inv(policy.fail_ratio)) &&
                ((b_ns - h_ns) >= policy.min_delta_ns)
                status = "faster"
            end
        end

        if has_confirm
            println(
                io,
                "| ",
                policy.label,
                " | `",
                name,
                "` | ",
                base_str,
                " | ",
                head_str,
                " | ",
                ratio_str,
                " | ",
                delta_str,
                " | ",
                notes_str,
                " | ",
                confirm_str,
                " | ",
                status,
                " |",
            )
        else
            println(
                io,
                "| ",
                policy.label,
                " | `",
                name,
                "` | ",
                base_str,
                " | ",
                head_str,
                " | ",
                ratio_str,
                " | ",
                delta_str,
                " | ",
                notes_str,
                " | ",
                status,
                " |",
            )
        end
    end

    println(io)
    println(
        io,
        "Gates (confirmed on reverse-order pass): warm >1.25x & >=1 us, ",
        "cold >1.25x & >=15 ms (or cold-warm >1.0 s), load >1.15x & >=50 ms, ",
        "precompile >1.20x & >=2.0 s.",
    )
    if !isempty(confirmed_regressions)
        println(io)
        println(io, "Confirmed regressions: ", length(confirmed_regressions))
        for item in confirmed_regressions
            println(io, "- `", item, "`")
        end
    end
    return String(take!(io)), confirmed_regressions
end

function run_cli(args::Vector{String})::Int
    write_flagged = ""
    confirm_base_path = ""
    confirm_head_path = ""
    do_check = false
    positional = String[]

    for arg in args
        if startswith(arg, "--write-flagged=")
            write_flagged = String(split(arg, '='; limit=2)[2])
        elseif startswith(arg, "--confirm-base=")
            confirm_base_path = String(split(arg, '='; limit=2)[2])
        elseif startswith(arg, "--confirm-head=")
            confirm_head_path = String(split(arg, '='; limit=2)[2])
        elseif arg == "--check"
            do_check = true
        else
            push!(positional, arg)
        end
    end

    length(positional) == 2 || error("Expected 2 positional arguments: base.toml head.toml")
    base_meta, base_metrics = read_report(positional[1])
    head_meta, head_metrics = read_report(positional[2])

    if !isempty(write_flagged)
        flagged = flagged_metrics(base_metrics, head_metrics)
        write(write_flagged, isempty(flagged) ? "" : join(flagged, '\n') * "\n")
        return 0
    end

    if xor(isempty(confirm_base_path), isempty(confirm_head_path))
        error("--confirm-base and --confirm-head must be provided together")
    end
    report, regressions = if !isempty(confirm_base_path)
        _, cb = read_report(confirm_base_path)
        _, ch = read_report(confirm_head_path)
        build_report(
            base_meta, head_meta, base_metrics, head_metrics, ConfirmationRuns(cb, ch)
        )
    else
        build_report(base_meta, head_meta, base_metrics, head_metrics, NoConfirmation())
    end

    print(report)
    if do_check && !isempty(regressions)
        println(stderr, "Confirmed four-timing regressions:")
        for item in regressions
            println(stderr, "  - ", item)
        end
        return 1
    end
    return 0
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(run_cli(copy(ARGS)))
end
