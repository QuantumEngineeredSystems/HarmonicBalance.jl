using Pkg: Pkg
using TOML: TOML

# Run a package's JET quality script inside a minimal isolated environment containing only
# the target package, Test, and JET (plus Symbolics for QuestBase's per-feature checks).
# This avoids instantiating and precompiling heavy test-only dependencies (Plots,
# QuantumCumulants, OrdinaryDiffEq, ModelingToolkitBase).

length(ARGS) == 2 || error("usage: julia scripts/run_jet.jl PKG_DIR JET_SCRIPT")

const REPO_ROOT = normpath(joinpath(@__DIR__, ".."))
pkg_dir = abspath(ARGS[1])
script = abspath(ARGS[2])

pkg_toml = TOML.parsefile(joinpath(pkg_dir, "Project.toml"))
pkg_name = pkg_toml["name"]

deps = Dict{String,Any}(
    "JET" => "c3a54625-cd67-489e-a8e7-0a5a0ff4e31b",
    "QuestBase" => "7e80f742-43d6-403d-a9ea-981410111d43",
    "Test" => "8dfed614-e22c-5e08-85e1-65c5234f0b40",
    pkg_name => pkg_toml["uuid"],
)
if pkg_name == "QuestBase"
    deps["Symbolics"] = "0c5d862f-8b57-4792-8d23-62f2024744c7"
end

sources = Dict{String,Any}(
    "QuestBase" => Dict("path" => joinpath(REPO_ROOT, "lib", "QuestBase")),
    pkg_name => Dict("path" => pkg_dir),
)
if haskey(pkg_toml, "sources")
    pkg_deps = get(pkg_toml, "deps", Dict{String,Any}())
    for (src_name, src_spec) in pkg_toml["sources"]
        resolved_spec = if src_spec isa AbstractDict && haskey(src_spec, "path")
            merge(
                Dict{String,Any}(src_spec),
                Dict("path" => normpath(joinpath(pkg_dir, src_spec["path"]))),
            )
        else
            src_spec
        end
        sources[src_name] = resolved_spec
        haskey(pkg_deps, src_name) && (deps[src_name] = pkg_deps[src_name])
    end
end

proj = Dict{String,Any}(
    "deps" => deps,
    "compat" => Dict{String,Any}("JET" => "0.12, 0.13"),
    "sources" => sources,
)

mktempdir() do env_dir
    open(io -> TOML.print(io, proj), joinpath(env_dir, "Project.toml"), "w")
    Pkg.activate(env_dir)
    Pkg.instantiate()
    Pkg.precompile()
    return run(`$(Base.julia_cmd()) --startup-file=no --project=$env_dir $script`)
end
