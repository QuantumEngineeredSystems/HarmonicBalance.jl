using Pkg: Pkg
using TOML: TOML

# Run a package's quality gate (`jet`, `static`, or `kernels`) inside a minimal isolated
# environment containing only the target package and that gate's lightweight dependencies.
# This avoids instantiating and precompiling heavy test-only dependencies (Plots,
# QuantumCumulants, OrdinaryDiffEq, ModelingToolkitBase).

length(ARGS) == 3 || error("usage: julia scripts/run_quality.jl PKG_DIR GATE SCRIPT")

const REPO_ROOT = normpath(joinpath(@__DIR__, ".."))
pkg_dir = abspath(ARGS[1])
gate = ARGS[2]
script = abspath(ARGS[3])

pkg_toml = TOML.parsefile(joinpath(pkg_dir, "Project.toml"))
pkg_name = pkg_toml["name"]

deps = Dict{String,Any}(
    "QuestBase" => "7e80f742-43d6-403d-a9ea-981410111d43",
    "Test" => "8dfed614-e22c-5e08-85e1-65c5234f0b40",
    pkg_name => pkg_toml["uuid"],
)
compat = Dict{String,Any}()

if gate == "jet"
    deps["JET"] = "c3a54625-cd67-489e-a8e7-0a5a0ff4e31b"
    compat["JET"] = "0.12, 0.13"
    if pkg_name == "QuestBase"
        deps["Symbolics"] = "0c5d862f-8b57-4792-8d23-62f2024744c7"
    end
elseif gate == "static"
    deps["Aqua"] = "4c88cf16-eb10-579e-8560-4a9242c79595"
    deps["CheckConcreteStructs"] = "73c92db5-9da6-4938-911a-6443a7e94a58"
    deps["ExplicitImports"] = "7d51a73a-1435-4ff3-83d9-f097790105c7"
elseif gate == "kernels"
    deps["Symbolics"] = "0c5d862f-8b57-4792-8d23-62f2024744c7"
    deps["SymbolicUtils"] = "d1185830-fcd6-423d-90d6-eec64667417b"
    if pkg_name == "HarmonicSteadyState"
        deps["HarmonicBalance"] = "e13b9ff6-59c3-11ec-14b1-f3d2cc6c135e"
        deps["OrderedCollections"] = "bac558e1-5e72-5ebc-8fee-abe8a469f55d"
    end
else
    error("Unknown gate: $gate (expected jet, static, or kernels)")
end

sources = Dict{String,Any}(
    "QuestBase" => Dict("path" => joinpath(REPO_ROOT, "lib", "QuestBase")),
    pkg_name => Dict("path" => pkg_dir),
)
if haskey(deps, "HarmonicBalance")
    sources["HarmonicBalance"] = Dict("path" => REPO_ROOT)
end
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

proj = Dict{String,Any}("deps" => deps, "sources" => sources)
!isempty(compat) && (proj["compat"] = compat)

mktempdir() do env_dir
    open(io -> TOML.print(io, proj), joinpath(env_dir, "Project.toml"), "w")
    Pkg.activate(env_dir)
    Pkg.instantiate()
    Pkg.precompile()
    return run(`$(Base.julia_cmd()) --startup-file=no --project=$env_dir $script`)
end
