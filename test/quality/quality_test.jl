using HarmonicBalance
using Test
using Aqua
using ExplicitImports
# Load the extension triggers so the extensions below are checked.
using ModelingToolkitBase: ModelingToolkitBase

@testset "Load-time method invalidations" begin
    probe = """
    proj = Base.parsed_toml(joinpath($(repr(dirname(dirname(@__DIR__)))), "Project.toml"))
    for section in ("deps", "weakdeps")
        haskey(proj, section) || continue
        for (name, uuid) in sort!(collect(proj[section]); by=first)
            Base.require(Base.PkgId(Base.UUID(uuid), name))
        end
    end
    raw = ccall(:jl_debug_method_invalidation, Any, (Cint,), 1)
    try
        @eval using HarmonicBalance
    finally
        ccall(:jl_debug_method_invalidation, Any, (Cint,), 0)
    end
    println("RAW_INVS=", length(raw))
    """
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) -e $probe`
    out = read(cmd, String)
    m = match(r"RAW_INVS=(\d+)", out)
    @test m !== nothing
    @test parse(Int, m.captures[1]) == 0
end

@testset "Code quality" begin
    ModelingToolkitBaseExt = Base.get_extension(HarmonicBalance, :ModelingToolkitBaseExt)

    @test check_no_implicit_imports(HarmonicBalance) === nothing
    @test check_no_stale_explicit_imports(HarmonicBalance) === nothing
    @test check_all_explicit_imports_via_owners(HarmonicBalance) === nothing
    Aqua.test_ambiguities([HarmonicBalance])
    Aqua.test_all(HarmonicBalance; persistent_tasks=false)
    for mod in [ModelingToolkitBaseExt]
        @test check_no_stale_explicit_imports(mod) == nothing
        @test check_all_explicit_imports_via_owners(mod) == nothing
        Aqua.test_all(
            mod;
            deps_compat=false,
            ambiguities=false,
            piracies=false,
            stale_deps=false,
            project_extras=false,
            persistent_tasks=false,
        )
    end
end
