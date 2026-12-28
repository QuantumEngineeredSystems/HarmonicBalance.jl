using QuestBase
using Test
using Aqua
using CheckConcreteStructs: all_concrete
using ExplicitImports

@testset "Concretely typed" begin
    @test all_concrete(QuestBase.HarmonicVariable)
    @test all_concrete(QuestBase.HarmonicEquation{QuestBase.DifferentialEquation})
    @test all_concrete(QuestBase.SparsePoly{Int128})
    @test all_concrete(QuestBase.RingAtoms)
end

@testset "Load-time method invalidations" begin
    probe = """
    proj = Base.parsed_toml(joinpath($(repr(dirname(dirname(@__DIR__)))), "Project.toml"))
    for (name, uuid) in sort!(collect(proj["deps"]); by=first)
        Base.require(Base.PkgId(Base.UUID(uuid), name))
    end
    raw = ccall(:jl_debug_method_invalidation, Any, (Cint,), 1)
    try
        @eval using QuestBase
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
    @test check_no_implicit_imports(QuestBase) === nothing
    @test check_no_stale_explicit_imports(QuestBase) === nothing
    @test check_all_explicit_imports_via_owners(QuestBase) === nothing
    Aqua.test_ambiguities([QuestBase])
    Aqua.test_all(QuestBase;)
end
