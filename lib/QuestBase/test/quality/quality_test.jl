using QuestBase
using Test
using Aqua
using CheckConcreteStructs: all_concrete
using ExplicitImports
using ModelingToolkitBase: ModelingToolkitBase
using QuantumCumulants: QuantumCumulants

@testset "Concretely typed" begin
    @test all_concrete(QuestBase.DifferentialEquation)
    @test all_concrete(QuestBase.HarmonicVariable)
    @test all_concrete(QuestBase.HarmonicEquation{QuestBase.DifferentialEquation})
    @test all_concrete(QuestBase.SparsePolynomial{Int128})
    @test all_concrete(QuestBase.AtomTable)
    @test all_concrete(QuestBase.DenominatorGroups{Rational{Int}})
end

@testset "Load-time method invalidations" begin
    probe = """
    proj = Base.parsed_toml(joinpath($(repr(dirname(dirname(@__DIR__)))), "Project.toml"))
    for section in ("deps", "weakdeps")
        for (name, uuid) in sort!(collect(get(proj, section, Dict())); by=first)
            Base.require(Base.PkgId(Base.UUID(uuid), name))
        end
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
    ModelingToolkitBaseExt = Base.get_extension(QuestBase, :ModelingToolkitBaseExt)
    QuantumCumulantsExt = Base.get_extension(QuestBase, :QuantumCumulantsExt)

    @test check_no_implicit_imports(QuestBase) === nothing
    @test check_no_stale_explicit_imports(QuestBase) === nothing
    @test check_all_explicit_imports_via_owners(QuestBase) === nothing
    Aqua.test_ambiguities([QuestBase])
    Aqua.test_all(QuestBase; persistent_tasks=false)
    for mod in [ModelingToolkitBaseExt, QuantumCumulantsExt]
        @test check_no_stale_explicit_imports(mod) === nothing
        @test check_all_explicit_imports_via_owners(mod) === nothing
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
