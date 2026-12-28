using HarmonicSteadyState
using Test
using Aqua
using CheckConcreteStructs: all_concrete
using ExplicitImports
using HarmonicSteadyState.HomotopyContinuation: System
# Load the extension triggers so the extensions below are checked.
using OrdinaryDiffEqTsit5: OrdinaryDiffEqTsit5
using SteadyStateDiffEq: SteadyStateDiffEq
using Plots: Plots
using Latexify: Latexify
using QuantumCumulants: QuantumCumulants

@testset "Concretely typed" begin
    @test all_concrete(
        HarmonicSteadyState.WarmUp{
            HarmonicSteadyState.Polyhedral,
            HarmonicSteadyState.AutoCoordinates,
            HarmonicSteadyState.HomotopyContinuation.ThreadedExecutor,
            HarmonicSteadyState.AllSolutions,
        },
    )
    @test all_concrete(
        HarmonicSteadyState.WarmUp{
            HarmonicSteadyState.AutoStart,
            HarmonicSteadyState.AutoCoordinates,
            HarmonicSteadyState.HomotopyContinuation.ThreadedExecutor,
            HarmonicSteadyState.PhysicalOnly,
        },
    )
    @test all_concrete(
        HarmonicSteadyState.ContractiveReduction{
            HarmonicSteadyState.HomotopyContinuation.ThreadedExecutor
        },
    )
    @test all_concrete(
        HarmonicSteadyState.AdaptiveSweep{
            HarmonicSteadyState.WarmUp{
                HarmonicSteadyState.AutoStart,
                HarmonicSteadyState.AutoCoordinates,
                HarmonicSteadyState.HomotopyContinuation.ThreadedExecutor,
                HarmonicSteadyState.AllSolutions,
            },
        },
    )
    @test all_concrete(
        HarmonicSteadyState.AlgebraicKrawczyk{
            HarmonicSteadyState.HomotopyContinuation.ThreadedExecutor
        },
    )
    @test all_concrete(HarmonicSteadyState.SweepCertificate{1})
    @test all_concrete(HarmonicSteadyState.SweepCertificate{2})
    @test all_concrete(HarmonicSteadyState.AutoStart)
    @test all_concrete(HarmonicSteadyState.AllSolutions)
    @test all_concrete(HarmonicSteadyState.PhysicalOnly)
    @test all_concrete(HarmonicSteadyState.CompletenessCertificate)
    @test all_concrete(HarmonicSteadyState.PhysicalPointSolutions)
    @test all_concrete(HarmonicSteadyState.SiteSpec)
    @test all_concrete(HarmonicSteadyState.ContractiveNetwork)
    @test all_concrete(HarmonicSteadyState.ContractiveSLPModel)
    @test all_concrete(HarmonicSteadyState.LMICertificate)
    @test all_concrete(HarmonicSteadyState.SchurEvalContext)
    @test all_concrete(HarmonicSteadyState.ContractiveTaskWorkspace)
    @test all_concrete(HarmonicSteadyState.JointSlabSLP)
    @test all_concrete(HarmonicSteadyState.SlabRealWorkspace)
    @test all_concrete(HarmonicSteadyState.SlabComplexWorkspace)
    @test all_concrete(HarmonicSteadyState.NoStabilityCheck)
    @test all_concrete(HarmonicSteadyState.LyapunovStabilityWorkspace)
    @test all_concrete(HarmonicSteadyState.NoSwapAnchor)
    @test all_concrete(HarmonicSteadyState.SwapAnchor)
    @test all_concrete(HarmonicSteadyState.AlgebraicCertifierRealWorkspace)
    @test all_concrete(HarmonicSteadyState.AlgebraicCertifierComplexWorkspace)
    @test all_concrete(
        HarmonicSteadyState.Pointwise{
            HarmonicSteadyState.TotalDegree,
            HarmonicSteadyState.AutoCoordinates,
            HarmonicSteadyState.HomotopyContinuation.ThreadedExecutor,
        },
    )
    @test all_concrete(HarmonicSteadyState.TotalDegree)
    @test all_concrete(HarmonicSteadyState.Polyhedral)
    @test all_concrete(HarmonicSteadyState.AutoCoordinates)
    @test all_concrete(HarmonicSteadyState.WirtingerCoordinates)
    @test all_concrete(HarmonicSteadyState.QuadratureCoordinates)
    @test all_concrete(HarmonicSteadyState.ImplicitJacobian)
    @test all_concrete(HarmonicSteadyState.ADJacobian{Nothing})
    @test all_concrete(HarmonicSteadyState.NearestSorting)
    @test all_concrete(HarmonicSteadyState.HilbertSorting)
    @test all_concrete(HarmonicSteadyState.NoSorting)
    @test all_concrete(HarmonicSteadyState.DefaultClassification)
    @test all_concrete(HarmonicSteadyState.NoClassification)
    @test all_concrete(HarmonicSteadyState.CompiledMatrix)
    @test all_concrete(HarmonicSteadyState.CompiledScalar)
    @test all_concrete(HarmonicSteadyState.CompiledComparison)
    @test all_concrete(HarmonicSteadyState.CompiledImplicitJacobian)
    @test all_concrete(HarmonicSteadyState.CompiledDirectJacobian)
    @test all_concrete(HarmonicSteadyState._ODEVerifier)
end

@testset "Load-time method invalidations" begin
    probe = """
    proj = Base.parsed_toml(joinpath($(repr(dirname(dirname(@__DIR__)))), "Project.toml"))
    for (name, uuid) in sort!(collect(proj["deps"]); by=first)
        try
            Base.require(Base.PkgId(Base.UUID(uuid), name))
        catch
        end
    end
    raw = ccall(:jl_debug_method_invalidation, Any, (Cint,), 1)
    try
        @eval using HarmonicSteadyState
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

@testset "ExplicitImports" begin
    @test check_no_implicit_imports(HarmonicSteadyState) == nothing
    @test check_all_explicit_imports_via_owners(HarmonicSteadyState) == nothing
    # @test check_all_explicit_imports_are_public(HarmonicSteadyState) == nothing
    @test check_no_stale_explicit_imports(HarmonicSteadyState) == nothing
    @test check_all_qualified_accesses_via_owners(HarmonicSteadyState) == nothing
    # @test check_all_qualified_accesses_are_public(HarmonicSteadyState) == nothing
    @test check_no_self_qualified_accesses(HarmonicSteadyState) == nothing
end

@testset "Code quality" begin
    TimeEvolution = Base.get_extension(HarmonicSteadyState, :TimeEvolution)
    SciMLBaseExt = Base.get_extension(HarmonicSteadyState, :SciMLBaseExt)
    SteadyStateDiffEqExt = Base.get_extension(HarmonicSteadyState, :SteadyStateDiffEqExt)
    PlotsExt = Base.get_extension(HarmonicSteadyState, :PlotsExt)
    PlotsTimeEvolutionExt = Base.get_extension(HarmonicSteadyState, :PlotsTimeEvolutionExt)
    QuantumCumulantsExt = Base.get_extension(HarmonicSteadyState, :QuantumCumulantsExt)

    Aqua.test_ambiguities([HarmonicSteadyState])
    Aqua.test_all(
        HarmonicSteadyState;
        piracies=(treat_as_own=[System],),
        ambiguities=false,
        persistent_tasks=false,
    )
    for mod in [
        TimeEvolution,
        SciMLBaseExt,
        SteadyStateDiffEqExt,
        PlotsExt,
        PlotsTimeEvolutionExt,
        QuantumCumulantsExt,
    ]
        @test check_no_stale_explicit_imports(mod) == nothing
        @test check_all_explicit_imports_via_owners(mod) == nothing
        # Aqua.test_ambiguities(mod)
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
