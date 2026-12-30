using QuestBase
using Test
using Aqua
using CheckConcreteStructs: all_concrete
using ExplicitImports

function non_concrete_named_structs(mod::Module)::Vector{Symbol}
    bad = Symbol[]
    for nm in names(mod; all=true)
        isdefined(mod, nm) || continue
        startswith(String(nm), "#") && continue
        v = getfield(mod, nm)
        v isa Type || continue
        t = Base.unwrap_unionall(v)
        t isa DataType || continue
        t.name.module === mod || continue
        isabstracttype(t) && continue
        t <: Function && continue
        all_concrete(v) || push!(bad, nm)
    end
    return bad
end

@testset "QuestBase Static Quality Gates" begin
    @testset "Concrete structs" begin
        @test isempty(non_concrete_named_structs(QuestBase))
        @test all_concrete(QuestBase)
    end

    @testset "ExplicitImports" begin
        @test check_no_implicit_imports(QuestBase) === nothing
        @test check_no_stale_explicit_imports(QuestBase) === nothing
        @test check_all_explicit_imports_via_owners(QuestBase) === nothing
        # `maketerm` is owned by TermInterface and re-exported by SymbolicUtils; QuestBase
        # accesses it via SymbolicUtils to avoid adding a direct TermInterface dependency.
        @test check_all_qualified_accesses_via_owners(QuestBase; ignore=(:maketerm,)) ===
            nothing
        @test check_no_self_qualified_accesses(QuestBase) === nothing
    end

    @testset "Aqua" begin
        Aqua.test_ambiguities([QuestBase])
        Aqua.test_all(QuestBase; persistent_tasks=false)
    end

    @testset "Load-time method invalidations" begin
        probe = """
        proj = Base.parsed_toml(joinpath($(repr(dirname(dirname(@__DIR__)))), "Project.toml"))
        for (name, uuid) in sort!(collect(get(proj, "deps", Dict())); by=first)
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
end
