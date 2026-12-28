using HarmonicSteadyState
using HarmonicBalance
using HarmonicSteadyState:
    OrderedDict,
    CompletenessLevel,
    PhysicalPointSolutions,
    certificate,
    branch_count,
    get_branch
using Test

@testset "PhysicalOnly Storage, Accessors, Stitching, and Certificate" begin
    @variables α ω ω0 F γ t x(t)
    diff_eq = DifferentialEquation(
        d(x, t, 2) + γ * d(x, t) + ω0^2 * x + α * x^3 ~ F * cos(ω * t), x
    )
    add_harmonic!(diff_eq, x, ω)
    heq = get_harmonic_equations(diff_eq)
    fixed = OrderedDict(α => 1.0, ω0 => 1.0, γ => 0.02, F => 0.05)
    varied = OrderedDict(ω => collect(range(0.9, 1.3, 12)))

    res_all = get_steady_states(
        heq,
        WarmUp(Polyhedral(); show_progress=false, storage=AllSolutions()),
        varied,
        fixed,
    )
    res_phys = get_steady_states(
        heq, WarmUp(AutoStart(); show_progress=false, storage=PhysicalOnly()), varied, fixed
    )

    @test res_phys.solutions isa Vector{PhysicalPointSolutions}
    @test is_complete(res_phys)
    @test certificate(res_phys).level == CompletenessLevel.PROVEN_HOMOTOPY

    # Exact physical & stable counts match AllSolutions across the entire sweep (including folds)
    @test phase_diagram(res_phys; class="physical") ==
        phase_diagram(res_all; class="physical")
    @test phase_diagram(res_phys; class="stable") == phase_diagram(res_all; class="stable")

    # Verify branch-indexed accessors stay consistent across fold births and deaths
    nb = branch_count(res_phys)
    @test nb >= 3
    for b in 1:nb
        br = get_branch(res_phys, b)
        cl = get_class(res_phys, b, "physical")
        @test length(br) == length(varied[ω])
        @test length(cl) == length(varied[ω])
        for i in eachindex(br)
            if cl[i]
                @test all(isfinite, br[i])
                s_dict = get_single_solution(res_phys; branch=b, index=i)
                @test all(isfinite, values(s_dict))
            else
                @test all(isnan, br[i])
            end
        end
    end

    # Attractors match
    att_phys = attractors(res_phys; class="stable")
    att_all = attractors(res_all; class="stable")
    for i in eachindex(att_phys)
        @test length(att_phys[i]) == length(att_all[i])
    end

    # transform_solutions & get_branches
    amp = get_branches(res_phys, "sqrt(u1^2 + v1^2)"; class="physical")
    @test length(amp) == nb
    @test any(v -> any(isfinite, v), amp)

    # AllSolutions max_bytes guard
    @test_throws ArgumentError get_steady_states(
        heq,
        WarmUp(Polyhedral(); show_progress=false, storage=AllSolutions(; max_bytes=16)),
        varied,
        fixed,
    )

    # Exact gated Hungarian matching (dummy cost = 0.5 * gate_sq)
    g = 1.0
    C_gate = [0.7g 0.9g; 0.9g 10.0g]
    @test HarmonicSteadyState.min_weight_assignment_gated(C_gate, g) == [2, 1]

    # Public sort_solutions, phase_diagram with class="all" + not_class, classify_solutions!, filter_result!
    @test HarmonicSteadyState.sort_solutions(
        res_phys.solutions, NearestSorting(); show_progress=false
    ) isa Vector{PhysicalPointSolutions}
    @test phase_diagram(res_phys; class="all", not_class=["stable"]) ==
        phase_diagram(res_all; class="physical", not_class=["stable"])
    classify_solutions!(res_phys, "u1^2 + v1^2 > 0.01", "large_amp")
    classify_solutions!(res_phys, s -> s[1]^2 + s[2]^2 > 0.01, "large_amp_fn")
    @test res_phys.classes["large_amp"] == res_phys.classes["large_amp_fn"]

    res_filt = deepcopy(res_phys)
    filter_result!(res_filt, "stable")
    # Every surviving branch ID must satisfy "stable" at least once across the sweep
    stable_ids = Set{Int}()
    for i in eachindex(res_phys.solutions)
        ps = res_phys.solutions[i]
        for s in 1:length(ps)
            res_phys.classes["stable"][i][s] &&
                push!(stable_ids, HarmonicSteadyState.branch_id_at_slot(ps, s))
        end
    end
    for i in eachindex(res_filt.solutions)
        ps = res_filt.solutions[i]
        for s in 1:length(ps)
            @test HarmonicSteadyState.branch_id_at_slot(ps, s) in stable_ids
        end
    end

    # 2D sweep with PhysicalOnly + NearestSorting and HilbertSorting
    varied_2d = OrderedDict(ω => [0.95, 1.05, 1.15], F => [0.03, 0.06])
    fixed_2d = OrderedDict(α => 1.0, ω0 => 1.0, γ => 0.02)
    res_2d = get_steady_states(
        heq,
        WarmUp(AutoStart(); show_progress=false, storage=PhysicalOnly()),
        varied_2d,
        fixed_2d;
        sorting=HilbertSorting(),
    )
    @test res_2d.solutions isa Matrix{PhysicalPointSolutions}
    @test is_complete(res_2d)
    @test HarmonicSteadyState.sort_solutions(
        res_2d.solutions, NearestSorting(); show_progress=false
    ) isa Matrix{PhysicalPointSolutions}

    # CompletenessCertificate show for paths_tracked == 0 homotopy INCOMPLETE does not print unverified=0
    c_inc = HarmonicSteadyState.CompletenessCertificate(;
        level=CompletenessLevel.INCOMPLETE, method="auto_exceeds_max_paths", paths_tracked=0
    )
    s_inc = sprint(show, c_inc)
    @test occursin("paths=0", s_inc)
    @test !occursin("unverified=", s_inc)
end
