using HarmonicSteadyState
using HarmonicBalance
using HarmonicSteadyState:
    OrderedDict, CompletenessLevel, SlabStatus, certificate, declare_variable
using Random: MersenneTwister
using Test

function _same_real_set_cap(
    A::Vector{Vector{Float64}}, B::Vector{Vector{Float64}}; tol::Float64=1e-5
)::Bool
    length(A) == length(B) || return false
    used = falses(length(B))
    for a in A
        found = false
        for (j, b) in enumerate(B)
            used[j] && continue
            if maximum(abs, a .- b; init=0.0) <= tol * max(1.0, maximum(abs, a; init=0.0))
                used[j] = true
                found = true
                break
            end
        end
        found || return false
    end
    return true
end

function _extract_real_all_cap(res, idx::Int; im_tol::Float64=1e-5)::Vector{Vector{Float64}}
    out = Vector{Float64}[]
    for s in res.solutions[idx]
        if all(c -> isfinite(c) && abs(imag(c)) < im_tol, s)
            push!(out, Float64[real(c) for c in s])
        end
    end
    return HarmonicSteadyState.deduplicate_real_solutions!(out; tol=1e-5)
end

function _extract_real_phys_cap(res, idx::Int)::Vector{Vector{Float64}}
    ps = res.solutions[idx]
    return [Vector{Float64}(ps[s]) for s in 1:length(ps)]
end

@testset "ContractiveReduction Certified Real Solver" begin
    @testset "N=40 Disordered Monostable Chain (m=0, R=1, CERTIFIED_CAP)" begin
        N = 40
        rng = MersenneTwister(101)
        @variables t ω γ J F
        xs = [declare_variable("xm_$i", t) for i in 1:N]
        ω0s = [1.25 + 0.3 * rand(rng) for _ in 1:N]
        αs = [0.8 + 0.4 * rand(rng) for _ in 1:N]
        eqs = [
            d(xs[i], t, 2) + γ * d(xs[i], t) + ω0s[i]^2 * xs[i] + αs[i] * xs[i]^3 -
            J * ((i > 1 ? xs[i - 1] : 0) + (i < N ? xs[i + 1] : 0)) ~ F * cos(ω * t) for
            i in 1:N
        ]
        de = DifferentialEquation(eqs, xs)
        for xi in xs
            add_harmonic!(de, xi, ω)
        end
        heq = get_harmonic_equations(de)
        fixed = OrderedDict(γ => 0.1, J => 0.05, F => 0.1)
        varied = OrderedDict(ω => [1.0, 1.05])

        res = get_steady_states(
            heq, ContractiveReduction(; max_active=0, show_progress=false), varied, fixed
        )
        @test is_complete(res)
        @test is_box_complete(res)
        @test certificate(res).level == CompletenessLevel.CERTIFIED_CAP
        @test certificate(res).margin > 0.0
        @test phase_diagram(res; class="physical") == [1, 1]
    end

    @testset "N=4 Disordered Bistable Chain (m=2): Cross-Validation vs Polyhedral" begin
        N = 4
        @variables t ω γ α J F
        xs = [declare_variable("xb_$i", t) for i in 1:N]
        ω0s = [0.92, 1.35, 0.90, 1.40]
        eqs = [
            d(xs[i], t, 2) + γ * d(xs[i], t) + ω0s[i]^2 * xs[i] + α * xs[i]^3 -
            J * ((i > 1 ? xs[i - 1] : 0) + (i < N ? xs[i + 1] : 0)) ~ F * cos(ω * t) for
            i in 1:N
        ]
        de = DifferentialEquation(eqs, xs)
        for xi in xs
            add_harmonic!(de, xi, ω)
        end
        heq = get_harmonic_equations(de)
        fixed = OrderedDict(γ => 0.02, α => 1.0, J => 0.03, F => 0.035)
        varied = OrderedDict(ω => [1.05])

        r_cap = get_steady_states(
            heq,
            ContractiveReduction(; max_active=4, show_progress=false),
            varied,
            fixed;
            sorting=NoSorting(),
        )
        r_hc = get_steady_states(
            heq,
            WarmUp(Polyhedral(); show_progress=false, storage=AllSolutions()),
            varied,
            fixed;
            sorting=NoSorting(),
        )
        @test is_complete(r_cap)
        @test certificate(r_cap).level == CompletenessLevel.CERTIFIED_CAP
        @test length(r_cap.solutions[1]) == 9
        @test _same_real_set_cap(
            _extract_real_phys_cap(r_cap, 1), _extract_real_all_cap(r_hc, 1)
        )
    end

    @testset "N=20 Disordered Non-Reciprocal Chain (m=2, 40 Real Vars, CERTIFIED_CAP)" begin
        N = 20
        rng = MersenneTwister(202)
        @variables t ω γ α F
        xs = [declare_variable("xnr_$i", t) for i in 1:N]
        ω0s = [i in (6, 14) ? 0.91 : (1.30 + 0.25 * rand(rng)) for i in 1:N]
        eqs = [
            d(xs[i], t, 2) + γ * d(xs[i], t) + ω0s[i]^2 * xs[i] + α * xs[i]^3 -
            (i > 1 ? 0.08 * xs[i - 1] : 0) - (i < N ? 0.008 * xs[i + 1] : 0) ~
            F * cos(ω * t) for i in 1:N
        ]
        de = DifferentialEquation(eqs, xs)
        for xi in xs
            add_harmonic!(de, xi, ω)
        end
        heq = get_harmonic_equations(de)
        fixed = OrderedDict(γ => 0.02, α => 1.0, F => 0.035)
        varied = OrderedDict(ω => [1.05])

        r_nr = get_steady_states(
            heq,
            ContractiveReduction(; max_active=4, show_progress=false),
            varied,
            fixed;
            sorting=NoSorting(),
        )
        @test is_complete(r_nr)
        @test certificate(r_nr).level == CompletenessLevel.CERTIFIED_CAP
        @test length(r_nr.solutions[1]) == 9
    end

    @testset "Van der Pol, Competing Cubic-Quintic, H=[0,1], & KPO" begin
        @variables t ω γ η α F x(t)
        de = DifferentialEquation(
            d(x, t, 2) + (γ + η * x^2) * d(x, t) + 0.8^2 * x + α * x^3 ~ F * cos(ω * t), x
        )
        add_harmonic!(de, x, ω)
        heq = get_harmonic_equations(de)
        fixed = OrderedDict(γ => 0.1, η => 2.0, α => 1.0, F => 0.5)
        varied = OrderedDict(ω => [1.2])
        r_vdp = get_steady_states(
            heq, ContractiveReduction(; max_active=0, show_progress=false), varied, fixed
        )
        r_hc = get_steady_states(
            heq, WarmUp(Polyhedral(); show_progress=false), varied, fixed
        )
        @test is_complete(r_vdp)
        @test _same_real_set_cap(
            _extract_real_phys_cap(r_vdp, 1), _extract_real_all_cap(r_hc, 1)
        )

        @variables t ω γ α3 α5 F x(t)
        de_cq = DifferentialEquation(
            d(x, t, 2) + γ * d(x, t) + 1.8^2 * x + α3 * x^3 + α5 * x^5 ~ F * cos(ω * t), x
        )
        add_harmonic!(de_cq, x, ω)
        heq_cq = get_harmonic_equations(de_cq)
        r_cq = get_steady_states(
            heq_cq,
            ContractiveReduction(; max_active=2, show_progress=false),
            OrderedDict(ω => [1.0]),
            OrderedDict(γ => 0.1, α3 => -0.5, α5 => 1.0, F => 0.4),
        )
        r_cq_hc = get_steady_states(
            heq_cq,
            WarmUp(Polyhedral(); show_progress=false),
            OrderedDict(ω => [1.0]),
            OrderedDict(γ => 0.1, α3 => -0.5, α5 => 1.0, F => 0.4),
        )
        @test is_complete(r_cq)
        @test _same_real_set_cap(
            _extract_real_phys_cap(r_cq, 1), _extract_real_all_cap(r_cq_hc, 1)
        )

        @variables t ω γ β α F0 F1 x(t)
        de_dc = DifferentialEquation(
            d(x, t, 2) + γ * d(x, t) + 1.6^2 * x + β * x^2 + α * x^3 ~ F0 + F1 * cos(ω * t),
            x,
        )
        add_harmonic!(de_dc, x, 0)
        add_harmonic!(de_dc, x, ω)
        heq_dc = get_harmonic_equations(de_dc)
        r_dc = get_steady_states(
            heq_dc,
            ContractiveReduction(; max_active=2, show_progress=false),
            OrderedDict(ω => [1.0]),
            OrderedDict(γ => 0.1, β => 0.4, α => 1.0, F0 => 0.2, F1 => 0.3),
        )
        r_dc_hc = get_steady_states(
            heq_dc,
            WarmUp(Polyhedral(); show_progress=false),
            OrderedDict(ω => [1.0]),
            OrderedDict(γ => 0.1, β => 0.4, α => 1.0, F0 => 0.2, F1 => 0.3),
        )
        @test is_complete(r_dc)
        @test _same_real_set_cap(
            _extract_real_phys_cap(r_dc, 1), _extract_real_all_cap(r_dc_hc, 1)
        )

        @variables t ω γ α λ F x(t)
        de_kpo = DifferentialEquation(
            d(x, t, 2) + γ * d(x, t) + (1.0^2 - λ * cos(2 * ω * t)) * x + α * x^3 ~
            F * cos(ω * t),
            x,
        )
        add_harmonic!(de_kpo, x, ω)
        heq_kpo = get_harmonic_equations(de_kpo)
        r_kpo_c = get_steady_states(
            heq_kpo,
            ContractiveReduction(; max_active=1, show_progress=false),
            OrderedDict(ω => [1.03]),
            OrderedDict(γ => 0.04, α => 1.0, λ => 0.25, F => 0.02),
        )
        r_kpo_hc = get_steady_states(
            heq_kpo,
            WarmUp(Polyhedral(); show_progress=false),
            OrderedDict(ω => [1.03]),
            OrderedDict(γ => 0.04, α => 1.0, λ => 0.25, F => 0.02),
        )
        @test is_complete(r_kpo_c)
        @test _same_real_set_cap(
            _extract_real_phys_cap(r_kpo_c, 1), _extract_real_all_cap(r_kpo_hc, 1)
        )
    end

    @testset "General SLP CERTIFIED_BOX: Multi-Harmonic [w, 3w], Cross-Kerr, & Optomechanics" begin
        # 1. Multi-harmonic [w, 3w] Duffing inside physical amplitude box (CERTIFIED_BOX)
        @variables t ω γ α F x(t)
        de_mh = DifferentialEquation(
            d(x, t, 2) + γ * d(x, t) + 1.0^2 * x + α * x^3 ~ F * cos(ω * t), x
        )
        add_harmonic!(de_mh, x, ω)
        add_harmonic!(de_mh, x, 3 * ω)
        heq_mh = get_harmonic_equations(de_mh)
        r_mh_box = get_steady_states(
            heq_mh,
            ContractiveReduction(; max_active=4, radius=2.0, show_progress=false),
            OrderedDict(ω => [1.1]),
            OrderedDict(γ => 0.08, α => 1.0, F => 0.15);
            sorting=NoSorting(),
        )
        r_mh_hc = get_steady_states(
            heq_mh,
            WarmUp(Polyhedral(); show_progress=false),
            OrderedDict(ω => [1.1]),
            OrderedDict(γ => 0.08, α => 1.0, F => 0.15);
            sorting=NoSorting(),
        )
        @test !is_complete(r_mh_box) # CERTIFIED_BOX must NOT claim global R^n completeness
        @test is_box_complete(r_mh_box)
        @test certificate(r_mh_box).level == CompletenessLevel.CERTIFIED_BOX
        in_box_hc = [s for s in _extract_real_all_cap(r_mh_hc, 1) if maximum(abs, s) <= 2.0]
        @test _same_real_set_cap(_extract_real_phys_cap(r_mh_box, 1), in_box_hc)

        # 2. Cross-Kerr coupled oscillators inside physical box (previously rejected!)
        @variables t ω γ α α_ck F x1(t) x2(t)
        de_ck = DifferentialEquation(
            [
                d(x1, t, 2) + γ * d(x1, t) + 1.0^2 * x1 + α * x1^3 + α_ck * x1 * x2^2 ~
                F * cos(ω * t),
                d(x2, t, 2) + γ * d(x2, t) + 1.2^2 * x2 + α * x2^3 + α_ck * x2 * x1^2 ~
                F * cos(ω * t),
            ],
            [x1, x2],
        )
        add_harmonic!(de_ck, x1, ω)
        add_harmonic!(de_ck, x2, ω)
        heq_ck = get_harmonic_equations(de_ck)
        r_ck_box = get_steady_states(
            heq_ck,
            ContractiveReduction(; max_active=4, radius=2.0, show_progress=false),
            OrderedDict(ω => [1.08]),
            OrderedDict(γ => 0.08, α => 1.0, α_ck => 0.3, F => 0.12);
            sorting=NoSorting(),
        )
        r_ck_hc = get_steady_states(
            heq_ck,
            WarmUp(Polyhedral(); show_progress=false),
            OrderedDict(ω => [1.08]),
            OrderedDict(γ => 0.08, α => 1.0, α_ck => 0.3, F => 0.12);
            sorting=NoSorting(),
        )
        @test is_box_complete(r_ck_box)
        @test certificate(r_ck_box).level == CompletenessLevel.CERTIFIED_BOX
        in_box_ck = [s for s in _extract_real_all_cap(r_ck_hc, 1) if maximum(abs, s) <= 2.0]
        @test _same_real_set_cap(_extract_real_phys_cap(r_ck_box, 1), in_box_ck)

        # 3. Unpaired real coordinate (optomechanics-like 3D bilinear coupling) with explicit `bounds`
        @variables t ω γc γm g F a(t) xm(t)
        de_om = DifferentialEquation(
            [
                d(a, t, 2) + γc * d(a, t) + (1.0 - g * xm) * a ~ F * cos(ω * t),
                d(xm, t, 2) + γm * d(xm, t) + 0.5 * xm - g * a^2 ~ 0,
            ],
            [a, xm],
        )
        add_harmonic!(de_om, a, ω)
        add_harmonic!(de_om, xm, 0)
        heq_om = get_harmonic_equations(de_om)
        hvars_om = HarmonicSteadyState.get_variables(heq_om)
        r_om = get_steady_states(
            heq_om,
            ContractiveReduction(;
                max_active=4,
                bounds=[
                    hvars_om[1] => (-2.0, 2.0),
                    hvars_om[2] => (-2.0, 2.0),
                    hvars_om[3] => (-1.0, 2.0),
                ],
                show_progress=false,
            ),
            OrderedDict(ω => [1.05]),
            OrderedDict(γc => 0.2, γm => 0.1, g => 0.15, F => 0.15);
            sorting=NoSorting(),
        )
        r_om_hc = get_steady_states(
            heq_om,
            WarmUp(Polyhedral(); show_progress=false),
            OrderedDict(ω => [1.05]),
            OrderedDict(γc => 0.2, γm => 0.1, g => 0.15, F => 0.15);
            sorting=NoSorting(),
        )
        @test is_box_complete(r_om)
        @test certificate(r_om).level == CompletenessLevel.CERTIFIED_BOX
        in_box_om = [
            s for s in _extract_real_all_cap(r_om_hc, 1) if
            -2.0 <= s[1] <= 2.0 && -2.0 <= s[2] <= 2.0 && -1.0 <= s[3] <= 2.0
        ]
        @test _same_real_set_cap(_extract_real_phys_cap(r_om, 1), in_box_om)
    end
end
