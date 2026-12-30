@compile_workload begin
    let
        # Execute a tiny real 2-point Duffing workflow so PrecompileTools tags the exact
        # runtime-dispatched WarmUp / Pointwise / Result / transform_solutions methods
        # without compiling unused Certification, Contractive, or ComplexF64 branches.
        t = declare_variable("t")
        Ω = declare_variable("Ω")
        γ = declare_variable("γ")
        F = declare_variable("F")
        α = declare_variable("α")
        ω = declare_variable("ω")
        x = declare_variable("x", t)
        u1 = declare_variable("u1", t)
        v1 = declare_variable("v1", t)

        nat = Symbolics.Equation(
            d(x, t, 2) + γ * d(x, t) + Ω^2 * x + α * x^3, F * cos(ω * t)
        )
        de = DifferentialEquation(nat, x)
        QuestBase.add_harmonic!(de, x, ω)
        hvars = QuestBase.HarmonicVariable[
            QuestBase.HarmonicVariable(u1, "u₁", CosineQuadrature, ω, x),
            QuestBase.HarmonicVariable(v1, "v₁", QuestBase.SineQuadrature, ω, x),
        ]
        eqs = Symbolics.Equation[
            Symbolics.Equation(
                2 * ω * d(v1, t) +
                γ * d(u1, t) +
                (Ω^2 - ω^2) * u1 +
                γ * ω * v1 +
                (3 // 4) * α * (u1^3 + u1 * v1^2),
                F,
            ),
            Symbolics.Equation(
                -2 * ω * d(u1, t) + γ * d(v1, t) + (Ω^2 - ω^2) * v1 - γ * ω * u1 +
                (3 // 4) * α * (v1^3 + v1 * u1^2),
                Num(0),
            ),
        ]
        eom = HarmonicEquation(eqs, hvars, de)
        swept = ω => range(0.9, 1.1, 2)
        fixed = (Ω => 1.0, γ => 0.01, α => 1.0, F => 0.01)

        res = get_steady_states(eom, WarmUp(; show_progress=false), swept, fixed)
        get_steady_states(eom, Pointwise(Polyhedral(); show_progress=false), swept, fixed)
        transform_solutions(res, "sqrt(u1^2 + v1^2)")
        show(IOBuffer(), res)
    end
end
