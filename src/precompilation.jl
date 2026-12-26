@compile_workload begin
    let
        @variables t T Ω γ F α ω
        @variables x(t)
        nat = d(x, t, 2) + γ * d(x, t) + Ω^2 * x + α * x^3 ~ F * cos(ω * t)
        dEOM = DifferentialEquation(nat, x)
        add_harmonic!(dEOM, x, ω)
        get_harmonic_equations(dEOM)
        get_harmonic_equations(dEOM; slow_time=T, fast_time=t)
        get_krylov_equations(dEOM; order=2)
    end
end
