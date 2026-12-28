@compile_workload begin
    let
        symbolic_pipeline =
            () -> begin
                t = declare_variable("t")
                ω = declare_variable("ω")
                x = declare_variable("x", t)
                de = DifferentialEquation(d(x, t, 2) + ω^2 * x ~ cos(ω * t), x)
                add_harmonic!(de, x, ω)
                rearrange_standard!(de)
                fourier_series((cos(ω * t) + sin(ω * t))^2, t)
                fourier_terms(cos(ω * t)^2, t, [(ω, cos), (ω, sin)])
                drop_powers((x + ω)^3, [x], 2)
                a = declare_variable("a")
                b = declare_variable("b")
                u = declare_variable("u")
                v = declare_variable("v")
                w = declare_variable("w")
                fraction_free_linear_solve([a * u + b * v ~ 1, b * u - a * v ~ 0], [u, v])
                fraction_free_linear_solve(
                    [a * u + v ~ 1, u + b * v + w ~ 0, v + a * w ~ 0], [u, v, w]
                )
            end
        precompile(symbolic_pipeline, ())
    end
end
