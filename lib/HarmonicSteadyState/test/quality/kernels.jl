using HarmonicBalance:
    HarmonicBalance, DifferentialEquation, add_harmonic!, d, get_harmonic_equations
using HarmonicSteadyState
using OrderedCollections: OrderedDict
using Symbolics: @variables
using Test

@testset "HarmonicSteadyState Kernel Inference and Allocations" begin
    @variables t ω ω0 γ F α x(t)
    diff_eq = DifferentialEquation(
        d(x, t, 2) + ω0^2 * x + γ * d(x, t) + α * x^3 ~ F * cos(ω * t), x
    )
    add_harmonic!(diff_eq, x, ω)
    heq = get_harmonic_equations(diff_eq)
    sw = OrderedDict(ω => collect(range(0.9, 1.1, 10)))
    fx = OrderedDict(ω0 => 1.0, γ => 0.01, F => 0.01, α => 1.0)

    # Unary SLP helpers
    s = HarmonicSteadyState.SLP.variable(:u)
    @test @inferred(HarmonicSteadyState.is_slp_unary_op(sin)) === true
    @test @inferred(HarmonicSteadyState.is_slp_unary_op(abs)) === false
    ok, _ = @inferred HarmonicSteadyState.apply_slp_unary(sin, s)
    @test ok

    # Physical solution check is concrete and allocation-free
    sol_real = ComplexF64[0.1 + 0.0im, -0.2 + 0.0im]
    @test @inferred(HarmonicSteadyState.is_physical_solution(sol_real; im_tol=1e-6)) ===
        true
    @test (@allocated HarmonicSteadyState.is_physical_solution(sol_real; im_tol=1e-6)) == 0

    # CompiledImplicitJacobian workspace evaluation: concrete and zero-allocation on Float64 2x2
    prob = HarmonicSteadyState.HomotopyContinuationProblem(heq, sw, fx)
    jac = prob.jacobian
    rvals = Float64[0.1, 0.2, 1.0]
    ws_real = HarmonicSteadyState.CompiledImplicitJacobianWorkspace(Float64, jac)
    J_real = Matrix{Float64}(undef, jac.n, jac.n)
    HarmonicSteadyState.evaluate_implicit_jacobian!(J_real, ws_real, jac, rvals)
    @test @inferred(
        HarmonicSteadyState.evaluate_implicit_jacobian!(J_real, ws_real, jac, rvals)
    ) === J_real
    @test (@allocated HarmonicSteadyState.evaluate_implicit_jacobian!(
        J_real, ws_real, jac, rvals
    )) == 0

    ws = HarmonicSteadyState.CompiledImplicitJacobianWorkspace(ComplexF64, jac)
    J_out = Matrix{ComplexF64}(undef, jac.n, jac.n)
    vals = ComplexF64[0.1, 0.2, 1.0]
    HarmonicSteadyState.evaluate_implicit_jacobian!(J_out, ws, jac, vals)
    @test @inferred(
        HarmonicSteadyState.evaluate_implicit_jacobian!(J_out, ws, jac, vals)
    ) === J_out
    @test (@allocated HarmonicSteadyState.evaluate_implicit_jacobian!(
        J_out, ws, jac, vals
    )) <= 128

    # RealScalarSLP evaluator is concrete and zero-allocation after warmup
    res = get_steady_states(heq, WarmUp(; show_progress=false), sw, fx)
    sc = HarmonicSteadyState.build_substituted("sqrt(u1^2 + v1^2)", res)
    rse = HarmonicSteadyState.real_scalar_evaluator(sc)
    rse(rvals)
    @test @inferred(rse(rvals)) isa Float64
    @test (@allocated rse(rvals)) == 0
end
