@compile_workload begin
    let
        # Execute tiny dict/range/subs/SLP helpers so PrecompileTools caches Base/OrderedCollections/SLP
        # foreign specializations used on every cold get_steady_states call.
        pc_sym = declare_variable("__hss_pc_sym")
        sw_od = OrderedDict(pc_sym => range(0.0, 1.0, 2))
        fx_od = OrderedDict(pc_sym => 1.0)
        sw_d = Dict(pc_sym => range(0.0, 1.0, 2))
        fx_d = Dict(pc_sym => 1.0)
        rsw = to_ordered_dict(sw_od)
        rfx = to_ordered_dict(fx_od)
        to_ordered_dict(sw_d)
        to_ordered_dict(fx_d)
        parameter_type(rsw, rfx)
        sw_p, fx_p = promote_types_typed(Float64, rsw, rfx)
        collect(keys(sw_p))
        collect(keys(fx_p))
        build_parameter_grid(sw_p, fx_p, Int[1])
        hc_x = HC.variable(:__hss_pc_x)
        HC.subs(HC.Expression[hc_x ^ 2], Dict{HC.Expression,HC.Expression}(hc_x => hc_x))
        SLP.Expression(1) + hc_x * hc_x^2 + cos(hc_x)
        collect_transcendental_symbols!(Set{Symbol}(), pc_sym, false)
        minimum(Int32[1 2; 3 4]; dims=1)

        Prob1 = HomotopyContinuationProblem{
            Float64,
            CompiledImplicitJacobian,
            HarmonicEquation{DifferentialEquation},
            FirstOrderSpectrum{CompiledImplicitJacobian},
        }
        Res1 = Result{
            1,
            ComplexF64,
            Float64,
            CompiledImplicitJacobian,
            FirstOrderSpectrum{CompiledImplicitJacobian},
            Prob1,
            Vector{Vector{Vector{ComplexF64}}},
        }
        WarmUpDefault = typeof(WarmUp(; show_progress=false))
        PointwisePoly = typeof(Pointwise(Polyhedral(); show_progress=false))

        steady_state_pipeline =
            (
                eom::HarmonicEquation{DifferentialEquation},
                w_auto::WarmUpDefault,
                pw_poly::PointwisePoly,
                swept::OrderedDict{Num,Vector{Float64}},
                fixed::OrderedDict{Num,Float64},
                prob::Prob1,
                input_1d::Vector{Vector{Float64}},
                sols_1d::Vector{Vector{Vector{ComplexF64}}},
                classes_1d::Dict{String,Vector{BitVector}},
                cert::CompletenessCertificate,
                res::Res1,
                slp_scalar::CompiledScalar,
                sym_map_slp::Dict{Symbol,SLP.Expression},
                ex::Expr,
                s::Symbol,
            ) -> begin
                number_to_slp(1)
                number_to_slp(1.0)
                number_to_slp(1 // 2)
                solve_eom_steady_states(
                    eom, w_auto, swept, fixed, NearestSorting(), DefaultClassification()
                )
                solve_eom_steady_states(
                    eom,
                    pw_poly,
                    swept,
                    fixed,
                    NearestSorting(),
                    DefaultClassification(),
                )
                solve_steady_states_problem(
                    prob, w_auto, NearestSorting(), DefaultClassification()
                )
                solve_steady_states_problem(
                    prob, pw_poly, NearestSorting(), DefaultClassification()
                )
                solve_solutions(prob, w_auto, input_1d, DEFAULT_IM_TOL)
                solve_solutions(prob, pw_poly, input_1d, DEFAULT_IM_TOL)
                r0 = Result(
                    sols_1d,
                    swept,
                    fixed,
                    prob,
                    classes_1d,
                    zeros(Int64, 1),
                    prob.jacobian,
                    DEFAULT_SEED,
                    DEFAULT_IM_TOL,
                    cert,
                )
                sort_solution_array!(res, NearestSorting(), false)
                classify_solutions!(res, DefaultClassification())
                transform_solutions(res, is_physical_solution; branches=1:1, realify=false)
                try_ast_to_slp(ex, sym_map_slp)
                try_ast_to_slp(s, sym_map_slp)
                ast_has_complex(ex)
                ast_has_complex(s)
                transform_solutions(res, "sqrt(u1^2 + v1^2)")
                transform_solutions(res, slp_scalar)
                transform_solutions(res, slp_scalar; branches=1:1, realify=false)
                show(IOBuffer(), r0)
                return r0
            end

        precompile(apply_slp_unary, (Function, SLP.Expression))
        precompile(
            HomotopyContinuationProblem,
            (
                Vector{Num},
                Vector{Num},
                OrderedDict{Num,Vector{Float64}},
                OrderedDict{Num,Float64},
                HC.System,
                CompiledImplicitJacobian,
                HarmonicEquation{DifferentialEquation},
                FirstOrderSpectrum{CompiledImplicitJacobian},
            ),
        )
        precompile(
            solve_solutions, (Prob1, WarmUpDefault, Vector{Vector{Float64}}, Float64)
        )
        precompile(
            solve_solutions, (Prob1, PointwisePoly, Vector{Vector{Float64}}, Float64)
        )
        precompile(
            Result,
            (
                Vector{Vector{Vector{ComplexF64}}},
                OrderedDict{Num,Vector{Float64}},
                OrderedDict{Num,Float64},
                Prob1,
                Dict{String,Vector{BitVector}},
                Vector{Int64},
                CompiledImplicitJacobian,
                UInt32,
                Float64,
                CompletenessCertificate,
            ),
        )
        precompile(get_steady_states, (HarmonicEquation{DifferentialEquation}, Any, Any))
        precompile(
            get_steady_states,
            (HarmonicEquation{DifferentialEquation}, WarmUpDefault, Any, Any),
        )
        precompile(
            get_steady_states,
            (HarmonicEquation{DifferentialEquation}, PointwisePoly, Any, Any),
        )
        precompile(
            steady_state_pipeline,
            (
                HarmonicEquation{DifferentialEquation},
                WarmUpDefault,
                PointwisePoly,
                OrderedDict{Num,Vector{Float64}},
                OrderedDict{Num,Float64},
                Prob1,
                Vector{Vector{Float64}},
                Vector{Vector{Vector{ComplexF64}}},
                Dict{String,Vector{BitVector}},
                CompletenessCertificate,
                Res1,
                CompiledScalar,
                Dict{Symbol,SLP.Expression},
                Expr,
                Symbol,
            ),
        ) || @warn "cannot precompile steady_state_pipeline"
    end
end
