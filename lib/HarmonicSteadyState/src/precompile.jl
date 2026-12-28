@compile_workload begin
    let
        # Execute tiny real dict/range/subs helpers so PrecompileTools caches Base/OrderedCollections
        # foreign specializations used on every cold get_steady_states call (zero .so bloat).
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

        steady_state_pipeline =
            (
                eom::HarmonicEquation{DifferentialEquation},
                swept::OrderedDict{Num,Vector{Float64}},
                fixed::OrderedDict{Num,Float64},
                raw_swept::OrderedDict{Num,Any},
                raw_fixed::OrderedDict{Num,Any},
                prob::Prob1,
                input_1d::Vector{Vector{Float64}},
                sols_1d::Vector{Vector{Vector{ComplexF64}}},
                classes_1d::Dict{String,Vector{BitVector}},
                res::Res1,
                slp_scalar::CompiledScalar,
                sym_map_slp::Dict{Symbol,SLP.Expression},
                ex::Expr,
                s::Symbol,
            ) -> begin
                number_to_slp(1)
                number_to_slp(1.0)
                number_to_slp(1 // 2)
                w_poly = WarmUp(; show_progress=false)
                w_td = WarmUp(TotalDegree(); show_progress=false)
                w_mono = WarmUp(Monodromy(); show_progress=false)
                get_steady_states(eom, raw_swept, raw_fixed)
                get_steady_states(eom, w_poly, raw_swept, raw_fixed)
                get_steady_states(eom, w_td, raw_swept, raw_fixed)
                get_steady_states(eom, w_mono, raw_swept, raw_fixed)
                solve_steady_states_problem(
                    prob, w_poly, NearestSorting(), DefaultClassification()
                )
                solve_solutions(prob, w_poly, input_1d)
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

        ok = precompile(
            steady_state_pipeline,
            (
                HarmonicEquation{DifferentialEquation},
                OrderedDict{Num,Vector{Float64}},
                OrderedDict{Num,Float64},
                OrderedDict{Num,Any},
                OrderedDict{Num,Any},
                Prob1,
                Vector{Vector{Float64}},
                Vector{Vector{Vector{ComplexF64}}},
                Dict{String,Vector{BitVector}},
                Res1,
                CompiledScalar,
                Dict{Symbol,SLP.Expression},
                Expr,
                Symbol,
            ),
        )
        ok || @warn "cannot precompile steady_state_pipeline"
    end
end
