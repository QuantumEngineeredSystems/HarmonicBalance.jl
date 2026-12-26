@compile_workload begin
    let
        # Execute tiny real dict/range/subs helpers so PrecompileTools caches Base/OrderedCollections
        # foreign specializations used on every cold get_steady_states call (zero .so bloat).
        _sym = declare_variable("__hss_pc_sym")
        _sw_od = OrderedDict(_sym => range(0.0, 1.0, 2))
        _fx_od = OrderedDict(_sym => 1.0)
        _sw_d = Dict(_sym => range(0.0, 1.0, 2))
        _fx_d = Dict(_sym => 1.0)
        _rsw = _to_ordered_dict(_sw_od)
        _rfx = _to_ordered_dict(_fx_od)
        _to_ordered_dict(_sw_d)
        _to_ordered_dict(_fx_d)
        parameter_type(_rsw, _rfx)
        _sw_p, _fx_p = _promote_types_typed(Float64, _rsw, _rfx)
        collect(keys(_sw_p))
        collect(keys(_fx_p))
        _build_parameter_grid(_sw_p, _fx_p, Int[1])
        _hx = HC.variable(:__hss_pc_x)
        HC.subs(HC.Expression[_hx ^ 2], Dict{HC.Expression,HC.Expression}(_hx => _hx))

        _Prob1 = HomotopyContinuationProblem{
            Float64,
            _SLPImplicitJacobian,
            HarmonicEquation{DifferentialEquation},
            FirstOrderSpectrum{_SLPImplicitJacobian},
        }
        _Res1 = Result{
            1,
            ComplexF64,
            Float64,
            _SLPImplicitJacobian,
            HarmonicEquation{DifferentialEquation},
            FirstOrderSpectrum{_SLPImplicitJacobian},
            _Prob1,
        }

        steady_state_pipeline =
            (
                eom::HarmonicEquation{DifferentialEquation},
                swept::OrderedDict{Num,Vector{Float64}},
                fixed::OrderedDict{Num,Float64},
                raw_swept::OrderedDict{Num,Any},
                raw_fixed::OrderedDict{Num,Any},
                prob::_Prob1,
                input_1d::Vector{Vector{Float64}},
                sols_1d::Vector{Vector{Vector{ComplexF64}}},
                classes_1d::Dict{String,Vector{BitVector}},
                res::_Res1,
                slp_scalar::_SLPScalar,
                sym_map_slp::Dict{Symbol,SLP.Expression},
                ex::Expr,
                s::Symbol,
            ) -> begin
                _number_to_slp(1)
                _number_to_slp(1.0)
                _number_to_slp(1 // 2)
                get_steady_states(eom, raw_swept, raw_fixed; show_progress=false)
                get_steady_states(
                    eom,
                    WarmUp(TotalDegree()),
                    raw_swept,
                    raw_fixed;
                    show_progress=false,
                )
                get_steady_states(
                    eom, Monodromy(), raw_swept, raw_fixed; show_progress=false
                )
                run = HC.RunSettings(;
                    executor=HC.ThreadedExecutor(),
                    seed=DEFAULT_SEED,
                    show_progress=false,
                )
                _get_steady_states(
                    prob,
                    WarmUp(),
                    run,
                    HC.CompileMode.INTERPRETED,
                    AUTO_COORDINATES,
                    :nearest,
                    true,
                    false,
                )
                get_solutions(
                    prob,
                    WarmUp(),
                    input_1d,
                    run,
                    HC.CompileMode.INTERPRETED,
                    AUTO_COORDINATES,
                )
                r0 = Result(
                    sols_1d,
                    swept,
                    fixed,
                    prob,
                    classes_1d,
                    zeros(Int64, 1),
                    prob.jacobian,
                    DEFAULT_SEED,
                )
                _sort_solutions!(res, :nearest, false)
                _classify_default!(res)
                transform_solutions(res, _is_physical; branches=1:1, realify=false)
                _try_ast_to_slp(ex, sym_map_slp)
                _try_ast_to_slp(s, sym_map_slp)
                _ast_has_complex(ex)
                _ast_has_complex(s)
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
                _Prob1,
                Vector{Vector{Float64}},
                Vector{Vector{Vector{ComplexF64}}},
                Dict{String,Vector{BitVector}},
                _Res1,
                _SLPScalar,
                Dict{Symbol,SLP.Expression},
                Expr,
                Symbol,
            ),
        )
        ok || @warn "cannot precompile steady_state_pipeline"
    end
end
