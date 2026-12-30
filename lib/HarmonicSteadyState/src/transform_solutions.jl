"""
The position of `index` among `solutions`: `index` itself if it has one entry per
dimension, otherwise a single linear index.
"""
function solution_position(solutions::AbstractArray, index)
    length(index) == ndims(solutions) && return CartesianIndex(index)
    length(index) == 1 && return CartesianIndices(solutions)[only(index)]
    return error("Index $index undefined for a solution of size $(size(solutions))")
end

"""
$(TYPEDSIGNATURES)
Return an ordered dictionary specifying all variables and parameters of the solution
in `result` on `branch` at the position `index`.
"""
function get_single_solution(
    res::Result{D,S,P}; branch::Int, index
)::OrderedDict{Num,S} where {D,S,P}
    position = solution_position(res.solutions, index)
    sol_pt = res.solutions[position]
    sol_vec = if sol_pt isa PhysicalPointSolutions
        slot = branch_slot(sol_pt, branch)
        slot == 0 ? fill(S(NaN), length(res.problem.variables)) : sol_pt[slot]
    else
        sol_pt[branch]
    end
    vars = OrderedDict(zip(res.problem.variables, sol_vec))

    # collect the swept parameters required for this call
    swept_params = OrderedDict(
        key => res.swept_parameters[key][position[i]] for
        (i, key) in enumerate(keys(res.swept_parameters))
    )
    full_solution = merge(vars, swept_params, res.fixed_parameters)

    return OrderedDict{Num,S}(zip(keys(full_solution), values(full_solution)))
end

function get_single_solution(res::Result, index)
    if res.solutions isa Array{PhysicalPointSolutions}
        position = solution_position(res.solutions, index)
        ps = res.solutions[position]
        return [
            get_single_solution(res; index=index, branch=branch_id_at_slot(ps, s)) for
            s in 1:length(ps)
        ]
    end
    return [
        get_single_solution(res; index=index, branch=b) for b in 1:length(res.solutions[1])
    ]
end

function get_variable_solutions(
    res::Result{D,S,P}; branch::Int, index
)::Vector{S} where {D,S,P}
    position = solution_position(res.solutions, index)
    sol_pt = res.solutions[position]
    sol = if sol_pt isa PhysicalPointSolutions
        slot = branch_slot(sol_pt, branch)
        if slot == 0
            fill(S(NaN), length(res.problem.variables))
        else
            Vector{S}(sol_pt[slot])
        end
    else
        sol_pt[branch]
    end

    # collect the swept parameters required for this call
    swept_params = [
        res.swept_parameters[key][position[i]] for
        (i, key) in enumerate(keys(res.swept_parameters))
    ]
    return vcat(sol, swept_params)
end

@inline slp_output_length(::CompiledScalar) = 1
@inline slp_output_length(::CompiledComparison) = 2

@inline slp_missing_value(::CompiledScalar, ::Type{VT}) where {VT} = eltype(VT)(NaN)
@inline slp_missing_value(::CompiledComparison, ::Type{BitVector}) = false

@inline slp_extract_result(::CompiledScalar, out_buf) = @inbounds out_buf[1]
@inline function slp_extract_result(func::CompiledComparison, out_buf)
    return @inbounds apply_slp_comparison(func.op, out_buf[1], out_buf[2])
end

function transform_slp_chunk!(
    ::Type{ET},
    transformed::Array{VT,D},
    solutions::Store,
    func::F,
    pars::Vector{Vector{P}},
    n_vars::Int,
    n_pars::Int,
    branches::B,
    realify::Bool,
    phys_mask::M,
    lo::Int,
    hi::Int,
) where {ET,VT,D,Store<:AbstractArray,F<:Union{CompiledScalar,CompiledComparison},P,B,M}
    cart = CartesianIndices(solutions)
    interp = SLP.Interpreter(Vector{ET}, func.seq)
    out_buf = Vector{ET}(undef, slp_output_length(func))
    eval_buf = Vector{ET}(undef, func.nvars)
    for lin in lo:hi
        idx = cart[lin]
        if func.nvars > 0
            @inbounds for i in 1:n_pars
                pv = pars[i][idx[i]]
                eval_buf[n_vars + i] = realify ? ET(real(pv)) : ET(pv)
            end
        end
        sols_idx = solutions[lin]
        tr_idx = transformed[lin]
        n_iter = slot_count(branches, sols_idx)
        for k in 1:n_iter
            slot = resolve_slot(branches, sols_idx, k)
            if slot == 0 || is_masked_out(phys_mask, lin, slot)
                tr_idx[k] = slp_missing_value(func, VT)
                continue
            end
            sol_b = sols_idx[slot]
            if func.nvars > 0
                if realify
                    @inbounds for j in 1:n_vars
                        eval_buf[j] = ET(real(sol_b[j]))
                    end
                else
                    @inbounds for j in 1:n_vars
                        eval_buf[j] = ET(sol_b[j])
                    end
                end
            end
            SLP.execute!(out_buf, interp, eval_buf)
            tr_idx[k] = slp_extract_result(func, out_buf)
        end
    end
    return nothing
end

function dispatch_slp_chunk!(
    use_complex::Bool,
    transformed::Array{VT,D},
    solutions::Store,
    func::F,
    pars::Vector{Vector{P}},
    n_vars::Int,
    n_pars::Int,
    branches::B,
    realify::Bool,
    phys_mask::M,
    lo::Int,
    hi::Int,
) where {VT,D,Store<:AbstractArray,F<:Union{CompiledScalar,CompiledComparison},P,B,M}
    if use_complex
        return transform_slp_chunk!(
            ComplexF64,
            transformed,
            solutions,
            func,
            pars,
            n_vars,
            n_pars,
            branches,
            realify,
            phys_mask,
            lo,
            hi,
        )
    end
    return transform_slp_chunk!(
        Float64,
        transformed,
        solutions,
        func,
        pars,
        n_vars,
        n_pars,
        branches,
        realify,
        phys_mask,
        lo,
        hi,
    )
end

function classify_slp_comparison_physical(
    res::Result{D,S}, func::CompiledComparison, phys::Array{BitVector,D}
) where {D,S}
    pars = collect(values(res.swept_parameters))
    n_vars = length(get_variables(res))
    n_pars = length(pars)
    branches = 1:branch_count(res)
    transformed = similar_branch_array(BitVector, res; branches)
    sols = res.solutions
    run_chunks!(length(sols)) do lo, hi
        return dispatch_slp_chunk!(
            func.is_complex,
            transformed,
            sols,
            func,
            pars,
            n_vars,
            n_pars,
            branches,
            true,
            phys,
            lo,
            hi,
        )
    end
    return transformed
end

function transform_generic_chunk!(
    transformed::Array{VT,D},
    solutions::Store,
    func::F,
    pars::Vector{Vector{P}},
    n_vars::Int,
    n_pars::Int,
    branches,
    ::Val{REALIFY},
    lo::Int,
    hi::Int,
) where {VT,D,Store<:AbstractArray,F,P,REALIFY}
    S = solution_type(solutions)
    EvalT = REALIFY ? real(S) : S
    cart = CartesianIndices(solutions)
    is_phys = Store <: Array{PhysicalPointSolutions}
    vals = Vector{EvalT}(undef, n_vars + n_pars)
    for lin in lo:hi
        idx = cart[lin]
        @inbounds for i in 1:n_pars
            pv = pars[i][idx[i]]
            vals[n_vars + i] = REALIFY ? real(pv) : pv
        end
        sols_idx = solutions[lin]
        tr_idx = transformed[lin]
        for (k, branch) in enumerate(branches)
            if is_phys
                slot = branch_slot(sols_idx, branch)
                if slot == 0
                    tr_idx[k] = VT === BitVector ? false : eltype(VT)(NaN)
                    continue
                end
                sol_b = sols_idx[slot]
            else
                sol_b = sols_idx[branch]
            end
            @inbounds for j in 1:n_vars
                vals[j] = REALIFY ? real(sol_b[j]) : sol_b[j]
            end
            tr_idx[k] = func(vals)
        end
    end
    return nothing
end

function transform_slp_kernel!(
    transformed::Array{VT,D},
    solutions::Store,
    func::F,
    pars::Vector{Vector{P}},
    n_vars::Int,
    n_pars::Int,
    branches,
    realify::Bool,
) where {VT,D,Store<:AbstractArray,F<:Union{CompiledScalar,CompiledComparison},P}
    S = solution_type(solutions)
    use_complex = func.is_complex || (!realify && S <: Complex)
    run_chunks!(length(solutions)) do lo, hi
        return dispatch_slp_chunk!(
            use_complex,
            transformed,
            solutions,
            func,
            pars,
            n_vars,
            n_pars,
            branches,
            realify,
            Unmasked(),
            lo,
            hi,
        )
    end
    return transformed
end

function transform_generic_kernel!(
    transformed::Array{VT,D},
    solutions::Store,
    func::F,
    pars::Vector{Vector{P}},
    n_vars::Int,
    n_pars::Int,
    branches,
    realify_val::Val{REALIFY},
) where {VT,D,Store<:AbstractArray,F,P,REALIFY}
    run_chunks!(length(solutions)) do lo, hi
        return transform_generic_chunk!(
            transformed,
            solutions,
            func,
            pars,
            n_vars,
            n_pars,
            branches,
            realify_val,
            lo,
            hi,
        )
    end
    return transformed
end

function classify_generic_solutions(res::Result{D,S}, func) where {D,S}
    pars = collect(values(res.swept_parameters))
    n_vars = length(get_variables(res))
    n_pars = length(pars)
    branches = 1:branch_count(res)
    transformed = similar_branch_array(BitVector, res; branches)
    return transform_generic_kernel!(
        transformed, res.solutions, func, pars, n_vars, n_pars, branches, Val(false)
    )
end

"""
$(TYPEDSIGNATURES)

Takes a `Result` object and a string `f` representing a Symbolics.jl expression.
Returns an array with the values of `f` evaluated for the respective solutions.
Additional substitution rules can be specified in `rules` in the format `("a" => val)` or `(a => val)`
"""
function transform_solutions(
    res::Result{D,S}, func::CompiledScalar; branches=1:branch_count(res), realify=false
) where {D,S}
    pars = collect(values(res.swept_parameters))
    n_vars = length(get_variables(res))
    n_pars = length(pars)
    T_out = (func.is_complex || (!realify && S <: Complex)) ? ComplexF64 : S
    transformed = similar_branch_array(Vector{T_out}, res; branches)
    return transform_slp_kernel!(
        transformed, res.solutions, func, pars, n_vars, n_pars, branches, realify
    )
end

function transform_solutions(
    res::Result{D,S}, func::CompiledComparison; branches=1:branch_count(res), realify=false
) where {D,S}
    pars = collect(values(res.swept_parameters))
    n_vars = length(get_variables(res))
    n_pars = length(pars)
    transformed = similar_branch_array(BitVector, res; branches)
    return transform_slp_kernel!(
        transformed, res.solutions, func, pars, n_vars, n_pars, branches, realify
    )
end

function transform_solutions(
    res::Result{D,S}, func; branches=1:branch_count(res), realify=false
) where {D,S}
    pars = collect(values(res.swept_parameters))
    n_vars = length(get_variables(res))
    n_pars = length(pars)
    probe = func(rand(Float64, n_vars + n_pars))
    if isa(probe, Bool)
        transformed = similar_branch_array(BitVector, res; branches)
        if realify
            return transform_generic_kernel!(
                transformed, res.solutions, func, pars, n_vars, n_pars, branches, Val(true)
            )
        end
        return transform_generic_kernel!(
            transformed, res.solutions, func, pars, n_vars, n_pars, branches, Val(false)
        )
    else
        transformed = similar_branch_array(Vector{S}, res; branches)
        if realify
            return transform_generic_kernel!(
                transformed, res.solutions, func, pars, n_vars, n_pars, branches, Val(true)
            )
        end
        return transform_generic_kernel!(
            transformed, res.solutions, func, pars, n_vars, n_pars, branches, Val(false)
        )
    end
end

@noinline function transform_solutions_generic_fallback(
    res::Result, @nospecialize(func); kwargs...
)
    return transform_solutions(res, func; kwargs...)
end

function transform_solutions(res::Result, f::String; rules=Dict(), kwargs...)
    # a string is used as input
    # a macro would not "see" the user's namespace while the user's namespace does not "see" the variables
    func = build_substituted(f, res; rules)
    if func isa CompiledScalar
        return transform_solutions(res, func; kwargs...)
    elseif func isa CompiledComparison
        return transform_solutions(res, func; kwargs...)
    end
    return Base.invokelatest(transform_solutions_generic_fallback, res, func; kwargs...)
end

function transform_solutions(res::Result, fs::Vector{String}; kwargs...)
    return [transform_solutions(res, f; kwargs...) for f in fs]
end

function evaluate_slp_series(
    ::Type{ET}, func::CompiledScalar, soln::Vector{T}
)::Vector{ET} where {ET,T}
    interp = SLP.Interpreter(Vector{ET}, func.seq)
    out_buf = Vector{ET}(undef, 1)
    eval_buf = Vector{ET}(undef, func.nvars)
    transformed = Vector{ET}(undef, length(soln))
    for i in eachindex(soln)
        u = soln[i]
        if func.nvars > 0
            @inbounds for j in 1:func.nvars
                eval_buf[j] = ET(u[j])
            end
        end
        SLP.execute!(out_buf, interp, eval_buf)
        @inbounds transformed[i] = out_buf[1]
    end
    return transformed
end

# a simplified version meant to work with arrays of solutions
# cannot parse parameter values -- meant for time-dependent results
function transform_solutions(
    soln::Vector{T}, f::String, harm_eq::HarmonicEquation
) where {T}
    vars = remove_brackets(get_variables(harm_eq))
    func = build_substituted(f, Dict(), vars)
    if func isa CompiledScalar
        transformed = if func.is_complex || eltype(T) <: Complex
            evaluate_slp_series(ComplexF64, func, soln)
        else
            evaluate_slp_series(Float64, func, soln)
        end
        return convert(T, transformed)
    end
    return convert(T, map(func, soln))
end
function ast_has_complex(ex)::Bool
    ex === :im && return true
    ex isa Complex && return !iszero(imag(ex))
    if ex isa Expr
        for a in ex.args
            ast_has_complex(a) && return true
        end
    end
    return false
end

function try_ast_to_slp(
    ex, sym_map::Dict{Symbol,SLP.Expression}
)::Tuple{Bool,SLP.Expression}
    ex isa Number && return (true, number_to_slp(ex))
    if ex isa Symbol
        (ex === :pi || ex === :π) && return (true, SLP.Expression(Float64(π)))
        ex === :im && return (true, SLP.Expression(im))
        return haskey(sym_map, ex) ? (true, sym_map[ex]) : (false, SLP.Expression(0))
    end
    ex isa Expr || return (false, SLP.Expression(0))
    ex.head === :call || return (false, SLP.Expression(0))
    args = ex.args
    nargs = length(args) - 1
    nargs >= 1 || return (false, SLP.Expression(0))
    op = args[1]

    if op === :+
        ok, acc = try_ast_to_slp(args[2], sym_map)
        ok || return (false, SLP.Expression(0))
        for i in 3:length(args)
            ok_t, t = try_ast_to_slp(args[i], sym_map)
            ok_t || return (false, SLP.Expression(0))
            acc = acc + t
        end
        return (true, acc)
    elseif op === :*
        ok, acc = try_ast_to_slp(args[2], sym_map)
        ok || return (false, SLP.Expression(0))
        for i in 3:length(args)
            ok_t, t = try_ast_to_slp(args[i], sym_map)
            ok_t || return (false, SLP.Expression(0))
            acc = acc * t
        end
        return (true, acc)
    elseif op === :-
        ok1, a1 = try_ast_to_slp(args[2], sym_map)
        ok1 || return (false, SLP.Expression(0))
        nargs == 1 && return (true, -a1)
        nargs == 2 || return (false, SLP.Expression(0))
        ok2, a2 = try_ast_to_slp(args[3], sym_map)
        ok2 || return (false, SLP.Expression(0))
        return (true, a1 - a2)
    elseif op === :/
        nargs == 2 || return (false, SLP.Expression(0))
        ok1, a1 = try_ast_to_slp(args[2], sym_map)
        ok2, a2 = try_ast_to_slp(args[3], sym_map)
        (ok1 && ok2) || return (false, SLP.Expression(0))
        return (true, a1 / a2)
    elseif op === :^
        nargs == 2 || return (false, SLP.Expression(0))
        ok_b, base = try_ast_to_slp(args[2], sym_map)
        ok_b || return (false, SLP.Expression(0))
        expo = args[3]
        if expo isa Integer
            return (true, base^Int(expo))
        end
        ok_e, e = try_ast_to_slp(expo, sym_map)
        ok_e || return (false, SLP.Expression(0))
        return (true, base^e)
    elseif nargs == 1
        ok, a = try_ast_to_slp(args[2], sym_map)
        ok || return (false, SLP.Expression(0))
        op === :sin && return (true, sin(a))
        op === :cos && return (true, cos(a))
        op === :tan && return (true, tan(a))
        op === :asin && return (true, asin(a))
        op === :acos && return (true, acos(a))
        op === :atan && return (true, atan(a))
        op === :exp && return (true, exp(a))
        op === :log && return (true, log(a))
        (op === :sqrt || op === :√) && return (true, sqrt(a))
        op === :sinh && return (true, sinh(a))
        op === :cosh && return (true, cosh(a))
        op === :tanh && return (true, tanh(a))
    end
    return (false, SLP.Expression(0))
end

@inline function comparison_opcode(op)::UInt8
    op === :< && return 0x01
    op === :<= && return 0x02
    op === :> && return 0x03
    op === :>= && return 0x04
    op === :(==) && return 0x05
    op === :(!=) && return 0x06
    return 0x00
end

@noinline Base.@nospecializeinfer function build_substituted_symbolics_fallback(
    @nospecialize(expr::String), @nospecialize(rules), @nospecialize(free_syms)
)
    parsed = parse_expression(expr)
    subbed = has_nonconstant_rule(rules) ? substitute_all(parsed, rules) : parsed
    sym_map, slp_vars, _ = build_slp_symbol_map(free_syms, Num[], rules)
    ok, slp_expr = try_symbolic_to_slp(subbed, sym_map)
    if ok
        seq = SLP.build_instruction_sequence_from_expressions(
            SLP.Expression[slp_expr], slp_vars, SLP.Expression[], false
        )
        is_cplx = rules_have_complex(rules) || expression_has_complex(subbed)
        return CompiledScalar(seq, length(free_syms), is_cplx)
    end
    subbed_all = subbed === parsed ? substitute_all(parsed, rules) : subbed
    fn = Symbolics.build_function(subbed_all, free_syms; expression=Val(false))
    return fn isa Tuple ? fn[1] : fn
end

""" Parse `expr` into an evaluator taking `free_syms`, substituting with `rules`. """
function build_substituted(expr::String, rules, free_syms)
    if has_nonconstant_rule(rules)
        return build_substituted_symbolics_fallback(expr, rules, free_syms)
    end
    ex = Meta.parse(expr)
    sym_map, slp_vars, _ = build_slp_symbol_map(free_syms, Num[], rules)
    if ex isa Expr && ex.head === :call && length(ex.args) == 3
        op_code = comparison_opcode(ex.args[1])
        if op_code != 0x00
            ok_lhs, lhs = try_ast_to_slp(ex.args[2], sym_map)
            ok_rhs, rhs = try_ast_to_slp(ex.args[3], sym_map)
            if ok_lhs && ok_rhs
                is_cplx =
                    rules_have_complex(rules) ||
                    ast_has_complex(ex.args[2]) ||
                    ast_has_complex(ex.args[3])
                if !is_cplx || op_code >= 0x05
                    seq = SLP.build_instruction_sequence_from_expressions(
                        SLP.Expression[lhs, rhs], slp_vars, SLP.Expression[], false
                    )
                    return CompiledComparison(seq, length(free_syms), is_cplx, op_code)
                end
            end
        end
    end
    ok_expr, slp_expr = try_ast_to_slp(ex, sym_map)
    if ok_expr
        seq = SLP.build_instruction_sequence_from_expressions(
            SLP.Expression[slp_expr], slp_vars, SLP.Expression[], false
        )
        is_cplx = rules_have_complex(rules) || ast_has_complex(ex)
        return CompiledScalar(seq, length(free_syms), is_cplx)
    end
    return build_substituted_symbolics_fallback(expr, rules, free_syms)
end

@noinline Base.@nospecializeinfer function merge_extra_rules(
    @nospecialize(fixed_parameters), @nospecialize(rules)
)
    d = Dict(rules)
    new_keys = Num[declare_variable(string(k)) for k in keys(d)]
    return merge(fixed_parameters, Dict(zip(new_keys, values(d))))
end

""" Parse `expr` into a Symbolics.jl expression, substituting the fixed parameters of `res`
The resulting function takes in the values of the variables and swept parameters. """
function build_substituted(expr, res::Result; rules=Dict())
    if rules isa AbstractDict && isempty(rules)
        return build_substituted(expr, res.fixed_parameters, free_symbols(res))
    end
    fixed_subs = merge_extra_rules(res.fixed_parameters, rules)
    return build_substituted(expr, fixed_subs, free_symbols(res))
end

function similar_branch_array(type, res::Result; branches=1:branch_count(res))
    return [type(undef, length(branches)) for _ in res.solutions]
end

function similar_slot_array(type, res::Result)
    return [type(undef, length(pt)) for pt in res.solutions]
end

"""
$(TYPEDSIGNATURES)

Return an array of bools to mark solutions in `res` which fall into `classes` but not `not_classes`.
Only `branches` are considered.
"""
function class_mask(
    res::Result{D}, classes, not_classes=[]; branches=1:branch_count(res)
) where {D}
    n_br = length(branches)
    sols = res.solutions
    out = Array{BitVector,D}(undef, size(sols))
    pos_cls, neg_cls = resolve_class_masks(res, classes, not_classes)
    @inbounds for i in eachindex(sols)
        bv = BitVector(undef, n_br)
        for (k, b) in enumerate(branches)
            bv[k] = slot_in_classes(pos_cls, neg_cls, i, b)
        end
        out[i] = bv
    end
    return out
end

function class_mask(
    res::Result{D,Float64,P,F,Sp,Pr,Array{PhysicalPointSolutions,D}},
    classes,
    not_classes=[];
    branches=1:branch_count(res),
) where {D,P,F,Sp,Pr}
    br_vec = collect(branches)
    n_br = length(br_vec)
    sols = res.solutions
    out = Array{BitVector,D}(undef, size(sols))
    pos_cls, neg_cls = resolve_class_masks(res, classes, not_classes)
    @inbounds for i in eachindex(sols)
        ps = sols[i]
        bv = falses(n_br)
        for (k, b) in enumerate(br_vec)
            slot = branch_slot(ps, b)
            slot == 0 && continue
            bv[k] = slot_in_classes(pos_cls, neg_cls, i, slot)
        end
        out[i] = bv
    end
    return out
end

"""
$(TYPEDSIGNATURES)

Go over a solution and an equally-sized array (a "mask") of booleans.
true  -> solution unchanged
false -> changed to NaN (omitted from plotting)
"""
function apply_mask(solns::Array{Vector{T}}, booleans) where {T}
    factors = replace.(booleans, 0 => NaN)
    return map(.*, solns, factors)
end
function apply_mask(
    solns::Array{Vector{Vector{T}},D}, booleans::Array{BitVector,D}, branches, nvars::Int
) where {T,D}
    br_vec = collect(branches)
    nan_vec = fill(T(NaN), nvars)
    out = Array{Vector{Vector{T}},D}(undef, size(solns))
    @inbounds for i in eachindex(solns)
        pt = solns[i]
        mask = booleans[i]
        row = Vector{Vector{T}}(undef, length(br_vec))
        for (k, b) in enumerate(br_vec)
            row[k] = mask[k] ? pt[b] : nan_vec
        end
        out[i] = row
    end
    return out
end

function apply_mask_physical(
    solns::Array{PhysicalPointSolutions,D},
    booleans::Array{BitVector,D},
    branches,
    nvars::Int,
) where {D}
    br_vec = collect(branches)
    nan_vec = fill(NaN, nvars)
    out = Array{Vector{Vector{Float64}},D}(undef, size(solns))
    @inbounds for i in eachindex(solns)
        ps = solns[i]
        mask = booleans[i]
        row = Vector{Vector{Float64}}(undef, length(br_vec))
        for (k, b) in enumerate(br_vec)
            if mask[k]
                slot = branch_slot(ps, b)
                row[k] = slot == 0 ? nan_vec : Vector{Float64}(ps[slot])
            else
                row[k] = nan_vec
            end
        end
        out[i] = row
    end
    return out
end

"""
    get_solutions(
        res::Result, y::String;
        branches=1:branch_count(res), realify=false, class=["physical", "stable"], not_class=[]
    )
    get_solutions(
        res::Result;
        branches=1:branch_count(res), class=["physical", "stable"], not_class=[]
    )

Extract solution vectors from a `Result` object based on specified filtering criteria given
by the `class` keywords. The first method evaluates a symbolic expression `y` on each
solution. The second method returns complete solution vectors.

# Keyword arguments
- `branches=1:branch_count(res)`: Range of branches to include in the output
- `realify=false`: Whether to convert complex solutions to real form
- `class=["physical", "stable"]`: Array of classification labels to include
- `not_class=[]`: Array of classification labels to exclude

# Returns
Filtered solution vectors matching the specified criteria
"""
function get_solutions(
    res::Result,
    y::String;
    branches=1:branch_count(res),
    realify=false,
    class=["physical", "stable"],
    not_class=[],
)
    Y = transform_solutions(res, y; branches, realify)
    Y = apply_mask(Y, class_mask(res, class, not_class; branches))
    return Y
end

function get_solutions(
    res::Result; branches=1:branch_count(res), class=["physical", "stable"], not_class=[]
)
    mask = class_mask(res, class, not_class; branches)
    nvars = length(res.problem.variables)
    if res.solutions isa Array{PhysicalPointSolutions}
        return apply_mask_physical(res.solutions, mask, branches, nvars)
    end
    return apply_mask(res.solutions, mask, branches, nvars)
end

"""
    get_branches(
        res::Result, y::String;
        branches=1:branch_count(res), realify=true, class=["physical", "stable"], not_class=[]
    )

Extract per-branch solution arrays from a `Result` object based on specified filtering
criteria given by the `class` keywords, evaluating the symbolic expression `y` on each branch.

# Keyword arguments
- `branches=1:branch_count(res)`: Range of branches to include in the output
- `realify=true`: Whether to convert complex solutions to real form
- `class=["physical", "stable"]`: Array of classification labels to include
- `not_class=[]`: Array of classification labels to exclude

# Returns
Filtered vector of each branch matching the specified criteria
"""
function get_branches(
    res::Result,
    y::String;
    branches=1:branch_count(res),
    realify=true,
    class=["physical", "stable"],
    not_class=[],
)
    Y = get_solutions(res, y; branches, realify, class, not_class)
    if realify
        return map(idx -> real(getindex.(Y, idx)), eachindex(first(Y)))
    else
        return map(idx -> getindex.(Y, idx), eachindex(first(Y)))
    end
end

###
# TRANSFORMATIONS TO THE LAB frame
###

"""
    to_lab_frame(res::Result, x::Num, times; index::Int, branch::Int)
    to_lab_frame(soln::OrderedDict, res::Result, nat_var::Num, times)

Transform a solution into the lab frame (i.e., invert the harmonic ansatz) for the natural variable `x` for `times`. Pass `d(x, t, k)` for its `k`-th derivative.
For Krylov-Bogoliubov equations beyond first order, the natural variable follows from the
averaged variables by the near-identity transformation of the averaging, with the higher
harmonics it generates.
Either extract the solution from `res::Result` by `index` and `branch` or input `soln::OrderedDict` explicitly.
"""
function to_lab_frame(soln::OrderedDict, res::Result, nat_var::Num, times)
    var = if Symbolics.is_derivative(unwrap(nat_var))
        wrap(first(Symbolics.arguments(unwrap(nat_var))))
    else
        nat_var
    end
    # `A cos(ωt) + B sin(ωt)` is the real part of `(A + i B) e^{-iωt}`
    return real.(ansatz_trace(soln, res, var, QuestBase.count_derivatives(nat_var), times))
end
function to_lab_frame(res::Result, nat_var::Num, times; index::Int, branch::Int)
    return to_lab_frame(get_single_solution(res; branch, index), res, nat_var, times)
end

"""
    to_lab_frame(res::Result, a::Complex{Num}, times; index::Int, branch::Int)
    to_lab_frame(soln::OrderedDict, res::Result, a::Complex{Num}, times)

The complex variable `a` at `times` in the lab frame,
``a(t) = \\sum (u + i v) e^{-i\\omega t}``. Pass `d(a, t, k)` for its `k`-th derivative.
"""
function to_lab_frame(soln::OrderedDict, res::Result, a::Complex{Num}, times)
    k = QuestBase.count_derivatives(a.re)
    part = k > 0 ? first(Symbolics.arguments(unwrap(a.re))) : unwrap(a.re)
    return ansatz_trace(soln, res, Num(only(Symbolics.arguments(part))), k, times)
end
function to_lab_frame(res::Result, a::Complex{Num}, times; index::Int, branch::Int)
    return to_lab_frame(get_single_solution(res; branch, index), res, a, times)
end

"""
The `k`-th derivative of the ansatz ``\\sum (A + i B) e^{-i\\omega t}`` of `var` at `times`
for `soln`.
"""
function ansatz_trace(soln::OrderedDict, res::Result, var::Num, k, times)
    what = "transform a solution to the lab frame"
    eom = require_harmonic_equation(res, what)
    require_natural_equation(eom, what) # the harmonic ansatz is only invertible in the lab frame
    haskey(eom.ansatz, var) || error(
        "$var is not a natural variable of the system: $(join(keys(eom.ansatz), ", "))."
    )
    # the ansatz holds the harmonic variables with brackets, the solution without
    rules = Dict{Num,Any}(soln)
    for hv in eom.variables
        bare = remove_brackets(hv.symbol)
        haskey(soln, bare) && (rules[hv.symbol] = soln[bare])
    end
    value(x) = real(
        SymbolicUtils.unwrap_const(
            SymbolicUtils.unwrap(substitute_all(SymbolicUtils.unwrap(x), rules))
        ),
    )
    timetrace = zeros(ComplexF64, length(times))
    for c in eom.ansatz[var]
        ω = value(c.frequency)
        # each derivative multiplies the term by `-iω`
        amplitude = (-im * ω)^k * complex(value(c.cosine), value(c.sine))
        timetrace .+= amplitude .* cis.(-ω .* times)
    end
    return timetrace
end
