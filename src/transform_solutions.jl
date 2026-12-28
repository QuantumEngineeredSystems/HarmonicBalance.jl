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
        slot = _branch_slot(sol_pt, branch)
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
            get_single_solution(res; index=index, branch=_branch_id_at_slot(ps, s)) for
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
        slot = _branch_slot(sol_pt, branch)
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

function _transform_slp_chunk!(
    ::Type{ET},
    transformed::Array{VT,D},
    solutions::Store,
    func::CompiledScalar,
    pars::Vector{Vector{P}},
    n_vars::Int,
    n_pars::Int,
    branches,
    realify::Bool,
    lo::Int,
    hi::Int,
) where {ET,VT,D,Store<:AbstractArray,P}
    cart = CartesianIndices(solutions)
    interp = SLP.Interpreter(Vector{ET}, func.seq)
    out_buf = Vector{ET}(undef, 1)
    eval_buf = Vector{ET}(undef, func.nvars)
    is_phys = Store <: Array{PhysicalPointSolutions}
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
        for (k, branch) in enumerate(branches)
            if is_phys
                slot = _branch_slot(sols_idx, branch)
                if slot == 0
                    tr_idx[k] = eltype(VT)(NaN)
                    continue
                end
                sol_b = sols_idx[slot]
            else
                sol_b = sols_idx[branch]
            end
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
            tr_idx[k] = out_buf[1]
        end
    end
    return nothing
end

function _transform_slp_cmp_chunk!(
    ::Type{ET},
    transformed::Array{BitVector,D},
    solutions::Store,
    func::CompiledComparison,
    pars::Vector{Vector{P}},
    n_vars::Int,
    n_pars::Int,
    branches,
    realify::Bool,
    phys_mask::Union{Nothing,Array{BitVector,D}},
    lo::Int,
    hi::Int,
) where {ET,D,Store<:AbstractArray,P}
    cart = CartesianIndices(solutions)
    interp = SLP.Interpreter(Vector{ET}, func.seq)
    out_buf = Vector{ET}(undef, 2)
    eval_buf = Vector{ET}(undef, func.nvars)
    op = func.op
    is_phys = Store <: Array{PhysicalPointSolutions}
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
        pm_idx = phys_mask === nothing ? nothing : phys_mask[lin]
        n_iter = branches === nothing ? length(sols_idx) : length(branches)
        for k in 1:n_iter
            slot = if branches === nothing
                k
            elseif is_phys
                _branch_slot(sols_idx, branches[k])
            else
                branches[k]
            end
            if slot == 0 || (pm_idx !== nothing && !@inbounds(pm_idx[slot]))
                tr_idx[k] = false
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
            tr_idx[k] = _apply_slp_cmp(op, out_buf[1], out_buf[2])
        end
    end
    return nothing
end

function _classify_slp_comparison_physical(
    res::Result{D,S}, func::CompiledComparison, phys::Array{BitVector,D}
) where {D,S}
    pars = collect(values(res.swept_parameters))
    n_vars = length(get_variables(res))
    n_pars = length(pars)
    branches = 1:branch_count(res)
    transformed = _similar(BitVector, res; branches)
    sols = res.solutions
    _run_chunks!(length(sols)) do lo, hi
        if func.is_complex
            _transform_slp_cmp_chunk!(
                ComplexF64,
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
        else
            _transform_slp_cmp_chunk!(
                Float64,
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
    end
    return transformed
end

function _transform_solutions_chunk!(
    transformed::Array{VT,D},
    solutions::Store,
    func::F,
    pars::Vector{Vector{P}},
    n_vars::Int,
    n_pars::Int,
    branches,
    realify::Bool,
    lo::Int,
    hi::Int,
) where {VT,D,Store<:AbstractArray,F,P}
    S = solution_type(solutions)
    if func isa CompiledScalar
        if func.is_complex || (!realify && S <: Complex)
            return _transform_slp_chunk!(
                ComplexF64,
                transformed,
                solutions,
                func,
                pars,
                n_vars,
                n_pars,
                branches,
                realify,
                lo,
                hi,
            )
        else
            return _transform_slp_chunk!(
                Float64,
                transformed,
                solutions,
                func,
                pars,
                n_vars,
                n_pars,
                branches,
                realify,
                lo,
                hi,
            )
        end
    elseif func isa CompiledComparison && VT === BitVector
        if func.is_complex || (!realify && S <: Complex)
            return _transform_slp_cmp_chunk!(
                ComplexF64,
                transformed,
                solutions,
                func,
                pars,
                n_vars,
                n_pars,
                branches,
                realify,
                nothing,
                lo,
                hi,
            )
        else
            return _transform_slp_cmp_chunk!(
                Float64,
                transformed,
                solutions,
                func,
                pars,
                n_vars,
                n_pars,
                branches,
                realify,
                nothing,
                lo,
                hi,
            )
        end
    end
    cart = CartesianIndices(solutions)
    is_phys = Store <: Array{PhysicalPointSolutions}
    _vals = Vector{S}(undef, n_vars + n_pars)
    _rvals = realify ? Vector{real(S)}(undef, n_vars + n_pars) : nothing
    for lin in lo:hi
        idx = cart[lin]
        @inbounds for i in 1:n_pars
            _vals[n_vars + i] = pars[i][idx[i]]
        end
        sols_idx = solutions[lin]
        tr_idx = transformed[lin]
        for (k, branch) in enumerate(branches)
            if is_phys
                slot = _branch_slot(sols_idx, branch)
                if slot == 0
                    tr_idx[k] = VT === BitVector ? false : eltype(VT)(NaN)
                    continue
                end
                sol_b = sols_idx[slot]
            else
                sol_b = sols_idx[branch]
            end
            @inbounds for j in 1:n_vars
                _vals[j] = sol_b[j]
            end
            if !isnothing(_rvals)
                @inbounds for j in eachindex(_vals)
                    _rvals[j] = real(_vals[j])
                end
                tr_idx[k] = func(_rvals)
            else
                tr_idx[k] = func(_vals)
            end
        end
    end
    return nothing
end

function _transform_solutions_kernel!(
    transformed::Array{VT,D},
    solutions::Store,
    func::F,
    pars::Vector{Vector{P}},
    n_vars::Int,
    n_pars::Int,
    branches,
    realify::Bool,
) where {VT,D,Store<:AbstractArray,F,P}
    _run_chunks!(length(solutions)) do lo, hi
        return _transform_solutions_chunk!(
            transformed, solutions, func, pars, n_vars, n_pars, branches, realify, lo, hi
        )
    end
    return transformed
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
    transformed = _similar(Vector{T_out}, res; branches)
    return _transform_solutions_kernel!(
        transformed, res.solutions, func, pars, n_vars, n_pars, branches, realify
    )
end

function transform_solutions(
    res::Result{D,S}, func::CompiledComparison; branches=1:branch_count(res), realify=false
) where {D,S}
    pars = collect(values(res.swept_parameters))
    n_vars = length(get_variables(res))
    n_pars = length(pars)
    transformed = _similar(BitVector, res; branches)
    return _transform_solutions_kernel!(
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
        transformed = _similar(BitVector, res; branches)
        return _transform_solutions_kernel!(
            transformed, res.solutions, func, pars, n_vars, n_pars, branches, realify
        )
    else
        transformed = _similar(Vector{S}, res; branches)
        return _transform_solutions_kernel!(
            transformed, res.solutions, func, pars, n_vars, n_pars, branches, realify
        )
    end
end

function transform_solutions(res::Result, f::String; rules=Dict(), kwargs...)
    # a string is used as input
    # a macro would not "see" the user's namespace while the user's namespace does not "see" the variables
    func = _build_substituted(f, res; rules)
    if func isa CompiledScalar
        return transform_solutions(res, func; kwargs...)
    elseif func isa CompiledComparison
        return transform_solutions(res, func; kwargs...)
    end
    return transform_solutions(res, func; kwargs...)
end

function transform_solutions(res::Result, fs::Vector{String}; kwargs...)
    return [transform_solutions(res, f; kwargs...) for f in fs]
end

# a simplified version meant to work with arrays of solutions
# cannot parse parameter values -- meant for time-dependent results
function transform_solutions(
    soln::Vector{T}, f::String, harm_eq::HarmonicEquation
) where {T}
    vars = remove_brackets(get_variables(harm_eq))
    transformed = Vector{T}(undef, length(soln))

    # parse the input with Symbolics
    expr = _parse_expression(f)

    rule(u) = Dict(zip(vars, u))

    transformed = map(
        x -> Symbolics.value(Symbolics.substitute(expr, rule(x); fold=Val{true}())), soln
    )
    return convert(T, transformed) # TODO is this necessary?
end
function _ast_has_complex(ex)::Bool
    ex === :im && return true
    ex isa Complex && return !iszero(imag(ex))
    if ex isa Expr
        for a in ex.args
            _ast_has_complex(a) && return true
        end
    end
    return false
end

function _try_ast_to_slp(
    ex, sym_map::Dict{Symbol,SLP.Expression}
)::Union{Nothing,SLP.Expression}
    ex isa Number && return _number_to_slp(ex)
    if ex isa Symbol
        (ex === :pi || ex === :π) && return SLP.Expression(Float64(π))
        ex === :im && return SLP.Expression(im)
        return haskey(sym_map, ex) ? sym_map[ex] : nothing
    end
    ex isa Expr || return nothing
    ex.head === :call || return nothing
    args = ex.args
    nargs = length(args) - 1
    nargs >= 1 || return nothing
    op = args[1]

    if op === :+
        acc = _try_ast_to_slp(args[2], sym_map)
        isnothing(acc) && return nothing
        for i in 3:length(args)
            t = _try_ast_to_slp(args[i], sym_map)
            isnothing(t) && return nothing
            acc = acc + t
        end
        return acc
    elseif op === :*
        acc = _try_ast_to_slp(args[2], sym_map)
        isnothing(acc) && return nothing
        for i in 3:length(args)
            t = _try_ast_to_slp(args[i], sym_map)
            isnothing(t) && return nothing
            acc = acc * t
        end
        return acc
    elseif op === :-
        a1 = _try_ast_to_slp(args[2], sym_map)
        isnothing(a1) && return nothing
        nargs == 1 && return -a1
        nargs == 2 || return nothing
        a2 = _try_ast_to_slp(args[3], sym_map)
        isnothing(a2) && return nothing
        return a1 - a2
    elseif op === :/
        nargs == 2 || return nothing
        a1 = _try_ast_to_slp(args[2], sym_map)
        a2 = _try_ast_to_slp(args[3], sym_map)
        (isnothing(a1) || isnothing(a2)) && return nothing
        return a1 / a2
    elseif op === :^
        nargs == 2 || return nothing
        base = _try_ast_to_slp(args[2], sym_map)
        isnothing(base) && return nothing
        expo = args[3]
        if expo isa Integer
            return base^Int(expo)
        end
        e = _try_ast_to_slp(expo, sym_map)
        isnothing(e) && return nothing
        return base^e
    elseif nargs == 1
        a = _try_ast_to_slp(args[2], sym_map)
        isnothing(a) && return nothing
        op === :sin && return sin(a)
        op === :cos && return cos(a)
        op === :tan && return tan(a)
        op === :asin && return asin(a)
        op === :acos && return acos(a)
        op === :atan && return atan(a)
        op === :exp && return exp(a)
        op === :log && return log(a)
        (op === :sqrt || op === :√) && return sqrt(a)
        op === :sinh && return sinh(a)
        op === :cosh && return cosh(a)
        op === :tanh && return tanh(a)
    end
    return nothing
end

@inline function _cmp_op_code(op)::UInt8
    op === :< && return 0x01
    op === :<= && return 0x02
    op === :> && return 0x03
    op === :>= && return 0x04
    op === :(==) && return 0x05
    op === :(!=) && return 0x06
    return 0x00
end

@noinline Base.@nospecializeinfer function _build_substituted_symbolics_fallback(
    @nospecialize(expr::String), @nospecialize(rules), @nospecialize(free_symbols)
)
    for s in free_symbols
        declare_variable(string(s))
    end
    parsed = _parse_expression(expr)
    subbed = _has_nonconst_rule(rules) ? substitute_all(parsed, rules) : parsed
    sym_map, slp_vars, _ = _build_slp_sym_map(free_symbols, Num[], rules)
    slp_expr = _try_symbolic_to_slp(subbed, sym_map)
    if !isnothing(slp_expr)
        seq = SLP.build_instruction_sequence_from_expressions(
            SLP.Expression[slp_expr], slp_vars, SLP.Expression[], false
        )
        is_cplx = _rules_has_complex(rules) || _expr_has_complex(subbed)
        return CompiledScalar(seq, length(free_symbols), is_cplx)
    end
    subbed_all = subbed === parsed ? substitute_all(parsed, rules) : subbed
    fn = Symbolics.build_function(subbed_all, free_symbols; expression=Val(false))
    return fn isa Tuple ? fn[1] : fn
end

""" Parse `expr` into an evaluator taking free_symbols, substituting with `rules`. """
function _build_substituted(expr::String, rules, free_symbols)
    if _has_nonconst_rule(rules)
        return _build_substituted_symbolics_fallback(expr, rules, free_symbols)
    end
    ex = Meta.parse(expr)
    sym_map, slp_vars, _ = _build_slp_sym_map(free_symbols, Num[], rules)
    if ex isa Expr && ex.head === :call && length(ex.args) == 3
        op_code = _cmp_op_code(ex.args[1])
        if op_code != 0x00
            lhs = _try_ast_to_slp(ex.args[2], sym_map)
            rhs = _try_ast_to_slp(ex.args[3], sym_map)
            if !isnothing(lhs) && !isnothing(rhs)
                is_cplx =
                    _rules_has_complex(rules) ||
                    _ast_has_complex(ex.args[2]) ||
                    _ast_has_complex(ex.args[3])
                if !is_cplx || op_code >= 0x05
                    seq = SLP.build_instruction_sequence_from_expressions(
                        SLP.Expression[lhs, rhs], slp_vars, SLP.Expression[], false
                    )
                    return CompiledComparison(seq, length(free_symbols), is_cplx, op_code)
                end
            end
        end
    end
    slp_expr = _try_ast_to_slp(ex, sym_map)
    if !isnothing(slp_expr)
        seq = SLP.build_instruction_sequence_from_expressions(
            SLP.Expression[slp_expr], slp_vars, SLP.Expression[], false
        )
        is_cplx = _rules_has_complex(rules) || _ast_has_complex(ex)
        return CompiledScalar(seq, length(free_symbols), is_cplx)
    end
    return _build_substituted_symbolics_fallback(expr, rules, free_symbols)
end

@noinline Base.@nospecializeinfer function _merge_extra_rules(
    @nospecialize(fixed_parameters), @nospecialize(rules)
)
    d = Dict(rules)
    new_keys = Num[declare_variable(string(k)) for k in keys(d)]
    return merge(fixed_parameters, Dict(zip(new_keys, values(d))))
end

""" Parse `expr` into a Symbolics.jl expression, substituting the fixed parameters of `res`
The resulting function takes in the values of the variables and swept parameters. """
function _build_substituted(expr, res::Result; rules=Dict())
    if rules isa AbstractDict && isempty(rules)
        return _build_substituted(expr, res.fixed_parameters, _free_symbols(res))
    end
    fixed_subs = _merge_extra_rules(res.fixed_parameters, rules)
    return _build_substituted(expr, fixed_subs, _free_symbols(res))
end

function _similar(type, res::Result; branches=1:branch_count(res))
    return [type(undef, length(branches)) for _ in res.solutions]
end

function _similar_slots(type, res::Result)
    return [type(undef, length(pt)) for pt in res.solutions]
end

"""
$(TYPEDSIGNATURES)

Return an array of bools to mark solutions in `res` which fall into `classes` but not `not_classes`.
Only `branches` are considered.
"""
function _get_mask(res, classes, not_classes=[]; branches=1:branch_count(res))
    classes == "all" && return fill(trues(length(branches)), size(res.solutions))
    bools = vcat(
        [res.classes[c] for c in _str_to_vec(classes)],
        [map(.!, res.classes[c]) for c in _str_to_vec(not_classes)],
    )
    return map(x -> x[[branches...]], map(.*, bools...))
end

function _get_mask(
    res::Result{D,Float64,P,F,Sp,Pr,Array{PhysicalPointSolutions,D}},
    classes,
    not_classes=[];
    branches=1:branch_count(res),
) where {D,P,F,Sp,Pr}
    br_vec = collect(branches)
    n_br = length(br_vec)
    sols = res.solutions
    out = Array{BitVector,D}(undef, size(sols))
    pos_cls, neg_cls = _resolve_class_masks(res, classes, not_classes)
    @inbounds for i in eachindex(sols)
        ps = sols[i]
        bv = falses(n_br)
        for (k, b) in enumerate(br_vec)
            slot = _branch_slot(ps, b)
            slot == 0 && continue
            bv[k] = _slot_in_classes(pos_cls, neg_cls, i, slot)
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
function _apply_mask(solns::Array{Vector{T}}, booleans) where {T}
    factors = replace.(booleans, 0 => NaN)
    return map(.*, solns, factors)
end
function _apply_mask(solns::Vector{Vector{Vector{T}}}, booleans) where {T}
    Nan_vector = NaN .* similar(solns[1][1])
    new_solns = [
        Vector{T}[booleans[i][j] ? solns[i][j] : Nan_vector for j in eachindex(solns[i])]
        for i in eachindex(solns)
    ]
    return new_solns
end

function _apply_mask_phys(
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
                slot = _branch_slot(ps, b)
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
        res::Result, x::String;
        branches=1:branch_count(res), realify=false, class=["stable"], not_class=[]
        )
    get_solutions(res::Result; branches=1:branch_count(res), class=["stable"], not_class=[])

Extract solution vectors from a `Result` object based on specified filtering criteria given
by the `class` keywords. The first method allows extracting a specific solution component by
name `x`. The second method returns complete solution vectors.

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
    Y = _apply_mask(Y, _get_mask(res, class, not_class; branches))
    return Y
end

function get_solutions(
    res::Result; branches=1:branch_count(res), class=["physical", "stable"], not_class=[]
)
    mask = _get_mask(res, class, not_class; branches)
    if res.solutions isa Array{PhysicalPointSolutions}
        return _apply_mask_phys(
            res.solutions, mask, branches, length(res.problem.variables)
        )
    end
    return _apply_mask(res.solutions, mask)
end

"""
    get_branches(
        res::Result, x::String;
        branches=1:branch_count(res), realify=false, class=["stable"], not_class=[]
        )
    get_solutions(res::Result; branches=1:branch_count(res), class=["stable"], not_class=[])

Extract solution vectors from a `Result` object based on specified filtering criteria given
by the `class` keywords. It allows extracting a specific solution component by
name `x`.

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
    Y = _apply_mask(
        transform_solutions(res, y; branches, realify),
        _get_mask(res, class, not_class; branches),
    )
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
    eom = _harmonic_equation(res, what)
    _natural_equation(eom, what) # the harmonic ansatz is only invertible in the lab frame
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
