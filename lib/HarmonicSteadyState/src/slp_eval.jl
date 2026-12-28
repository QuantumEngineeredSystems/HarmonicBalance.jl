# Zero-LLVM-compile numerical evaluation of symbolic expressions and Jacobians backed by
# `StraightLinePrograms.SystemSpec` and `StraightLinePrograms.Interpreter`.

const SLP = StraightLinePrograms

function _slp_var_symbol(x)::Symbol
    u = unwrap(x)
    return if SymbolicUtils.isterm(u)
        Symbol(SymbolicUtils.operation(u))
    else
        Symbol(var_name(Num(u)))
    end
end

function _number_to_slp(x::Number)::SLP.Expression
    x isa Irrational && return SLP.Expression(Float64(x))
    return SLP.Expression(x)
end

function _is_symbolic_zero(x)::Bool
    u = unwrap(x)
    u isa Number && return iszero(u)
    if SymbolicUtils.isconst(u)
        c = SymbolicUtils.unwrap_const(u)
        return c isa Number && iszero(c)
    end
    return false
end

function _has_nonconst_rule(rules)::Bool
    for (_, v) in pairs(rules)
        uv = unwrap(v)
        (uv isa Number || SymbolicUtils.isconst(uv)) || return true
    end
    return false
end

function _build_slp_sym_map(vars::AbstractVector, params::AbstractVector, rules=())
    sym_map = Dict{Symbol,SLP.Expression}()
    sizehint!(sym_map, length(vars) + length(params))
    # Fold scalar rules first; variables/parameters override if present
    for (k, v) in pairs(rules)
        sk = _slp_var_symbol(k)
        uv = unwrap(v)
        if uv isa Number
            sym_map[sk] = _number_to_slp(uv)
        elseif SymbolicUtils.isconst(uv)
            sym_map[sk] = _number_to_slp(SymbolicUtils.unwrap_const(uv))
        end
    end
    slp_vars = Vector{SLP.Expression}(undef, length(vars))
    for (i, v) in enumerate(vars)
        s = _slp_var_symbol(v)
        sv = SLP.variable(s)
        slp_vars[i] = sv
        sym_map[s] = sv
    end
    slp_params = Vector{SLP.Expression}(undef, length(params))
    for (i, p) in enumerate(params)
        s = _slp_var_symbol(p)
        sp = SLP.variable(s)
        slp_params[i] = sp
        sym_map[s] = sp
    end
    return sym_map, slp_vars, slp_params
end

function _try_symbolic_to_slp(
    expr,
    sym_map::Dict{Symbol,SLP.Expression},
    deriv_map::Union{Nothing,Dict{Any,SLP.Expression}}=nothing,
)::Union{Nothing,SLP.Expression}
    val = unwrap(expr)
    val isa Number && return _number_to_slp(val)
    if SymbolicUtils.isconst(val)
        return _number_to_slp(SymbolicUtils.unwrap_const(val))
    end
    if !isnothing(deriv_map) && haskey(deriv_map, val)
        return deriv_map[val]
    end
    if !SymbolicUtils.iscall(val)
        return get(sym_map, Symbol(val), nothing)
    end

    op = SymbolicUtils.operation(val)
    args = SymbolicUtils.arguments(val)

    if op isa Symbolics.Differential
        # Derivative not in deriv_map (e.g. higher-order slow-time derivative at steady state)
        return SLP.Expression(0)
    elseif op === (+)
        acc = _try_symbolic_to_slp(args[1], sym_map, deriv_map)
        isnothing(acc) && return nothing
        for i in 2:length(args)
            t = _try_symbolic_to_slp(args[i], sym_map, deriv_map)
            isnothing(t) && return nothing
            acc = acc + t
        end
        return acc
    elseif op === (*)
        acc = _try_symbolic_to_slp(args[1], sym_map, deriv_map)
        isnothing(acc) && return nothing
        for i in 2:length(args)
            t = _try_symbolic_to_slp(args[i], sym_map, deriv_map)
            isnothing(t) && return nothing
            acc = acc * t
        end
        return acc
    elseif op === (-)
        a1 = _try_symbolic_to_slp(args[1], sym_map, deriv_map)
        isnothing(a1) && return nothing
        if length(args) == 1
            return -a1
        end
        a2 = _try_symbolic_to_slp(args[2], sym_map, deriv_map)
        isnothing(a2) && return nothing
        return a1 - a2
    elseif op === (/)
        a1 = _try_symbolic_to_slp(args[1], sym_map, deriv_map)
        a2 = _try_symbolic_to_slp(args[2], sym_map, deriv_map)
        (isnothing(a1) || isnothing(a2)) && return nothing
        return a1 / a2
    elseif op === (^)
        base = _try_symbolic_to_slp(args[1], sym_map, deriv_map)
        isnothing(base) && return nothing
        expo_val = unwrap(args[2])
        if expo_val isa Integer
            return base^Int(expo_val)
        elseif SymbolicUtils.isconst(expo_val)
            c = SymbolicUtils.unwrap_const(expo_val)
            if c isa Integer || (c isa Real && isinteger(c))
                return base^Int(c)
            end
        end
        e = _try_symbolic_to_slp(expo_val, sym_map, deriv_map)
        isnothing(e) && return nothing
        return base^e
    elseif op === sin
        a = _try_symbolic_to_slp(args[1], sym_map, deriv_map)
        return isnothing(a) ? nothing : sin(a)
    elseif op === cos
        a = _try_symbolic_to_slp(args[1], sym_map, deriv_map)
        return isnothing(a) ? nothing : cos(a)
    elseif op === tan
        a = _try_symbolic_to_slp(args[1], sym_map, deriv_map)
        return isnothing(a) ? nothing : tan(a)
    elseif op === asin
        a = _try_symbolic_to_slp(args[1], sym_map, deriv_map)
        return isnothing(a) ? nothing : asin(a)
    elseif op === acos
        a = _try_symbolic_to_slp(args[1], sym_map, deriv_map)
        return isnothing(a) ? nothing : acos(a)
    elseif op === atan && length(args) == 1
        a = _try_symbolic_to_slp(args[1], sym_map, deriv_map)
        return isnothing(a) ? nothing : atan(a)
    elseif op === exp
        a = _try_symbolic_to_slp(args[1], sym_map, deriv_map)
        return isnothing(a) ? nothing : exp(a)
    elseif op === log
        a = _try_symbolic_to_slp(args[1], sym_map, deriv_map)
        return isnothing(a) ? nothing : log(a)
    elseif op === sqrt
        a = _try_symbolic_to_slp(args[1], sym_map, deriv_map)
        return isnothing(a) ? nothing : sqrt(a)
    elseif op === sinh
        a = _try_symbolic_to_slp(args[1], sym_map, deriv_map)
        return isnothing(a) ? nothing : sinh(a)
    elseif op === cosh
        a = _try_symbolic_to_slp(args[1], sym_map, deriv_map)
        return isnothing(a) ? nothing : cosh(a)
    elseif op === tanh
        a = _try_symbolic_to_slp(args[1], sym_map, deriv_map)
        return isnothing(a) ? nothing : tanh(a)
    end

    # Time-dependent symbolic variable such as u1(T)
    s = Symbol(op)
    haskey(sym_map, s) && return sym_map[s]
    return nothing
end

function _symbolic_to_slp(
    expr,
    sym_map::Dict{Symbol,SLP.Expression},
    deriv_map::Union{Nothing,Dict{Any,SLP.Expression}}=nothing,
)::SLP.Expression
    res = _try_symbolic_to_slp(expr, sym_map, deriv_map)
    isnothing(res) && throw(
        ArgumentError("Unsupported symbolic expression `$expr` for StraightLinePrograms."),
    )
    return res
end

function _expr_has_complex(expr)::Bool
    val = unwrap(expr)
    if val isa Complex
        return !iszero(imag(val))
    elseif SymbolicUtils.isconst(val)
        c = SymbolicUtils.unwrap_const(val)
        return c isa Complex && !iszero(imag(c))
    elseif SymbolicUtils.iscall(val)
        for a in SymbolicUtils.arguments(val)
            _expr_has_complex(a) && return true
        end
    end
    return false
end

function _rules_has_complex(rules)::Bool
    for (_, v) in pairs(rules)
        _expr_has_complex(v) && return true
    end
    return false
end

"""
Zero-LLVM-compile matrix evaluator backed by a `StraightLinePrograms.InstructionSequence`.
Thread-safe on direct calls; supports zero-allocation in-place evaluation with a per-task
`SLP.Interpreter`.
"""
struct CompiledMatrix
    seq::SLP.InstructionSequence
    nr::Int
    nc::Int
    nvars::Int
    is_complex::Bool
end

@inline function _execute_slp!(
    out::AbstractVector{ET},
    interp::SLP.Interpreter{Vector{ET}},
    nvars::Int,
    vals::AbstractVector,
) where {ET}
    if nvars == 0
        SLP.execute!(out, interp, ET[])
    else
        v = vals isa Vector{ET} ? vals : ET[ET(x) for x in vals]
        SLP.execute!(out, interp, v)
    end
    return out
end

function _build_slp_matrix(
    mat::AbstractMatrix{Num}, variables::Vector{Num}; rules=Dict()
)::CompiledMatrix
    mat_eff = _has_nonconst_rule(rules) ? substitute_all(mat, rules) : mat
    sym_map, slp_vars, _ = _build_slp_sym_map(variables, Num[], rules)
    exprs = SLP.Expression[_symbolic_to_slp(e, sym_map) for e in vec(mat_eff)]
    seq = SLP.build_instruction_sequence_from_expressions(
        exprs, slp_vars, SLP.Expression[], false
    )
    is_cplx = _rules_has_complex(rules) || any(_expr_has_complex, mat_eff)
    return CompiledMatrix(seq, size(mat, 1), size(mat, 2), length(variables), is_cplx)
end

function _eval_slp_matrix(::Type{ET}, m::CompiledMatrix, vals::AbstractVector) where {ET}
    out = Matrix{ET}(undef, m.nr, m.nc)
    interp = SLP.Interpreter(Vector{ET}, m.seq)
    _execute_slp!(vec(out), interp, m.nvars, vals)
    return out
end

function (m::CompiledMatrix)(vals::AbstractVector{T}) where {T<:Number}
    if m.is_complex || T <: Complex
        return _eval_slp_matrix(ComplexF64, m, vals)
    else
        return _eval_slp_matrix(Float64, m, vals)
    end
end

"""
Zero-LLVM-compile evaluator for a scalar expression backed by `StraightLinePrograms`.
"""
struct CompiledScalar
    seq::SLP.InstructionSequence
    nvars::Int
    is_complex::Bool
end

function _eval_slp_scalar(::Type{ET}, s::CompiledScalar, vals::AbstractVector) where {ET}
    out = Vector{ET}(undef, 1)
    interp = SLP.Interpreter(Vector{ET}, s.seq)
    _execute_slp!(out, interp, s.nvars, vals)
    return out[1]
end

function (s::CompiledScalar)(vals::AbstractVector{T}) where {T<:Number}
    if s.is_complex || T <: Complex
        return _eval_slp_scalar(ComplexF64, s, vals)
    else
        return _eval_slp_scalar(Float64, s, vals)
    end
end

struct _RealScalarSLP{ET,I}
    interp::I
    out::Vector{ET}
    eval_buf::Vector{ET}
    nvars::Int
end

function (w::_RealScalarSLP{ET})(vals::Vector{Float64})::Float64 where {ET}
    if w.nvars > 0
        @inbounds for j in 1:w.nvars
            w.eval_buf[j] = ET(vals[j])
        end
    end
    SLP.execute!(w.out, w.interp, w.eval_buf)
    return Float64(real(w.out[1]))
end

function _real_scalar_evaluator(f::CompiledScalar)
    if f.is_complex
        interp = SLP.Interpreter(Vector{ComplexF64}, f.seq)
        return _RealScalarSLP(
            interp,
            Vector{ComplexF64}(undef, 1),
            Vector{ComplexF64}(undef, f.nvars),
            f.nvars,
        )
    else
        interp = SLP.Interpreter(Vector{Float64}, f.seq)
        return _RealScalarSLP(
            interp, Vector{Float64}(undef, 1), Vector{Float64}(undef, f.nvars), f.nvars
        )
    end
end
_real_scalar_evaluator(f) = f

struct CompiledComparison
    seq::SLP.InstructionSequence
    nvars::Int
    is_complex::Bool
    op::UInt8 # 1: <, 2: <=, 3: >, 4: >=, 5: ==, 6: !=
end

@inline function _apply_slp_cmp(op::UInt8, a, b)::Bool
    op == 0x01 && return a < b
    op == 0x02 && return a <= b
    op == 0x03 && return a > b
    op == 0x04 && return a >= b
    op == 0x05 && return a == b
    return a != b
end

function _eval_slp_comparison(
    ::Type{ET}, c::CompiledComparison, vals::AbstractVector
) where {ET}
    out = Vector{ET}(undef, 2)
    interp = SLP.Interpreter(Vector{ET}, c.seq)
    _execute_slp!(out, interp, c.nvars, vals)
    return _apply_slp_cmp(c.op, out[1], out[2])
end

function (c::CompiledComparison)(vals::AbstractVector{T}) where {T<:Number}
    if c.is_complex || T <: Complex
        return _eval_slp_comparison(ComplexF64, c, vals)
    else
        return _eval_slp_comparison(Float64, c, vals)
    end
end

"""
Zero-LLVM-compile implicit Jacobian evaluator `vals -> -J1(vals) \\ J0(vals)` for a
`HarmonicEquation`, computing both `J0 = ∂R/∂u` and `J1 = ∂R/∂(du/dT)` at `du = 0` in one
`StraightLinePrograms.SystemSpec` Jacobian pass.
"""
struct CompiledImplicitJacobian
    seq::SLP.InstructionSequence
    n::Int
    # Maps each harmonic variable `1:n` to its index in `vals` (0 if fixed by `rules`, e.g. gauge-fixed LC)
    var_idx::Vector{Int}
    var_const::Vector{ComplexF64}
    var_const_real::Vector{Float64}
    # Maps each parameter of `seq` to its index in `vals`
    param_idx::Vector{Int}
    is_complex::Bool
end

struct _CompiledImplicitJacobianWorkspace{T<:Union{Float64,ComplexF64}}
    interp::SLP.Interpreter{Vector{T}}
    x_buf::Vector{T}
    p_buf::Vector{T}
    r_buf::Vector{T}
    J_all::Matrix{T}
    J0::Matrix{T}
    J1::Matrix{T}
end

function _CompiledImplicitJacobianWorkspace(
    ::Type{T}, j::CompiledImplicitJacobian
) where {T<:Union{Float64,ComplexF64}}
    n = j.n
    return _CompiledImplicitJacobianWorkspace{T}(
        SLP.Interpreter(Vector{T}, j.seq),
        zeros(T, 2n),
        Vector{T}(undef, length(j.param_idx)),
        Vector{T}(undef, n),
        Matrix{T}(undef, n, 2n),
        Matrix{T}(undef, n, n),
        Matrix{T}(undef, n, n),
    )
end
function _CompiledImplicitJacobianWorkspace(j::CompiledImplicitJacobian)
    return _CompiledImplicitJacobianWorkspace(ComplexF64, j)
end

function _eval_implicit_jacobian!(
    J_out::Matrix{T},
    ws::_CompiledImplicitJacobianWorkspace{T},
    j::CompiledImplicitJacobian,
    vals::AbstractVector,
) where {T<:Union{Float64,ComplexF64}}
    n = j.n
    x_buf = ws.x_buf
    vconst = T === Float64 ? j.var_const_real : j.var_const
    @inbounds for i in 1:n
        idx = j.var_idx[i]
        x_buf[i] = idx > 0 ? T(vals[idx]) : vconst[i]
        x_buf[n + i] = zero(T)
    end
    p_buf = ws.p_buf
    @inbounds for i in eachindex(j.param_idx)
        p_buf[i] = T(vals[j.param_idx[i]])
    end
    if isempty(p_buf)
        SLP.execute!(ws.r_buf, ws.J_all, ws.interp, x_buf)
    else
        SLP.execute!(ws.r_buf, ws.J_all, ws.interp, x_buf, p_buf)
    end
    J_all = ws.J_all
    if n == 2 && T === Float64
        @inbounds begin
            a = J_all[1, 3]
            c = J_all[2, 3]
            b = J_all[1, 4]
            d = J_all[2, 4]
            inv_det = 1.0 / muladd(a, d, -b * c)
            e = J_all[1, 1]
            g = J_all[2, 1]
            f = J_all[1, 2]
            h = J_all[2, 2]
            J_out[1, 1] = muladd(-d, e, b * g) * inv_det
            J_out[2, 1] = muladd(c, e, -a * g) * inv_det
            J_out[1, 2] = muladd(-d, f, b * h) * inv_det
            J_out[2, 2] = muladd(c, f, -a * h) * inv_det
        end
        return J_out
    end
    J1 = ws.J1
    @inbounds for col in 1:n, row in 1:n
        J_out[row, col] = J_all[row, col]
        J1[row, col] = J_all[row, n + col]
    end
    ldiv!(lu!(J1; check=false), J_out)
    @inbounds for k in eachindex(J_out)
        J_out[k] = -J_out[k]
    end
    return J_out
end

function (j::CompiledImplicitJacobian)(vals::AbstractVector)
    ws = _CompiledImplicitJacobianWorkspace(j)
    return _eval_implicit_jacobian!(ws.J0, ws, j, vals)
end

function _needs_expand_derivatives(expr, deriv_map::Dict{Any,SLP.Expression})::Bool
    val = unwrap(expr)
    SymbolicUtils.iscall(val) || return false
    haskey(deriv_map, val) && return false
    op = SymbolicUtils.operation(val)
    args = SymbolicUtils.arguments(val)
    if op isa Symbolics.Differential
        inner = unwrap(args[1])
        if SymbolicUtils.iscall(inner) &&
            SymbolicUtils.operation(inner) isa Symbolics.Differential
            return _needs_expand_derivatives(inner, deriv_map)
        end
        return true
    end
    for a in args
        _needs_expand_derivatives(a, deriv_map) && return true
    end
    return false
end

function _build_slp_implicit_jacobian(
    eom::HarmonicEquation, sym_order::Vector{Num}, rules
)::CompiledImplicitJacobian
    T = get_independent_variables(eom)[1]
    vars = get_variables(eom)
    n = length(vars)

    # Index lookup for `sym_order`
    order_idx = Dict{Symbol,Int}()
    for (i, s) in enumerate(sym_order)
        order_idx[_slp_var_symbol(s)] = i
    end

    # Fixed scalar rules map
    fixed_vals = Dict{Symbol,ComplexF64}()
    is_cplx = false
    for (k, v) in pairs(rules)
        sk = _slp_var_symbol(k)
        uv = unwrap(v)
        if uv isa Number
            cv = ComplexF64(uv)
            fixed_vals[sk] = cv
            iszero(imag(cv)) || (is_cplx = true)
        elseif SymbolicUtils.isconst(uv)
            cv = ComplexF64(SymbolicUtils.unwrap_const(uv))
            fixed_vals[sk] = cv
            iszero(imag(cv)) || (is_cplx = true)
        end
    end

    # Build SLP variables [u_1..u_n, du_1..du_n] and parameters (symbols in sym_order not in u)
    sym_map = Dict{Symbol,SLP.Expression}()
    for (sk, val) in fixed_vals
        sym_map[sk] = _number_to_slp(iszero(imag(val)) ? real(val) : val)
    end

    slp_vars = Vector{SLP.Expression}(undef, 2n)
    var_idx = Vector{Int}(undef, n)
    var_const = zeros(ComplexF64, n)
    var_const_real = zeros(Float64, n)
    var_syms = Set{Symbol}()
    deriv_map = Dict{Any,SLP.Expression}()

    for (i, v) in enumerate(vars)
        sv = _slp_var_symbol(v)
        push!(var_syms, sv)
        u_expr = SLP.variable(sv)
        du_expr = SLP.variable(Symbol("__slp_du_", i))
        slp_vars[i] = u_expr
        slp_vars[n + i] = du_expr
        sym_map[sv] = u_expr
        deriv_map[unwrap(d(v, T, 1))] = du_expr
        idx = get(order_idx, sv, 0)
        var_idx[i] = idx
        if idx == 0
            cv = get(fixed_vals, sv, zero(ComplexF64))
            var_const[i] = cv
            var_const_real[i] = real(cv)
        end
    end

    slp_params = SLP.Expression[]
    param_idx = Int[]
    for (i, s) in enumerate(sym_order)
        sp = _slp_var_symbol(s)
        sp in var_syms && continue
        p_expr = SLP.variable(sp)
        push!(slp_params, p_expr)
        push!(param_idx, i)
        sym_map[sp] = p_expr
    end

    has_sym_rule = _has_nonconst_rule(rules)
    eqs = eom.equations
    R_slp = Vector{SLP.Expression}(undef, length(eqs))
    for i in eachindex(eqs)
        eq = has_sym_rule ? substitute_all(eqs[i], rules) : eqs[i]
        if !is_cplx && (_expr_has_complex(eq.lhs) || _expr_has_complex(eq.rhs))
            is_cplx = true
        end
        if _needs_expand_derivatives(eq.lhs, deriv_map) ||
            _needs_expand_derivatives(eq.rhs, deriv_map)
            R_slp[i] = _symbolic_to_slp(
                Symbolics.expand_derivatives(eq.lhs - eq.rhs), sym_map, deriv_map
            )
        else
            slp_lhs = _symbolic_to_slp(eq.lhs, sym_map, deriv_map)
            if _is_symbolic_zero(eq.rhs)
                R_slp[i] = slp_lhs
            else
                R_slp[i] = slp_lhs - _symbolic_to_slp(eq.rhs, sym_map, deriv_map)
            end
        end
    end
    jac_seq = SLP.build_instruction_sequence_from_expressions(
        R_slp, slp_vars, slp_params, true
    )
    return CompiledImplicitJacobian(
        jac_seq, n, var_idx, var_const, var_const_real, param_idx, is_cplx
    )
end

"""
Zero-LLVM-compile direct Jacobian evaluator `vals -> ∂eqs/∂vars` for explicitly entered
symbolic systems (replaces `compute_and_compile_Jacobian` RGF compilation).
"""
struct CompiledDirectJacobian
    seq::SLP.InstructionSequence
    n::Int
    n_swept::Int
end

struct _CompiledDirectJacobianWorkspace
    interp::SLP.Interpreter{Vector{ComplexF64}}
    x_buf::Vector{ComplexF64}
    p_buf::Vector{ComplexF64}
    r_buf::Vector{ComplexF64}
    J_out::Matrix{ComplexF64}
end

function _CompiledDirectJacobianWorkspace(j::CompiledDirectJacobian)
    n = j.n
    return _CompiledDirectJacobianWorkspace(
        SLP.Interpreter(Vector{ComplexF64}, j.seq),
        Vector{ComplexF64}(undef, n),
        Vector{ComplexF64}(undef, j.n_swept),
        Vector{ComplexF64}(undef, n),
        Matrix{ComplexF64}(undef, n, n),
    )
end

function _eval_direct_jacobian!(
    J_out::Matrix{ComplexF64},
    ws::_CompiledDirectJacobianWorkspace,
    j::CompiledDirectJacobian,
    vals::AbstractVector,
)
    n = j.n
    x_buf = ws.x_buf
    @inbounds for i in 1:n
        x_buf[i] = ComplexF64(vals[i])
    end
    if j.n_swept == 0
        SLP.execute!(ws.r_buf, J_out, ws.interp, x_buf)
    else
        p_buf = ws.p_buf
        @inbounds for i in 1:j.n_swept
            p_buf[i] = ComplexF64(vals[n + i])
        end
        SLP.execute!(ws.r_buf, J_out, ws.interp, x_buf, p_buf)
    end
    return J_out
end

function (j::CompiledDirectJacobian)(vals::AbstractVector)
    ws = _CompiledDirectJacobianWorkspace(j)
    return _eval_direct_jacobian!(ws.J_out, ws, j, vals)
end

function _build_slp_direct_jacobian(
    equations::Vector{Num}, variables::Vector{Num}, swept::AbstractDict, fixed::AbstractDict
)::CompiledDirectJacobian
    swept_syms = collect(keys(swept))
    eqs_eff = _has_nonconst_rule(fixed) ? substitute_all(equations, fixed) : equations
    sym_map, slp_vars, slp_params = _build_slp_sym_map(variables, swept_syms, fixed)
    eqs_slp = SLP.Expression[_symbolic_to_slp(e, sym_map) for e in eqs_eff]
    jac_seq = SLP.build_instruction_sequence_from_expressions(
        eqs_slp, slp_vars, slp_params, true
    )
    return CompiledDirectJacobian(jac_seq, length(variables), length(swept_syms))
end

# HomotopyContinuation.System constructors built directly on StraightLinePrograms.Expression
# (HC.Expression === SLP.Expression) without `@eval`.
function HomotopyContinuation.System(eom::HarmonicEquation)
    vars = get_variables(eom)
    pars = eom.parameters
    sym_map, conv_vars, conv_para = _build_slp_sym_map(vars, pars)
    eqs = eom.equations
    hc_eqs = Vector{HC.Expression}(undef, length(eqs))
    for i in eachindex(eqs)
        eq = eqs[i]
        hc_lhs = _symbolic_to_slp(eq.lhs, sym_map)
        hc_eqs[i] =
            _is_symbolic_zero(eq.rhs) ? hc_lhs : hc_lhs - _symbolic_to_slp(eq.rhs, sym_map)
    end
    return HC.System(hc_eqs; variables=conv_vars, parameters=conv_para)
end

const _SymbolicExpr = Union{Num,SymbolicUtils.BasicSymbolic}

function HomotopyContinuation.System(
    eqs::AbstractVector{<:_SymbolicExpr},
    vars::AbstractVector{<:_SymbolicExpr},
    pars::AbstractVector,
)
    sym_map, conv_vars, conv_para = _build_slp_sym_map(vars, pars)
    hc_eqs = HC.Expression[_symbolic_to_slp(eq, sym_map) for eq in eqs]
    return HC.System(hc_eqs; variables=conv_vars, parameters=conv_para)
end
