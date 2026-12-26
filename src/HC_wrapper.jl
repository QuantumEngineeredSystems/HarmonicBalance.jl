module HC_wrapper
using QuestBase: var_name, HarmonicEquation

using Symbolics: Num, expand_derivatives, get_variables
using SymbolicUtils:
    SymbolicUtils, arguments, iscall, isconst, isterm, operation, unwrap, unwrap_const

using QuestBase: remove_brackets

using HomotopyContinuation: HomotopyContinuation
const HC = HomotopyContinuation

_var_symbol(x::Num)::Symbol =
    isterm(unwrap(x)) ? Symbol(operation(unwrap(x))) : Symbol(var_name(x))

"Converts a Num into an HC Expression variable without `@eval`."
Num_to_Variable(x::Num)::HC.Expression = HC.variable(_var_symbol(x))

"Converts a Num dictionary into an HC Expression dictionary."
function Num_to_Variable(dict::Dict{Num,T}) where {T<:Number}
    return Dict{HC.Expression,T}(Num_to_Variable(key) => dict[key] for key in keys(dict))
end

function _number_to_hc_expr(x::Number)::HC.Expression
    x isa Irrational && return HC.Expression(Float64(x))
    return HC.Expression(x)
end

function _symbolic_to_hc_expr(expr, sym_map::Dict{Symbol,HC.Expression})::HC.Expression
    val = unwrap(expr)
    val isa Number && return _number_to_hc_expr(val)
    if isconst(val)
        return _number_to_hc_expr(unwrap_const(val))
    end
    if !iscall(val)
        s = Symbol(val)
        return get(sym_map, s) do
            return HC.variable(s)
        end
    end

    op = operation(val)
    args = arguments(val)

    if op === (+)
        acc = _symbolic_to_hc_expr(args[1], sym_map)
        for i in 2:length(args)
            acc = acc + _symbolic_to_hc_expr(args[i], sym_map)
        end
        return acc
    elseif op === (*)
        acc = _symbolic_to_hc_expr(args[1], sym_map)
        for i in 2:length(args)
            acc = acc * _symbolic_to_hc_expr(args[i], sym_map)
        end
        return acc
    elseif op === (-)
        if length(args) == 1
            return -_symbolic_to_hc_expr(args[1], sym_map)
        end
        return _symbolic_to_hc_expr(args[1], sym_map) -
               _symbolic_to_hc_expr(args[2], sym_map)
    elseif op === (/)
        return _symbolic_to_hc_expr(args[1], sym_map) /
               _symbolic_to_hc_expr(args[2], sym_map)
    elseif op === (^)
        base = _symbolic_to_hc_expr(args[1], sym_map)
        expo_val = unwrap(args[2])
        if expo_val isa Integer
            return base^Int(expo_val)
        elseif isconst(expo_val)
            c = unwrap_const(expo_val)
            if c isa Integer
                return base^Int(c)
            elseif c isa Real && isinteger(c)
                return base^Int(c)
            end
        end
        return base^_symbolic_to_hc_expr(expo_val, sym_map)
    elseif op === sin
        return sin(_symbolic_to_hc_expr(args[1], sym_map))
    elseif op === cos
        return cos(_symbolic_to_hc_expr(args[1], sym_map))
    elseif op === tan
        return tan(_symbolic_to_hc_expr(args[1], sym_map))
    elseif op === exp
        return exp(_symbolic_to_hc_expr(args[1], sym_map))
    elseif op === log
        return log(_symbolic_to_hc_expr(args[1], sym_map))
    elseif op === sqrt
        return sqrt(_symbolic_to_hc_expr(args[1], sym_map))
    elseif op === sinh
        return sinh(_symbolic_to_hc_expr(args[1], sym_map))
    elseif op === cosh
        return cosh(_symbolic_to_hc_expr(args[1], sym_map))
    elseif op === tanh
        return tanh(_symbolic_to_hc_expr(args[1], sym_map))
    end

    # Time-dependent symbolic variable such as u1(T)
    s = Symbol(op)
    haskey(sym_map, s) && return sym_map[s]
    return throw(
        ArgumentError(
            "Unsupported symbolic operation `$op` in HomotopyContinuation system."
        ),
    )
end

function HomotopyContinuation.System(eom::HarmonicEquation)
    eqs = expand_derivatives.(remove_brackets(eom))
    vars = get_variables(eom)
    pars = eom.parameters
    return HC.System(eqs, vars, pars)
end

function HomotopyContinuation.System(eqs, vars, pars)
    sym_map = Dict{Symbol,HC.Expression}()
    conv_vars = Vector{HC.Expression}(undef, length(vars))
    for (i, v) in enumerate(vars)
        s = _var_symbol(v)
        hv = HC.variable(s)
        conv_vars[i] = hv
        sym_map[s] = hv
    end
    conv_para = Vector{HC.Expression}(undef, length(pars))
    for (i, p) in enumerate(pars)
        s = _var_symbol(p)
        hp = HC.variable(s)
        conv_para[i] = hp
        sym_map[s] = hp
    end
    hc_eqs = HC.Expression[_symbolic_to_hc_expr(eq, sym_map) for eq in eqs]
    return HC.System(hc_eqs; variables=conv_vars, parameters=conv_para)
end

end
