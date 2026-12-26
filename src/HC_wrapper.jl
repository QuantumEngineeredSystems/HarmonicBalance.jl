module HC_wrapper
using QuestBase: HarmonicEquation

using Symbolics: Num, get_variables

using HomotopyContinuation: HomotopyContinuation
const HC = HomotopyContinuation

using ..HarmonicSteadyState:
    _slp_var_symbol, _build_slp_sym_map, _symbolic_to_slp, _is_symbolic_zero

"Converts a Num into an HC Expression variable without `@eval`."
Num_to_Variable(x::Num)::HC.Expression = HC.variable(_slp_var_symbol(x))

"Converts a Num dictionary into an HC Expression dictionary."
function Num_to_Variable(dict::Dict{Num,T}) where {T<:Number}
    return Dict{HC.Expression,T}(Num_to_Variable(key) => dict[key] for key in keys(dict))
end

function HomotopyContinuation.System(eom::HarmonicEquation)
    vars = get_variables(eom)
    pars = eom.parameters
    sym_map, conv_vars, conv_para = _build_slp_sym_map(vars, pars)
    eqs = eom.equations
    hc_eqs = Vector{HC.Expression}(undef, length(eqs))
    for i in eachindex(eqs)
        eq = eqs[i]
        hc_lhs = _symbolic_to_slp(eq.lhs, sym_map)
        if _is_symbolic_zero(eq.rhs)
            hc_eqs[i] = hc_lhs
        else
            hc_eqs[i] = hc_lhs - _symbolic_to_slp(eq.rhs, sym_map)
        end
    end
    return HC.System(hc_eqs; variables=conv_vars, parameters=conv_para)
end

function HomotopyContinuation.System(eqs, vars, pars)
    sym_map, conv_vars, conv_para = _build_slp_sym_map(vars, pars)
    hc_eqs = HC.Expression[_symbolic_to_slp(eq, sym_map) for eq in eqs]
    return HC.System(hc_eqs; variables=conv_vars, parameters=conv_para)
end

end
