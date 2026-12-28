module QuantumCumulantsExt

using QuantumCumulants: MeanfieldEquations
using QuantumCumulants.SecondQuantizedAlgebra: QField
using OrderedCollections: OrderedDict
using Symbolics: Symbolics, Num
using SymbolicUtils: SymbolicUtils
using HarmonicSteadyState: HarmonicSteadyState, Result
using HarmonicSteadyState.LinearResponse: ResponseFrame
using QuestBase: QuestBase

# the mean-field equations are of first order
HarmonicSteadyState.natural_order(::MeanfieldEquations, x::Num) = 1

function questbase_qc_ext()
    ext = Base.get_extension(QuestBase, :QuantumCumulantsExt)
    isnothing(ext) && error("QuestBase's QuantumCumulantsExt is not loaded.")
    return ext
end

function is_complex_parameter(p::Union{Num,SymbolicUtils.BasicSymbolic})
    return !(SymbolicUtils.symtype(Symbolics.unwrap(p)) <: Real)
end
is_complex_parameter(p::Complex{Num}) = !iszero(imag(p))

function real_parameter_values(pairs, parts; swept::Bool)
    values = OrderedDict{Num,Any}()
    for (k, v) in pairs
        if is_complex_parameter(k)
            swept && throw(
                ArgumentError(
                    "The complex parameter $k cannot be swept as a whole; sweep real($k) \
                    or imag($k).",
                ),
            )
            values[parts[real(k)]] = real(v)
            values[parts[imag(k)]] = imag(v)
        else
            values[get(parts, real(k), real(k))] = v
        end
    end
    return values
end

function real_parameter_values(pair::Pair, parts; swept::Bool)
    return real_parameter_values((pair,), parts; swept)
end

function HarmonicSteadyState.HomotopyContinuationProblem(
    MFeqs::MeanfieldEquations, parameters, swept, fixed; frequencies=Dict()
)
    qc_ext = questbase_qc_ext()
    _, parts = qc_ext.real_parameters(parameters)
    # through the harmonic equations, so the problem retains the quadratures of the averages
    return HarmonicSteadyState.HomotopyContinuationProblem(
        QuestBase.HarmonicEquation(MFeqs, parameters; frequencies),
        real_parameter_values(swept, parts; swept=true),
        real_parameter_values(fixed, parts; swept=false),
    )
end

"The natural variable of `res` for the average of the operator `op`."
function natural_variable(res::Result, op::QField)
    qc_ext = questbase_qc_ext()
    name = qc_ext.natural_variable_name(op)
    eom = source_harmonic_equation(res)
    for hv in eom.variables
        vname = QuestBase.var_name(hv.natural_variable)
        if vname == name || vname == name * "ᵣ"
            return hv.natural_variable
        end
    end
    adjoint = qc_ext.natural_variable_name(op')
    if any(hv -> QuestBase.var_name(hv.natural_variable) == adjoint, eom.variables)
        error(
            "The average of $op is stored as that of its adjoint, $adjoint, which comes \
            first in the operators of the mean-field equations. Select $(op') instead, or \
            list $op first."
        )
    end
    iv = only(QuestBase.get_independent_variables(eom))
    return QuestBase.declare_variable(name, iv)
end

function source_harmonic_equation(res::Result)
    return HarmonicSteadyState._harmonic_equation(res, "select the average of an operator")
end

"""
    to_lab_frame(res::Result, op, times; index::Int, branch::Int)

The average of the operator `op` at `times` in the lab frame,
``\\langle \\mathrm{op} \\rangle(t) = (a_r + i a_i) e^{-i\\omega t}``, for the steady state
at `index` on `branch` of `res`, with ``\\omega`` the frequency of its frame. A real
average, such as ``\\langle a^\\dagger a \\rangle``, is constant. Requires the frame
frequencies, given as `HarmonicEquation(eqs, parameters; frequencies)`.
"""
function HarmonicSteadyState.to_lab_frame(
    res::Result, op::QField, times; index::Int, branch::Int
)
    natural = natural_variable(res, op)
    eom = source_harmonic_equation(res)
    parts = filter(hv -> isequal(hv.natural_variable, natural), eom.variables)
    ω = first(parts).ω
    known = all(Symbolics.get_variables(ω)) do v
        return any(p -> isequal(p, v), eom.parameters)
    end
    known || error(
        "The frame frequency of $op is unknown, so its average has no lab frame. Give it to \
        the harmonic equations, as `HarmonicEquation(eqs, parameters; frequencies)`.",
    )
    solution = res[index][branch]
    value(x) = ComplexF64(Symbolics.value(QuestBase.substitute_all(x, solution)))
    amplitude = sum(zip(parts, (1, im))) do (hv, unit)
        return unit * value(QuestBase.remove_brackets(hv.symbol))
    end
    return amplitude .* cis.(-real(value(ω)) .* times)
end

for f in (:get_susceptibility, :get_noise_spectrum)
    @eval function HarmonicSteadyState.$f(
        res::Result, op::QField, branch, frame::ResponseFrame; kwargs...
    )
        return HarmonicSteadyState.$f(
            res, natural_variable(res, op), branch, frame; kwargs...
        )
    end
end

end
