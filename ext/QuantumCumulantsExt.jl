module QuantumCumulantsExt

using QuantumCumulants: QuantumCumulants, average, meanfield, MeanfieldEquations
using QuantumCumulants.SecondQuantizedAlgebra: QField, QAdd
using Symbolics: Symbolics, Num, expand, @variables
using SymbolicUtils: SymbolicUtils
using HarmonicSteadyState: HarmonicSteadyState, Result, ResponseFrame
using QuestBase: QuestBase
using OrderedCollections: OrderedDict

export HomotopyContinuationProblem

function find_conjugate_pairs(ops)
    pairs = Tuple{Int,Int}[]
    for i in 1:length(ops)
        for j in i:length(ops)
            if isequal(ops[i], ops[j]')
                push!(pairs, (i, j))
            end
        end
    end
    return pairs
end

"""
The mean-field `equations` of the averages `ops_av` as a `DifferentialEquation` in `iv`: a
complex variable for a complex average such as ``\\langle a \\rangle``, a real one for a
real average such as ``\\langle a^\\dagger a \\rangle``, with the real and imaginary
parts of the complex parameters replaced by `parts`. Also returns the variable, operator
index, name and realness of each average.
"""
function mean_field_equation(equations, ops_av, conjugate_pairs, iv, parts)
    variables = Union{Num,Complex{Num}}[]
    averages = Tuple{Int,String,Bool}[] # operator, name and realness of each average
    values = Dict{Any,Union{Num,Complex{Num}}}()
    # a complex parameter `η` becomes `ηᵣ + i ηᵢ`, also within terms such as `real(-η)`
    for (k, v) in parts
        x = Symbolics.unwrap(k)
        SymbolicUtils.operation(x) === real || continue
        η = only(SymbolicUtils.arguments(x))
        values[η] = v + im * parts[imag(Symbolics.wrap(η))]
    end
    for (i, j) in conjugate_pairs
        name = replace(
            string(ops_av[i]),
            "⟨" => "",
            "⟩" => "",
            "*" => "",
            "′" => "⁺",
            "'" => "⁺",
            " " => "",
        )
        push!(averages, (i, name, i == j))
        if i == j
            x = QuestBase.declare_variable(name * "ᵣ", Num(iv))
            values[Symbolics.unwrap(ops_av[i])] = x
            push!(variables, x)
        else
            z = only(@variables $(Symbol(name))(iv)::Complex)
            values[Symbolics.unwrap(ops_av[i])] = z
            values[Symbolics.unwrap(ops_av[j])] = conj(z)
            push!(variables, z)
        end
    end
    eqs = [
        QuestBase.d(x, Num(iv)) ~ complex_value(eq, values) for
        (x, eq) in zip(variables, equations)
    ]
    return QuestBase.DifferentialEquation(eqs, variables), averages
end

"""
The expression `expr`, which may hold `im` within a real expression tree, evaluated with
complex `values` for its averages, as a `Num` or `Complex{Num}` whose real and imaginary
parts are real expressions.
"""
function complex_value(expr, values)
    x = Symbolics.unwrap(expr)
    haskey(values, x) && return values[x]
    # numbers stay numbers, such as the integer exponent of a power
    constant = SymbolicUtils.unwrap_const(x)
    constant isa Number && return constant
    # the mean-field equations write the imaginary unit as a symbol `im`
    SymbolicUtils.issym(x) && nameof(x) == :im && return im
    SymbolicUtils.iscall(x) || return Num(x)
    arguments = [complex_value(a, values) for a in SymbolicUtils.arguments(x)]
    return SymbolicUtils.operation(x)(arguments...)
end

function mean_field_system(eqs::MeanfieldEquations, parts)
    ops = union(eqs.operators, [c' for c in eqs.operators])
    ops_av = average.(ops)
    conjugate_pairs = find_conjugate_pairs(ops)

    # the equation of each average, in the order of the averages
    equations = map(conjugate_pairs) do (i, _)
        k = findfirst(o -> isequal(o, ops[i]), eqs.operators)
        isnothing(k) && error("The mean-field equations have no equation for $(ops[i]).")
        return eqs.equations[k].rhs
    end
    diff_eq, averages = mean_field_equation(
        equations, ops_av, conjugate_pairs, eqs.iv, parts
    )
    return diff_eq, ops, averages
end

function compute_real_equations(eqs::MeanfieldEquations, parts)
    diff_eq, ops, averages = mean_field_system(eqs, parts)
    # the real part of each equation, then the imaginary part unless the average is real
    vars = collect(keys(diff_eq.equations))
    eqs_real = Num[expand(diff_eq.equations[x].rhs) for x in vars]
    return eqs_real, vars, ops, averages
end

"""
    DifferentialEquation(eqs::MeanfieldEquations)

The mean-field equations `eqs` as a first-order `DifferentialEquation` in the averages of
its operators: a complex variable for a complex average such as ``\\langle a \\rangle``,
and a real one for a real average such as ``\\langle a^\\dagger a \\rangle``.

This lets lab-frame mean-field equations be passed through `add_harmonic!` and
`get_harmonic_equations` or `get_krylov_equations`. A complex parameter `η` becomes the
real parameters `ηᵣ` and `ηᵢ`. The Hamiltonian-derived probe coupling of all averages
(including higher-order cumulants) is stored on the resulting `DifferentialEquation` so
linear response propagates through averaging.
"""
function QuestBase.DifferentialEquation(eqs::MeanfieldEquations)
    ops = union(eqs.operators, [c' for c in eqs.operators])
    avg_syms = Set(Symbolics.unwrap.(average.(ops)))
    symbols = mapreduce(eq -> Symbolics.get_variables(eq.rhs), union, eqs.equations)
    # skip averages and the imaginary unit symbol `im`
    parameters = [
        Symbolics.wrap(v) for
        v in symbols if SymbolicUtils.issym(v) && nameof(v) != :im && !(v in avg_syms)
    ]
    _, parts = real_parameters(filter(is_complex, parameters))
    diff_eq, ops, averages = mean_field_system(eqs, parts)
    vars = collect(keys(diff_eq.equations))
    eqs_real = Num[expand(diff_eq.equations[x].rhs) for x in vars]
    diff_eq.probe = input_probe(eqs, averages, ops, eqs_real, vars, nothing, parts)
    return diff_eq
end

"""
    add_harmonic!(de::DifferentialEquation, op::QField, ω)

Add the harmonic `ω` to the natural variable of `de` corresponding to the average of `op`.
"""
function QuestBase.add_harmonic!(de::QuestBase.DifferentialEquation, op::QField, ω)
    name = natural_variable_name(op)
    for var in keys(de.harmonics)
        vname = QuestBase.var_name(var)
        if vname == name || vname == name * "ᵣ"
            return QuestBase.add_harmonic!(de, var, ω)
        end
    end
    adjoint = natural_variable_name(op')
    if any(var -> QuestBase.var_name(var) == adjoint, keys(de.harmonics))
        error("The average of $op is stored as that of its adjoint, $adjoint, which comes \
            first in the operators of the mean-field equations. Add the harmonic to \
            $(op') instead, or list $op first.")
    end
    iv = only(QuestBase.get_independent_variables(de))
    return QuestBase.add_harmonic!(de, QuestBase.declare_variable(name, iv), ω)
end

# the mean-field equations are of first order
HarmonicSteadyState.natural_order(::MeanfieldEquations, x::Num) = 1

"""
Whether the parameter `p` is complex: declared `::Number`, which SecondQuantizedAlgebra
recommends for a complex amplitude and which Symbolics leaves unwrapped, or `::Complex`,
which declares its real and imaginary parts. A real parameter in a vector with complex ones is promoted to a complex one with a
vanishing imaginary part.
"""
function is_complex(p::Union{Num,SymbolicUtils.BasicSymbolic})
    return !(SymbolicUtils.symtype(Symbolics.unwrap(p)) <: Real)
end
is_complex(p::Complex{Num}) = !iszero(imag(p))

"""
The real parameters among `parameters`, with each complex parameter `η` split into the real
parameters `ηᵣ` and `ηᵢ`, and the rules `real(η) => ηᵣ` and `imag(η) => ηᵢ`. A vector that
mixes real and complex parameters promotes the real ones to complex; they stay real.
"""
function real_parameters(parameters)
    reals = Num[]
    parts = Dict{Num,Num}()
    for p in parameters
        if !is_complex(p)
            push!(reals, real(p))
            continue
        end
        name = nameof(only(SymbolicUtils.arguments(Symbolics.unwrap(real(p)))))
        r, i = Symbolics.variable(Symbol(name, "ᵣ")), Symbolics.variable(Symbol(name, "ᵢ"))
        push!(reals, r, i)
        parts[real(p)] = r
        parts[imag(p)] = i
    end
    return reals, parts
end

"""
The parameter values `pairs` for the real parameters with the rules `parts` of
[`real_parameters`](@ref): a complex parameter `η => z` gives `ηᵣ => real(z)` and
`ηᵢ => imag(z)`, and `real(η)` and `imag(η)` stand for `ηᵣ` and `ηᵢ`. A swept complex
parameter would give a grid, so a sweep takes its real or imaginary part.
"""
function real_parameter_values(pairs, parts; swept::Bool)
    values = OrderedDict{Num,Any}()
    for (k, v) in pairs
        if is_complex(k)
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

# a single sweep
function real_parameter_values(pair::Pair, parts; swept::Bool)
    return real_parameter_values((pair,), parts; swept)
end

function HarmonicSteadyState.HomotopyContinuationProblem(
    MFeqs::MeanfieldEquations, parameters, swept, fixed; frequencies=Dict()
)
    _, parts = real_parameters(parameters)
    # through the harmonic equations, so the problem retains the quadratures of the averages
    return HarmonicSteadyState.HomotopyContinuationProblem(
        QuestBase.HarmonicEquation(MFeqs, parameters; frequencies),
        real_parameter_values(swept, parts; swept=true),
        real_parameter_values(fixed, parts; swept=false),
    )
end

"""
    HarmonicEquation(eqs::MeanfieldEquations, parameters; frequencies=Dict())

The mean-field equations `eqs` as harmonic equations in the real and imaginary parts of the
averages, ``\\langle a \\rangle = a_r + i a_i``, with `d(aᵣ) ~ …` as in the harmonic
equations of a `DifferentialEquation`. A complex average is a `RealPart` and `ImaginaryPart`
pair, and a real average, such as ``\\langle a^\\dagger a \\rangle``, a zero harmonic. The
averages are written in the frame of `eqs`, whose frequency is unknown unless given by
`frequencies`, a dictionary from operators to the frequency of their frame, e.g.
`Dict(a => ω_d)` for a mode `a` driven at `ω_d`. Each average rotates at the sum of the
frequencies of its operators, with a minus sign for adjoints, which may vanish, as for
``\\langle a^\\dagger b \\rangle`` of two modes in the same frame. A complex average whose
frequencies are not all given has an unknown frame, so its response has no lab frame.
A complex parameter `η` becomes the real parameters `ηᵣ` and `ηᵢ` of the harmonic equations;
`HomotopyContinuationProblem` takes `η => z` among the fixed parameters and sweeps
`real(η)` or `imag(η)`.

Each average ``\\langle O \\rangle`` is probed by the perturbation of the Hamiltonian that
couples to it, ``i(\\xi O^\\dagger - \\xi^* O)`` if it is complex and ``-f O`` if it is
real. For a mode ``c``, this is the input of input-output theory,
``\\dot c = \\dots + \\xi``, which also drives the higher moments of ``c``.
"""
function QuestBase.HarmonicEquation(
    MFeqs::MeanfieldEquations, parameters; frequencies=Dict()
)
    parameters, rules = real_parameters(parameters)
    eqs_real, vars, ops, averages = compute_real_equations(MFeqs, rules)
    check_frequencies(frequencies, ops, parameters)
    @assert length(eqs_real) == length(vars) "After conversion to real equations, the number of equations and variables are not the same. Please report an issue with a minimal working example."

    eqs_jac, vars_jac = QuestBase.remove_brackets(eqs_real, vars)
    jac = HarmonicSteadyState.get_Jacobian(eqs_jac, vars_jac)

    # the variables come in the order of the averages, the real part before the imaginary
    hvars = QuestBase.HarmonicVariable[]
    for (op_index, name, is_real) in averages
        natural = QuestBase.declare_variable(name, MFeqs.iv)
        parts = is_real ? (vars[length(hvars) + 1],) : vars[length(hvars) .+ (1:2)]
        kinds = if is_real
            (QuestBase.ZeroHarmonic,)
        else
            (QuestBase.RealPart, QuestBase.ImaginaryPart)
        end
        # an unknown frame frequency is a symbol of its own, never a parameter
        ω = if is_real
            Num(0)
        elseif has_frame(ops[op_index], frequencies)
            frame_frequency(ops[op_index], frequencies)
        else
            Symbolics.variable(Symbol(:ω_frame_, name))
        end
        foreach(parts, kinds) do var, kind
            return push!(hvars, QuestBase.HarmonicVariable(Num(var), "", kind, ω, natural))
        end
    end

    equations_lhs = map(enumerate(vars)) do (idx, var)
        dvar = QuestBase.d(var, MFeqs.iv)
        return dvar ~ eqs_real[idx] # derivatives on the left, as in HarmonicBalance
    end

    probe = input_probe(MFeqs, averages, ops, eqs_real, vars, parameters, rules)
    # retain `MFeqs` as the source system, such that downstream code can tell the harmonic
    # equations did not come from a second order `DifferentialEquation` in the lab frame
    # the probe of an average enters its equations, not the ansatz
    ansatz = QuestBase.harmonic_ansatz(hvars)
    ansatz_probe = QuestBase.unprobed_ansatz(ansatz, length(hvars))
    return QuestBase.HarmonicEquation(
        equations_lhs, hvars, parameters, jac, probe, ansatz, ansatz_probe, MFeqs
    )
end

"""
The `probe` of the real mean-field equations `eqs_real` of `MFeqs` in the variables `vars`,
with `averages` and `ops` as returned by [`compute_real_equations`](@ref). Each average
``\\langle O \\rangle`` is probed by the perturbation of the Hamiltonian that couples to it:
``i(\\xi O^\\dagger - \\xi^* O)`` for a complex average, which drives it as
``d\\langle O \\rangle/dt = \\dots + \\xi \\langle [O, O^\\dagger] \\rangle``, and ``-f O``
for a real one. For a mode ``c`` the former is the input of input-output theory,
``\\dot c = \\dots + \\xi``. The perturbation drives the other averages too, such as the
higher moments ``d\\langle c c \\rangle/dt = \\dots + 2\\xi \\langle c \\rangle``.
"""
function input_probe(MFeqs, averages, ops, eqs_real, vars, parameters, parts)
    H = MFeqs.hamiltonian
    # the probes of the averages, in the order of their variables
    probes = Num[]
    for (op_index, name, is_real) in averages
        O = ops[op_index]
        if is_real
            f = Symbolics.variable(Symbol(:f_probe_, name))
            H += -f * O
            push!(probes, f)
        else
            ξᵣ = Symbolics.variable(Symbol(:ξ_probe_, name, :_r))
            ξᵢ = Symbolics.variable(Symbol(:ξ_probe_, name, :_i))
            H += im * ((ξᵣ + im * ξᵢ) * O' - (ξᵣ - im * ξᵢ) * O)
            push!(probes, ξᵣ, ξᵢ)
        end
    end

    probed = meanfield(
        MFeqs.operators,
        H,
        MFeqs.jumps;
        Jdagger=MFeqs.jumps_dagger,
        rates=MFeqs.rates,
        order=MFeqs.order,
        iv=MFeqs.iv,
    )
    probed_real = first(compute_real_equations(probed, parts))
    unprobed = Dict(p => 0 for p in probes)
    reproduced = map(probed_real, eqs_real) do probed_eq, eq
        return iszero(expand(QuestBase.substitute_all(probed_eq, unprobed) - eq))
    end
    all(reproduced) || error(
        "The mean-field equations, derived again with a probe on each average, differ \
        from the given ones, so the probe cannot be added to them. Please report an issue \
        with a minimal working example.",
    )
    coupling = Num[Symbolics.derivative(eq, p) for eq in probed_real, p in probes]
    outside = filter(Symbolics.get_variables(coupling)) do v
        if isnothing(parameters)
            return SymbolicUtils.iscall(v) && !any(x -> isequal(x, v), vars)
        end
        return !any(x -> isequal(x, v), [vars; parameters])
    end
    isempty(outside) ||
        error("The probe of an average drives averages outside the mean-field equations: \
        $(join(outside, ", ")). Complete the equations with them.")
    return coupling
end

"""
Throw an error unless each key of `frequencies` is an operator of `ops`, given once, with a
frequency in terms of `parameters`.
"""
function check_frequencies(frequencies, ops, parameters)
    operators = unique(reduce(vcat, factors.(ops)))
    for (o, ω) in frequencies
        any(f -> isequal(f, o), operators) ||
            error("$o in `frequencies` is not an operator of the mean-field equations.")
        any(k -> isequal(k, o'), keys(frequencies)) &&
            error("Both $o and its adjoint are in `frequencies`; give the frequency once.")
        unknown = filter(
            v -> !any(p -> isequal(p, v), parameters), Symbolics.get_variables(ω)
        )
        isempty(unknown) || error(
            "The frequency $ω of $o depends on $(join(unknown, ", ")), which is not among \
            the parameters.",
        )
    end
    return nothing
end

"Whether `frequencies` gives the frame frequency of every operator of the monomial `op`."
function has_frame(op, frequencies)
    return all(factors(op)) do factor
        return any(o -> isequal(o, factor) || isequal(o, factor'), keys(frequencies))
    end
end

"""
The frequency at which the average of the monomial `op` rotates in the lab frame: the sum of
the frame frequencies in `frequencies` of its operators, with a minus sign for adjoints.
"""
function frame_frequency(op, frequencies)
    return sum(factors(op); init=Num(0)) do factor
        return sum(frequencies; init=Num(0)) do (o, ω)
            return if isequal(o, factor)
                ω
            elseif isequal(o, factor')
                -ω
            else
                Num(0)
            end
        end
    end
end

"The operators of the monomial `op`."
factors(op::QAdd) = first(only(op)).ops
factors(op) = [op]

"The natural variable of `res` for the average of the operator `op`."
function natural_variable(res::Result, op::QField)
    name = natural_variable_name(op)
    eom = source_harmonic_equation(res)
    for hv in eom.variables
        vname = QuestBase.var_name(hv.natural_variable)
        if vname == name || vname == name * "ᵣ"
            return hv.natural_variable
        end
    end
    adjoint = natural_variable_name(op')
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
"The name of the natural variable of the average of `op`."
function natural_variable_name(op)
    return replace(
        string(average(op)),
        "⟨" => "",
        "⟩" => "",
        "*" => "",
        "′" => "⁺",
        "'" => "⁺",
        " " => "",
    )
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
