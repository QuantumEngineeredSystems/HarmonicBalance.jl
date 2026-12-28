"""
$(TYPEDEF)

The frame in which [`get_susceptibility`](@ref) and [`get_noise_spectrum`](@ref) evaluate
the response to a probe at frequency ``\\Omega``, see [`HarmonicFrame`](@ref) and
[`LabFrame`](@ref).
"""
abstract type ResponseFrame end

"""
$(TYPEDEF)

The frame of the harmonic equations: a probe at ``\\Omega`` is detuned by ``\\Omega`` from
the harmonic of the probed variable. For mean-field equations, this is the frame the
equations are written in. Only defined for a single harmonic, see [`Harmonic`](@ref).
"""
struct HarmonicFrame <: ResponseFrame end

"""
$(TYPEDEF)

The frame of the natural equations: a probe at ``\\Omega`` is detuned by
``\\Omega - \\omega_k`` from the harmonic ``\\omega_k`` of the probed variable closest to
it, which carries the response there. A real variable ``\\mathrm{Re}[z e^{-i\\omega t}]``
has a harmonic at ``-\\omega`` too, carried by ``z^*``, so that its response obeys
``\\chi(-\\Omega) = \\chi(\\Omega)^*``. A complex variable, such as ``\\langle a \\rangle``
of mean-field equations, has only ``+\\omega``. The harmonic equations hold close to their
harmonics only, so the response is accurate only for probes detuned from the closest
harmonic by much less than the harmonic itself. The equations of each harmonic carry the
whole response of a linear system, so the responses of different harmonics are not added up.
Requires the frequency of every harmonic. Mean-field equations have it only when their frame
frequencies are given, as `HarmonicEquation(eqs, parameters; frequencies)`.
"""
struct LabFrame <: ResponseFrame end

"""
$(TYPEDEF)

Selects the harmonic `ω` of the natural variable `variable`, e.g. `Harmonic(x, 3ω)`. A bare
natural variable `x` stands for all its harmonics.

# Fields
$(TYPEDFIELDS)
"""
struct Harmonic
    "The natural variable."
    variable::Num
    "The frequency of the selected harmonic, as in the harmonic ansatz."
    ω::Num
end

"""
$(TYPEDSIGNATURES)

The response ``\\chi(\\Omega)`` of the variable `var` to a probe at frequency ``\\Omega`` on
its equation, for each steady state in the class `class` on `branch` of `res`. The probe is
an infinitesimal force ``\\xi`` on the right-hand side of the natural equation of `var`;
unlike a drive, it leaves the steady state unchanged. The harmonic equations, linearised
around the steady state, respond to it with the slow-time derivatives that decide stability,
so the response is exact for harmonic equations of any order, for Krylov-Bogoliubov
equations and for mean-field equations alike. For mean-field equations,
``\\dot a = \\dots + \\xi``, the probe is the input ``\\xi`` of input-output theory. The
response is read out from the harmonics of the natural variable, which for
Krylov-Bogoliubov equations beyond first order differ from the averaged variables.

Time dependences go as ``e^{-i\\Omega t}``. A quadrature pair ``(u, v)`` of harmonic
``\\omega`` describes the complex amplitude ``z = u + i v`` of
``\\mathrm{Re}[z e^{-i\\omega t}]``, and of ``\\langle a \\rangle = a_r + i a_i`` for
mean-field equations. A probe detuned by ``\\delta`` drives it as
``\\chi(\\delta) = z / \\xi_z``, and a zero harmonic ``u`` as
``\\chi(\\delta) = u / \\xi_u``. The detuning ``\\delta`` is set by `frame`, see
[`ResponseFrame`](@ref).

# Arguments
- `res`: the [`Result`](@ref HarmonicSteadyState.Result) to evaluate.
- `var`: a natural variable, with all its harmonics, or one [`Harmonic`](@ref) of it. For
  mean-field equations, the operator whose average is probed, such as `a`.
- `branch`: a branch index, or an array with the branch at each point of the sweep, as
  returned by `follow_branch`.
- `frame`: [`LabFrame`](@ref) or [`HarmonicFrame`](@ref).

# Keyword arguments
- `Ω_range`: the probe frequencies.
- `class="stable"`: the class of steady states to evaluate; other points are `NaN`.

# Returns
A complex array of size `(length(Ω_range), size(res)...)`.

# Example
Transmission past a cavity mode `a` coupled at rate `κ_ext`, in dB:
```julia
χ = get_susceptibility(result, a, 1, HarmonicFrame(); Ω_range)
S21 = 20 .* log10.(abs.(1 .- κ_ext / 2 .* χ))
```
"""
function get_susceptibility(
    res::Result{D,S,P},
    var::Union{Num,Harmonic},
    branch::Union{Integer,AbstractArray{<:Integer}},
    frame::ResponseFrame;
    Ω_range,
    class::String="stable",
) where {D,S,P}
    resp = Response(res, var, frame)
    χ = fill(complex(P(NaN)), length(Ω_range), size(res.solutions)...)
    for i in selected_points(res, branch, class)
        A, ks = amplitudes(resp, res, branch, i, Ω_range)
        χ[:, i] = [A[j, resp.direct[ks[j]]] for j in eachindex(ks)]
    end
    return χ
end

"""
$(TYPEDSIGNATURES)

The power spectral density of the variable `var` when white noise acts on its equation, for
each steady state in the class `class` on `branch` of `res`. The harmonic that carries
``\\Omega`` receives the noise at ``\\Omega``, and the steady state converts to ``\\Omega``
the noise at every frequency that drives a harmonic of `var`:
``\\Omega - \\omega_k \\pm \\omega_l`` through the harmonic ``\\omega_l`` and its mirror
frequency. These come from different frequencies, so they add up incoherently. Noise on the
complex amplitude of mean-field equations is circular, as the input noise of input-output
theory.

Arguments and keyword arguments are those of [`get_susceptibility`](@ref).

# Returns
A real array of size `(length(Ω_range), size(res)...)`, `NaN` outside `class`.
"""
function get_noise_spectrum(
    res::Result{D,S,P},
    var::Union{Num,Harmonic},
    branch::Union{Integer,AbstractArray{<:Integer}},
    frame::ResponseFrame;
    Ω_range,
    class::String="stable",
) where {D,S,P}
    resp = Response(res, var, frame)
    psd = fill(P(NaN), length(Ω_range), size(res.solutions)...)
    for i in selected_points(res, branch, class)
        A, _ = amplitudes(resp, res, branch, i, Ω_range)
        psd[:, i] = sum(abs2, A; dims=2)
    end
    return psd
end

"""
$(TYPEDEF)

The linear response of a variable: the harmonics through which it is read out, and the input
channels through which a probe on its equation enters the harmonic equations.

# Fields
$(TYPEDFIELDS)
"""
struct Response{R,P,T,J}
    """
    The readout of each output harmonic (rows) from the harmonic variables, and from the
    probe along the ansatz term of each harmonic variable that enters the ansatz directly, as
    their real and imaginary parts compiled as functions of the steady state.
    """
    readout::R
    """
    The `probe` of the harmonic equations, compiled as a function of the steady state, and
    the probe of each input channel (columns) along the ansatz terms.
    """
    probe::P
    "The input channel of each output harmonic that is driven at its own frequency."
    direct::Vector{Int}
    """
    The output harmonic that carries each probe frequency, and the detuning from it, as a
    function of the steady state and the probe frequencies.
    """
    detunings::T
    "The derivatives `[J₀ J₁ … Jₚ]` side by side, compiled as a function of the steady state."
    derivatives::J
end

function Response(res::Result, var, frame::ResponseFrame)
    hvs = var_harmonics(res)
    eom = HarmonicSteadyState._harmonic_equation(res, "compute a linear response")
    # the probe may depend on the steady state, whose variables compile without brackets
    brackets = Dict(hv.symbol => remove_brackets(hv.symbol) for hv in eom.variables)
    coupling = Num[QuestBase.substitute_all(f, brackets) for f in eom.probe]
    inputs = harmonics_of(hvs, natural_variable(hvs, var))
    selected = selected_harmonics(eom, inputs, var)
    frame isa HarmonicFrame &&
        length(selected) > 1 &&
        error(
            "$var has several harmonics, so it has no single harmonic frame. Select one with \
        `Harmonic($var, ω)`.",
        )
    # a harmonic is read out from `z` at `+ω`, and from `z*` at `-ω` if the variable is real
    outputs = [(h, s) for h in selected for s in output_signs(frame, hvs, h)]

    # a harmonic `A cos(ωt) + B sin(ωt)` of the ansatz is read out from `A + iB` at `+ω`, and
    # from `A - iB` at `-ω`, linearised in the harmonic variables
    n = length(hvs)
    x = natural_variable(hvs, var)
    series, feedthrough = eom.ansatz[x], eom.ansatz_probe[x]
    symbols = Num[hv.symbol for hv in hvs]
    real_part = zeros(Num, length(outputs), 2n)
    imaginary_part = zeros(Num, length(outputs), 2n)
    for (k, (h, s)) in enumerate(outputs)
        ω = frame_frequency(hvs, h)
        own = findall(c -> isequal(Symbolics.expand(c.frequency - ω), 0), series)
        A = sum(i -> series[i].cosine, own; init=Num(0))
        B = sum(i -> series[i].sine, own; init=Num(0))
        for j in 1:n
            ∂A = Symbolics.derivative(A, symbols[j])
            ∂B = Symbolics.derivative(B, symbols[j])
            ∂A_f = sum(i -> feedthrough[i, j].cosine, own; init=Num(0))
            ∂B_f = sum(i -> feedthrough[i, j].sine, own; init=Num(0))
            real_part[k, j], real_part[k, n + j] = (s == 0 ? (∂A, ∂A_f) : (∂A, ∂A_f) ./ 2)
            imaginary_part[k, j], imaginary_part[k, n + j] = s .* (∂B, ∂B_f) ./ 2
        end
    end
    readout = map((real_part, imaginary_part)) do M
        return compiled(res, Num[QuestBase.substitute_all(x, brackets) for x in M])
    end
    # a pair is probed through its amplitude u + iv from `+ω`, and through u - iv from `-ω`:
    # along its ansatz terms by `1` and `∓i`, which the probe maps onto the equations
    channels = [(h, s) for h in inputs for s in (length(h) == 2 ? (1, -1) : (0,))]
    weights = zeros(ComplexF64, n, length(channels))
    for (c, (h, s)) in enumerate(channels)
        if s == 0
            weights[only(h), c] = 1
        else
            weights[h[1], c], weights[h[2], c] = 1, -s * im
        end
    end
    probe = compiled(res, coupling), weights
    direct = [findfirst(==(k), channels) for k in outputs]

    detunings = frame_detunings(frame, res, eom, outputs, var)
    return Response(readout, probe, direct, detunings, derivative_matrices(res))
end

"""
$(TYPEDSIGNATURES)

The output harmonic among `outputs` that carries each probe frequency, and the detuning from
it, in `frame`, as a function of the steady state `vals` and the probe frequencies `Ω_range`.
"""
function frame_detunings(::HarmonicFrame, res, eom, outputs, var)
    return (vals, Ω_range) -> (collect(Ω_range), fill(1, length(Ω_range)))
end
function frame_detunings(::LabFrame, res, eom, outputs, var)
    hvs = eom.variables
    all(k -> known_frequency(eom, first(k)), outputs) || error(
        "The frame frequency of $(remove_brackets(natural_variable(hvs, var))) is unknown, so \
        its response has no lab frame. Give it to the harmonic equations, as \
        `HarmonicEquation(eqs, parameters; frequencies)`, or use `HarmonicFrame()`.",
    )
    frequencies = Num[s * frame_frequency(hvs, h) for (h, s) in outputs]
    harmonics = compiled(res, reshape(frequencies, :, 1))
    return function (vals, Ω_range)
        ωs = real.(vec(harmonics(vals)))
        ks = [argmin(abs.(Ω .- ωs)) for Ω in Ω_range]
        return collect(Ω_range) .- ωs[ks], ks
    end
end

"""
$(TYPEDSIGNATURES)

The complex amplitudes by which each input channel (columns) reaches the output harmonic that
carries each probe frequency in `Ω_range` (rows), and that harmonic, at the steady state at
index `i` on `branch` of `res`.
"""
function amplitudes(resp::Response, res::Result, branch, i, Ω_range)
    b = branch isa Integer ? branch : branch[i]
    vals = get_variable_solutions(res; branch=b, index=i)
    J = resp.derivatives(vals)
    coupling, weights = resp.probe
    probe = coupling(vals) * weights
    δs, ks = resp.detunings(vals, Ω_range)
    readout = first(resp.readout)(vals) + im * last(resp.readout)(vals)
    n = size(probe, 1)
    blocks = [view(J, :, (k * n + 1):((k + 1) * n)) for k in 0:(size(J, 2) ÷ n - 1)]
    # the response of the harmonic variables, and the probe that enters the ansatz directly
    feedthrough = view(readout, :, (n + 1):(2n)) * weights
    A = zeros(ComplexF64, length(Ω_range), size(probe, 2))
    M = zeros(ComplexF64, n, n)
    response = zeros(ComplexF64, size(probe))
    for j in eachindex(δs)
        δ = δs[j]
        # a perturbation `e^{-iδT}` turns the `k`-th slow-time derivative into `(-iδ)ᵏ`
        M .= blocks[1]
        for k in 2:length(blocks)
            M .+= (-im * δ)^(k - 1) .* blocks[k]
        end
        ldiv!(response, lu!(M), probe)
        A[j, :] =
            transpose(response) * view(readout, ks[j], 1:n) + view(feedthrough, ks[j], :)
    end
    return A, ks
end

"The indices of the points of `res` in `class` on `branch`."
function selected_points(res::Result, branch, class::String)
    haskey(res.classes, class) || error(
        "There is no class \"$class\". The classes are $(join(keys(res.classes), ", ")).",
    )
    branch isa AbstractArray &&
        size(branch) != size(res.solutions) &&
        error("The branches have size $(size(branch)), but the sweep has size \
            $(size(res.solutions)).")
    points = filter(CartesianIndices(res.solutions)) do i
        b = branch isa Integer ? branch : branch[i]
        slot = HarmonicSteadyState._branch_slot(res.solutions[i], b)
        return slot != 0 && res.classes[class][i][slot]
    end
    isempty(points) && error("No point of the branch is in the class \"$class\".")
    return points
end

"The harmonic variables of `res`, in the order of its variables."
function var_harmonics(res::Result)
    eom = HarmonicSteadyState._harmonic_equation(res, "compute a linear response")
    any(hv -> hv.kind == LimitCycleFrequency, eom.variables) &&
        error("The linear response of a limit cycle is not implemented.")
    n = length(eom.variables)
    size(eom.probe, 2) == n && all(M -> size(M, 2) == n, values(eom.ansatz_probe)) || error(
        "The harmonic equations do not record how a probe on the natural equations enters \
        them. Derive them with `get_harmonic_equations` or `get_krylov_equations`.",
    )
    return eom.variables
end

"The natural variable among those of `hvs` that `var` stands for."
function natural_variable(hvs::Vector{HarmonicVariable}, var::Num)
    name = remove_brackets(var)
    i = findfirst(hv -> isequal(remove_brackets(hv.natural_variable), name), hvs)
    isnothing(i) || return hvs[i].natural_variable
    j = findfirst(hv -> isequal(remove_brackets(hv.symbol), name), hvs)
    isnothing(j) || error(
        "$var is a harmonic variable of $(remove_brackets(hvs[j].natural_variable)). Pass \
        $(remove_brackets(hvs[j].natural_variable)), or select one of its harmonics with \
        `Harmonic`.",
    )
    naturals = unique(string.(remove_brackets.(getfield.(hvs, :natural_variable))))
    return error("$var is not a natural variable of the system: $(join(naturals, ", ")).")
end
function natural_variable(hvs::Vector{HarmonicVariable}, h::Harmonic)
    return natural_variable(hvs, h.variable)
end

"""
$(TYPEDSIGNATURES)

The harmonics of the natural variable `x`: the indices in `hvs` of the two quadratures of
each pair, or of a zero harmonic.
"""
function harmonics_of(hvs::Vector{HarmonicVariable}, x::Num)
    own = findall(hv -> isequal(hv.natural_variable, x), hvs)
    harmonics = Vector{Int}[]
    for i in own
        kind = hvs[i].kind
        if kind == ZeroHarmonic
            push!(harmonics, [i])
        elseif kind in (CosineQuadrature, RealPart)
            partner = filter(own) do j
                return partner_of(hvs[i], hvs[j])
            end
            length(partner) == 1 || error("No single partner of $(hvs[i].symbol).")
            push!(harmonics, [i, only(partner)])
        elseif !(kind in (SineQuadrature, ImaginaryPart))
            error("$x has a harmonic variable of kind $kind.")
        end
    end
    sum(length, harmonics) == length(own) ||
        error("A quadrature of $x has no partner quadrature.")
    return harmonics
end

"Whether `b` is the second quadrature of the pair whose first quadrature is `a`."
function partner_of(a::HarmonicVariable, b::HarmonicVariable)
    a.kind == RealPart && return b.kind == ImaginaryPart
    return b.kind == SineQuadrature && isequal(a.ω, b.ω)
end

"""
The signs of the frequencies at which the harmonic `h` is read out in `frame`: ``+\\omega``,
and ``-\\omega`` for a harmonic of a real variable in the lab frame, or `0` for a zero
harmonic.
"""
function output_signs(::HarmonicFrame, hvs, h)
    return length(h) == 1 ? (0,) : (1,)
end
function output_signs(::LabFrame, hvs, h)
    length(h) == 1 && return (0,)
    return hvs[first(h)].kind == RealPart ? (1,) : (1, -1)
end

"Whether the frequency of the harmonic `h` of `eom` is given by its parameters."
function known_frequency(eom, h::Vector{Int})
    ω = frame_frequency(eom.variables, h)
    return all(v -> any(p -> isequal(p, v), eom.parameters), Symbolics.get_variables(ω))
end

"The harmonics among `inputs` that `var` selects."
selected_harmonics(eom, inputs, ::Num) = inputs
function selected_harmonics(eom, inputs, h::Harmonic)
    hvs = eom.variables
    known = filter(k -> known_frequency(eom, k), inputs)
    selected = filter(k -> isequal(frame_frequency(hvs, k), h.ω), known)
    isempty(selected) && error(
        "$(h.variable) has no harmonic $(h.ω) of known frequency. Its harmonics are at \
        $(join(string.(frame_frequency.(Ref(hvs), known)), ", "))."
    )
    return selected
end

"The frequency of the harmonic `h`."
function frame_frequency(hvs::Vector{HarmonicVariable}, h::Vector{Int})
    return hvs[first(h)].ω
end

"""
$(TYPEDSIGNATURES)

The derivatives ``[J_0 \\; J_1 \\; \\cdots \\; J_p]`` of the harmonic equations of `res` by the
harmonic variables and their slow-time derivatives up to the highest order ``p`` they keep,
side by side and compiled as a function of
`[variables..., swept parameters...]`. A polynomial stability spectrum already holds them.
"""
derivative_matrices(res::Result) = derivative_matrices(res, res.spectrum)
derivative_matrices(res::Result, s::HarmonicSteadyState.PolynomialSpectrum) = s.coefficients
function derivative_matrices(res::Result, ::HarmonicSteadyState.FirstOrderSpectrum)
    eom = HarmonicSteadyState._harmonic_equation(res, "compute a linear response")
    p = HarmonicSteadyState.slow_order(eom)
    p > 0 || throw(
        ArgumentError(
            "The harmonic equations keep no slow-time derivative, so they have no linear response.",
        ),
    )
    return compiled(
        res, reduce(hcat, [HarmonicSteadyState._get_J_matrix(eom; order) for order in 0:p])
    )
end

"`M` compiled as a function of `[variables..., swept parameters...]` of `res`."
function compiled(res::Result, M::Matrix{Num})
    return HarmonicSteadyState._compile_matrix_wrapped(
        M, HarmonicSteadyState._free_symbols(res); rules=res.fixed_parameters
    )
end

# a complex variable `a(t)::Complex` responds as its natural variable `a(t)`
for f in (:get_susceptibility, :get_noise_spectrum)
    @eval function $f(res::Result, a::Complex{Num}, branch, frame::ResponseFrame; kwargs...)
        return $f(res, QuestBase.natural_variable(a), branch, frame; kwargs...)
    end
end
