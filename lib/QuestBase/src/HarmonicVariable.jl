"""
Role of a [`HarmonicVariable`](@ref) in the ansatz of its natural variable.

- `CosineQuadrature`: the variable ``u`` multiplying ``\\cos\\omega t`` in a real natural
  variable.
- `SineQuadrature`: the variable ``v`` multiplying ``\\sin\\omega t`` in a real natural
  variable.
- `ZeroHarmonic`: the constant part ``a``.
- `LimitCycleFrequency`: the limit-cycle frequency that replaces a gauge-fixed quadrature.
- `RealPart`: the real part ``a_r`` of the complex amplitude ``a = a_r + i a_i`` of a
  complex natural variable ``a e^{-i\\omega t}``, such as ``\\langle a \\rangle`` of
  mean-field equations in the frame ``\\omega``. When the frame frequency is unknown,
  ``\\omega`` is a symbol for it that is not a parameter.
- `ImaginaryPart`: the imaginary part ``a_i`` of such a complex amplitude.
- `Unassigned`: a bare symbol outside any harmonic ansatz.
"""
@enum HarmonicKind begin
    CosineQuadrature
    SineQuadrature
    ZeroHarmonic
    LimitCycleFrequency
    RealPart
    ImaginaryPart
    Unassigned
end

"""
$(TYPEDSIGNATURES)

Short label of `kind` used in variable names: `u`, `v`, `a`, `Hopf`, `Re`, `Im` or the empty
string.
"""
function kind_label(kind::HarmonicKind)
    kind == CosineQuadrature && return "u"
    kind == SineQuadrature && return "v"
    kind == ZeroHarmonic && return "a"
    kind == LimitCycleFrequency && return "Hopf"
    kind == RealPart && return "Re"
    kind == ImaginaryPart && return "Im"
    return ""
end

"""
$(TYPEDSIGNATURES)

Whether a variable of `kind` carries the in-phase part of its harmonic: the cosine
quadrature ``u`` of ``u \\cos\\omega t + v \\sin\\omega t``, or the real part ``a_r`` of the
complex amplitude of ``(a_r + i a_i) e^{-i\\omega t}``. Fixing it to zero fixes the phase of
the harmonic.
"""
is_in_phase(kind::HarmonicKind) = kind == CosineQuadrature || kind == RealPart

"""
$(TYPEDEF)

Holds a variable stored under `symbol` describing the harmonic `ω` of `natural_variable`.

# Fields
$(TYPEDFIELDS)
"""
mutable struct HarmonicVariable
    """Symbol of the variable in the HarmonicBalance namespace."""
    symbol::Num
    """Human-readable labels of the variable, used for plotting."""
    name::String
    """Role of the variable in the ansatz."""
    kind::HarmonicKind
    """
    The harmonic being described. For `RealPart` and `ImaginaryPart`, the frame frequency,
    a symbol that is not a parameter when it is unknown.
    """
    ω::Num
    """The natural variable whose harmonic is being described."""
    natural_variable::Num
end

function HarmonicVariable(symbol::Num)
    return HarmonicVariable(symbol, "", Unassigned, Num(1), Num(0))
end

function Base.copy(hv::HarmonicVariable)
    return HarmonicVariable(hv.symbol, hv.name, hv.kind, hv.ω, hv.natural_variable)
end

function Base.show(io::IO, hv::HarmonicVariable)
    if hv.kind == Unassigned
        s = "Harmonic variable " * string.(hv.symbol)
    elseif hv.kind in (RealPart, ImaginaryPart)
        s =
            "Harmonic variable " *
            string.(hv.symbol) *
            " for the complex amplitude of " *
            string(hv.natural_variable) *
            " in the frame " *
            string(hv.ω)
    else
        s =
            "Harmonic variable " *
            string.(hv.symbol) *
            " for harmonic " *
            string(hv.ω) *
            " of " *
            string(hv.natural_variable)
    end
    return println(io, s)
end

"""Gives the relation between `var` and the underlying natural variable."""
function show_ansatz(var::HarmonicVariable)
    if var.kind == ImaginaryPart
        t = only(arguments(unwrap(var.natural_variable)))
        return "i " * string(var.symbol) * "*exp(-i" * string(var.ω) * string(t) * ")"
    end
    var.kind in (CosineQuadrature, SineQuadrature) || return string(var.symbol)
    t = arguments(unwrap(var.natural_variable))
    t = length(t) == 1 ? string(t[1]) : error("more than 1 independent variable")
    trig = var.kind == CosineQuadrature ? "cos" : "sin"
    return string(var.symbol) * "*" * trig * "(" * string(var.ω) * t * ")"
end

"The conjugate or quadrature partner kind of `kind`, or `Unassigned` if unpaired."
function partner_kind(kind::HarmonicKind)
    kind == CosineQuadrature && return SineQuadrature
    kind == SineQuadrature && return CosineQuadrature
    kind == RealPart && return ImaginaryPart
    kind == ImaginaryPart && return RealPart
    return Unassigned
end

"""
$(TYPEDSIGNATURES)

The index in `variables` of the quadrature or complex-amplitude partner of `hv`
(`CosineQuadrature` <-> `SineQuadrature`, `RealPart` <-> `ImaginaryPart`) sharing the same
natural variable and frequency, or `0` if `hv` has no partner in `variables`.
"""
function harmonic_partner(variables::Vector{HarmonicVariable}, hv::HarmonicVariable)::Int
    target = partner_kind(hv.kind)
    target == Unassigned && return 0
    for i in eachindex(variables)
        candidate = @inbounds variables[i]
        if candidate.kind == target &&
            isequal(candidate.natural_variable, hv.natural_variable) &&
            isequal(candidate.ω, hv.ω)
            return i
        end
    end
    return 0
end

"""
$(TYPEDSIGNATURES)

The index in `variables` of the imaginary part of the complex amplitude whose real part is
`real`: the `ImaginaryPart` of the same natural variable and frequency.
"""
function imaginary_partner(variables::Vector{HarmonicVariable}, real::HarmonicVariable)
    i = real.kind == RealPart ? harmonic_partner(variables, real) : 0
    iszero(i) && throw(ArgumentError("The real part $(real.name) has no imaginary part."))
    return i
end

"The term `(u + i v) e^{-iωt}` of the complex amplitude `u + i v` of a complex variable."
function show_ansatz(u::HarmonicVariable, v::HarmonicVariable)
    t = only(arguments(unwrap(u.natural_variable)))
    amplitude = "(" * string(u.symbol) * " + i " * string(v.symbol) * ")"
    isequal(u.ω, 0) && return amplitude
    return amplitude * "*exp(-i" * string(u.ω) * string(t) * ")"
end

"""
$(TYPEDSIGNATURES)

Return the harmonic ansatz contribution of `new_var` with frequency `ω`, time `t`, and kind
`kind` (`CosineQuadrature`, `SineQuadrature`, or `ZeroHarmonic`).
"""
function coordinate_transform(new_var::Num, ω::Num, t::Num, kind::HarmonicKind)
    kind == CosineQuadrature && return new_var * cos(ω * t)
    kind == SineQuadrature && return new_var * sin(ω * t)
    kind == ZeroHarmonic && return new_var
    return throw(
        ArgumentError("no coordinate transform for a harmonic variable of kind $kind")
    )
end

"""
$(TYPEDSIGNATURES)

Creates a new harmonic variable and its corresponding transformation rule.
This function takes a natural variable (`nat_var`), a harmonic frequency (`ω`),
an independent variable (`t`), and a [`HarmonicKind`](@ref) (`kind`), and creates a new harmonic variable with
the specified `new_symbol`. It returns a tuple containing the transformation rule and
the new harmonic variable.
"""
function create_harmonic_variable(
    nat_var::Num, ω::Num, t::Num, kind::HarmonicKind; new_symbol::String
)::Tuple{Num,HarmonicVariable}
    new_var = declare_variable(new_symbol, t)
    name =
        kind_label(kind) *
        "_{" *
        var_name(nat_var) *
        "," *
        Base.replace(string(ω), "*" => "") *
        "}"
    rule = coordinate_transform(new_var, ω, t, kind)
    hvar = HarmonicVariable(new_var, name, kind, ω, nat_var)
    return rule, hvar
end

"when HV is used for substitute, substitute its symbol"
function substitute_all(eq::Union{Num,Equation}, rules::Dict{HarmonicVariable})
    return Symbolics.substitute(
        eq, Dict{Num,Any}(zip([hv.symbol for hv in keys(rules)], values(rules)))
    )
end

function substitute_all(var::HarmonicVariable, rules)
    sym, freq = var.symbol, var.ω
    return HarmonicVariable(
        substitute_all(sym, rules),
        var.name,
        var.kind,
        substitute_all(freq, rules),
        var.natural_variable,
    )
end

function substitute_all(vars::Vector{HarmonicVariable}, rules)
    return [substitute_all(var, rules) for var in vars]
end

"Returns the symbols of a `HarmonicVariable`."
Symbolics.get_variables(var::HarmonicVariable)::Num = Num(first(get_variables(var.symbol)))

Base.isequal(v1::HarmonicVariable, v2::HarmonicVariable)::Bool =
    isequal(v1.symbol, v2.symbol)
