"""
$(TYPEDEF)

The stability spectrum of a steady state of harmonic equations that are first order in the
slow time: the eigenvalues of the Jacobian `jacobian`. This covers systems that are
first order themselves (exact) and the usual slow flow, which drops the second slow-time
derivatives and is reliable only for eigenvalues small compared to the harmonic frequencies
(see [`PolynomialSpectrum`](@ref)).

# Fields
$(TYPEDFIELDS)
"""
struct FirstOrderSpectrum{F}
    "The Jacobian, called on `[variables..., swept parameters...]`."
    jacobian::F
end

(s::FirstOrderSpectrum)(vals::Vector) = eigvals!(real.(s.jacobian(vals)))

struct _FirstOrderSpectrumWorkspace
    jac_ws::_CompiledImplicitJacobianWorkspace{ComplexF64}
    J_real::Matrix{Float64}
end

function _spectrum_workspace(s::FirstOrderSpectrum{CompiledImplicitJacobian})
    n = s.jacobian.n
    return _FirstOrderSpectrumWorkspace(
        _CompiledImplicitJacobianWorkspace(s.jacobian), Matrix{Float64}(undef, n, n)
    )
end

struct _DirectSpectrumWorkspace
    jac_ws::_CompiledDirectJacobianWorkspace
    J_real::Matrix{Float64}
end

function _spectrum_workspace(s::FirstOrderSpectrum{CompiledDirectJacobian})
    n = s.jacobian.n
    return _DirectSpectrumWorkspace(
        _CompiledDirectJacobianWorkspace(s.jacobian), Matrix{Float64}(undef, n, n)
    )
end

_spectrum_workspace(::Any) = nothing

@inline function _eigvals_2x2_real(
    a::Float64, b::Float64, c::Float64, d::Float64
)::Tuple{ComplexF64,ComplexF64}
    m = 0.5 * (a + d)
    dm = 0.5 * (a - d)
    disc = muladd(dm, dm, b * c)
    if disc >= 0.0
        s = sqrt(disc)
        return (complex(m + s, 0.0), complex(m - s, 0.0))
    elseif disc < 0.0
        s = sqrt(-disc)
        return (complex(m, s), complex(m, -s))
    else
        return (complex(NaN, NaN), complex(NaN, NaN))
    end
end

function _eval_spectrum(
    ws::_FirstOrderSpectrumWorkspace,
    s::FirstOrderSpectrum{CompiledImplicitJacobian},
    vals::Vector{ComplexF64},
)
    J0 = _eval_implicit_jacobian!(ws.jac_ws.J0, ws.jac_ws, s.jacobian, vals)
    J_real = ws.J_real
    @inbounds for i in eachindex(J_real, J0)
        J_real[i] = real(J0[i])
    end
    return eigvals!(J_real)
end

function _eval_spectrum(
    ws::_DirectSpectrumWorkspace,
    s::FirstOrderSpectrum{CompiledDirectJacobian},
    vals::Vector{ComplexF64},
)
    J0 = _eval_direct_jacobian!(ws.jac_ws.J_out, ws.jac_ws, s.jacobian, vals)
    J_real = ws.J_real
    @inbounds for i in eachindex(J_real, J0)
        J_real[i] = real(J0[i])
    end
    return eigvals!(J_real)
end
_eval_spectrum(::Nothing, s, vals::Vector{ComplexF64}) = s(vals)

"""
$(TYPEDSIGNATURES)

The eigenvalues of `spectrum` at `vals` with the perturbations ``\\delta\\mathbf{u}`` of the
harmonic variables that belong to them, as a `LinearAlgebra.Eigen`. Each eigenvector has
unit length.
"""
eigenmodes(s::FirstOrderSpectrum, vals::Vector) = eigen(real.(s.jacobian(vals)))

"""
$(TYPEDEF)

The stability spectrum of a steady state of harmonic equations that keep slow-time
derivatives up to an order ``p > 1``. Linearising around the steady state gives the
polynomial eigenvalue problem

```math
\\left(\\sum_{k=0}^{p} \\lambda^k J_k\\right) \\delta\\mathbf{u} = 0 \\,,
```

which is Hill's method restricted to the ansatz harmonics. It is solved via the generalised
eigenproblem of its companion pencil (allowing singular ``J_p`` for systems that mix
orders), keeping one eigenvalue per Floquet exponent of the natural system. Variables
without harmonics have no frequency-shifted copies and keep the eigenvalues whose
eigenvectors lie most on them; rotated variables keep theirs in order of
``|\\mathrm{Im}\\,\\lambda|``, so that truncated copies do not introduce spurious
instabilities.

Near the strip edge ``|\\mathrm{Im}\\,\\lambda| \\approx \\Delta/2``, where ``\\Delta`` is
the frequency spacing of ``\\pm\\omega_k``, a real negative Floquet multiplier appears as a
conjugate pair and is distinguished from a complex pair by the symmetry of its eigenvector
in the lab frame: the lower member is dropped when the power-weighted mean lab-frame
frequency vanishes within a small tolerance, ``10^{-2} \\Delta``.
"""
struct PolynomialSpectrum
    "The coefficients ``[J_0 \\; J_1 \\; \\cdots \\; J_p]`` of the slow-time derivatives, side by side, called on `[variables..., swept parameters...]`."
    coefficients::JacobianFunction(ComplexF64)
    "The order `p` of the highest slow-time derivative."
    degree::Int
    "The frequency of the harmonic of each variable, `0` for a zero harmonic, as an `n×1` matrix."
    harmonics::JacobianFunction(ComplexF64)
    "The variable whose harmonic is the unit of `spacing`."
    reference::Int
    "The spacing `Δ` of the copies of an exponent in units of the reference harmonic."
    spacing::Rational{Int}
    "The cosine and sine quadratures of each harmonic, as pairs of variable indices."
    quadratures::Vector{Tuple{Int,Int}}
    "The indices `(u, v)` of the amplitude of each harmonic of a complex variable."
    complex_pairs::Vector{Tuple{Int,Int}}
    "The variables of zero harmonics."
    zero_harmonics::Vector{Int}
    "The indices of the harmonic variables that are not rotated."
    unrotated::Vector{Int}
    "The number of Floquet exponents of the variables that are not rotated."
    unrotated_exponents::Int
    "The number of Floquet exponents of the rotated variables."
    rotated_exponents::Int
end

"Largest denominator of a ratio of harmonic frequencies that counts as commensurate."
const MAX_DENOMINATOR = 1000

"""
$(TYPEDSIGNATURES)

The reference variable and the spacing of the copies of a Floquet exponent, in units of its
harmonic, for the symbolic harmonic frequencies `harmonics` (`0` for a zero harmonic): the
greatest common divisor of the differences between the frequencies ``\\pm\\omega_k``. The
spacing is infinite for zero harmonics alone and for frequencies without a rational ratio.
"""
function copy_spacing(harmonics::Vector{Num})
    reference = findfirst(!iszero, harmonics)
    isnothing(reference) && return 1, 1//0
    ratios = map(
        h -> Symbolics.value(Symbolics.simplify(h / harmonics[reference])), harmonics
    )
    all(r -> r isa Real, ratios) || return reference, 1//0
    # a numeric ratio counts as rational only with a small denominator
    rational = Rational{Int}[rationalize(Int, r; tol=1e-10) for r in ratios]
    all(r -> denominator(r) <= MAX_DENOMINATOR, rational) || return reference, 1//0
    hill = unique(vcat(rational, -rational))
    gaps = [abs(a - b) for a in hill for b in hill if a != b]
    return reference, reduce(gcd, gaps)
end

"""
$(TYPEDSIGNATURES)

The companion pencil `(A, B)` of `spectrum` at `vals`, whose generalised eigenvectors
``[\\delta\\mathbf{u}; \\lambda \\delta\\mathbf{u}; \\dots; \\lambda^{p-1} \\delta\\mathbf{u}]``
linearise the polynomial eigenvalue problem.
"""
function companion_pencil(s::PolynomialSpectrum, vals::Vector)
    J = s.coefficients(vals)
    n, p = size(J, 1), s.degree
    m = p * n
    A = zeros(Float64, m, m)
    B = zeros(Float64, m, m)
    row_off = (p - 1) * n
    @inbounds for i in 1:row_off
        A[i, i + n] = 1.0
        B[i, i] = 1.0
    end
    @inbounds for j in 1:m, i in 1:n
        A[row_off + i, j] = -real(J[i, j])
    end
    @inbounds for j in 1:n, i in 1:n
        B[row_off + i, row_off + j] = real(J[i, m + j])
    end
    return A, B
end

"""
$(TYPEDSIGNATURES)

The mean frequency in the lab frame of the perturbation ``\\delta\\mathbf{u}`` = `δu` with
eigenvalue ``\\lambda``, weighted by its power, for the harmonic frequencies `ωs` of the
variables. A quadrature pair ``(\\delta u_k, \\delta v_k)`` oscillates at
``\\mathrm{Im}\\,\\lambda \\pm \\omega_k`` with amplitudes
``|\\delta u_k \\mp i \\delta v_k| / 2``, and the amplitude
``(\\delta u_k + i \\delta v_k) e^{-i\\omega_k t}`` of a complex variable at
``\\mathrm{Im}\\,\\lambda - \\omega_k``.
"""
function lab_frequency(s::PolynomialSpectrum, λ::Number, δu::AbstractVector, ωs::Vector)
    power = sum(i -> abs2(δu[i]), s.zero_harmonics; init=0.0)
    moment = 0.0
    for (c, q) in s.quadratures
        up, down = abs2(δu[c] - im * δu[q]) / 4, abs2(δu[c] + im * δu[q]) / 4
        power += up + down
        moment += (up - down) * ωs[c]
    end
    for (u, v) in s.complex_pairs
        amplitude = abs2(δu[u] + im * δu[v])
        power += amplitude
        moment -= amplitude * ωs[u]
    end
    return imag(λ) + moment / power
end

"""
$(TYPEDSIGNATURES)

The indices of the eigenvalues `F.values` of the companion pencil `(A, B)` of `spectrum` at
`vals` that represent its Floquet exponents, one for each, see [`PolynomialSpectrum`](@ref).
Eigenvalues beyond ``\\|A\\| / (\\sqrt{\\epsilon} \\|B\\|)`` stem from a numerically
singular ``J_p`` and count as infinite.
"""
function principal_exponents(
    s::PolynomialSpectrum, F::LinearAlgebra.GeneralizedEigen, A, B, vals::Vector
)
    λs = F.values
    ωs = vec(real.(s.harmonics(vals)))
    # without nonzero harmonics there are no copies of an exponent
    Δ = isinf(s.spacing) ? Inf : s.spacing * abs(ωs[s.reference])
    n = size(A, 1) ÷ s.degree
    cutoff = LinearAlgebra.norm(A) / (sqrt(eps()) * LinearAlgebra.norm(B))
    finite = filter(j -> abs(λs[j]) < cutoff, eachindex(λs))
    # the exponents of the variables that are not rotated, which have no copies, are those
    # whose eigenvectors lie most on them
    unrotated = if isempty(s.unrotated)
        Int[]
    else
        weights = map(finite) do j
            δu = view(F.vectors, 1:n, j)
            return sum(i -> abs2(δu[i]), s.unrotated) / sum(abs2, δu)
        end
        finite[first(sortperm(weights; rev=true), s.unrotated_exponents)]
    end
    # the rotated ones in order of |Im λ|, upper members of conjugate pairs first
    rotated = setdiff(finite, unrotated)
    order = sort(rotated; by=j -> (abs(imag(λs[j])), -imag(λs[j])))
    # the lower member of a conjugate pair near the edge with a real Floquet solution
    function edge(j)
        imag(λs[j]) < -Δ / 4 || return false
        f = lab_frequency(s, λs[j], view(F.vectors, 1:n, j), ωs)
        return abs(f) < EDGE_SYMMETRY * Δ
    end
    kept = filter(!edge, order)
    total = s.unrotated_exponents + s.rotated_exponents
    length(unrotated) + length(kept) < total && @warn(
        "Only $(length(unrotated) + length(kept)) eigenvalues of the polynomial eigenvalue " *
            "problem represent $total Floquet exponents at $vals; Jₚ may be numerically " *
            "singular.",
        maxlog=1
    )
    return [unrotated; first(kept, s.rotated_exponents)]
end

"""
Bound on the mean lab-frame frequency, in units of ``\\Delta``, of a conjugate pair that is
a single Floquet exponent. Truncation leaves the real Floquet solutions of odd ansätze below
`1e-3`, while complex pairs sit at their frequency of oscillation.
"""
const EDGE_SYMMETRY = 1e-2

(s::PolynomialSpectrum)(vals::Vector) = eigenmodes(s, vals).values

function eigenmodes(s::PolynomialSpectrum, vals::Vector)
    A, B = companion_pencil(s, vals)
    F = eigen(A, B)
    kept = principal_exponents(s, F, A, B, vals)
    V = F.vectors[1:(size(A, 1) ÷ s.degree), kept] # the δu block
    foreach(LinearAlgebra.normalize!, eachcol(V))
    return LinearAlgebra.Eigen(F.values[kept], V)
end

"""
$(TYPEDSIGNATURES)

The spectrum deciding the stability of the steady states in `res`: a
[`PolynomialSpectrum`](@ref) if the harmonic equations keep slow-time derivatives beyond the
first, a [`FirstOrderSpectrum`](@ref) of `res.jacobian` otherwise. Limit cycles take it
from their harmonic equations before gauge fixing, with the fixed variable at zero, and
problems entered as explicit equations carry no harmonic equations to take the derivative
blocks from.
"""
stability_spectrum(res::Result) = res.spectrum

_is_family_rotated(hvs, indices) = any(i -> !isequal(hvs[i].ω, 0), indices)

function _family_exponents(eom::HarmonicEquation, hvs, x, indices, slow::Int)
    eigenvalues = length(indices) * slow
    _is_family_rotated(hvs, indices) || return eigenvalues
    n = natural_order(source(eom), x)
    parts = any(i -> hvs[i].kind == RealPart, indices) ? 2 : 1
    return slow >= n ? parts * n : eigenvalues
end

@noinline Base.@nospecializeinfer function _build_polynomial_spectrum(
    @nospecialize(eom::HarmonicEquation),
    @nospecialize(sym_order),
    @nospecialize(rules),
    @nospecialize(hvs),
    @nospecialize(natural),
    @nospecialize(families),
    @nospecialize(own),
)
    rotated(x) = _is_family_rotated(hvs, own[x])
    exponents(x, slow::Int) = _family_exponents(eom, hvs, x, own[x], slow)
    copies(slow) = any(x -> exponents(x, slow(x)) < length(own[x]) * slow(x), families)
    # at the fixed parameters, a variable may lose its highest derivatives, e.g. a zero mass
    Js = [substitute_all(_get_J_matrix(eom; order), rules) for order in 0:slow_order(eom)]
    while length(Js) > 2 && all(iszero, last(Js))
        pop!(Js)
    end
    function slow(x)
        order = findlast(J -> any(!iszero, J[:, own[x]]), Js) - 1
        order > 0 || throw(
            ArgumentError(
                "$x has no slow-time derivative at the fixed parameters, so its equation is algebraic and has no stability spectrum.",
            ),
        )
        return order
    end
    length(Js) > 2 || copies(slow) || return nothing
    unrotated = findall(i -> !rotated(natural[i]), eachindex(hvs))
    total(xs) = sum(x -> exponents(x, slow(x)), xs; init=0)
    unrotated_exponents = total(filter(!rotated, families))
    rotated_exponents = total(filter(rotated, families))
    harmonics = Num[hv.ω for hv in hvs]
    reference, spacing = copy_spacing(substitute_all(harmonics, rules))
    quadratures = map(findall(hv -> hv.kind == CosineQuadrature, hvs)) do c
        q = findfirst(hvs) do hv
            return hv.kind == SineQuadrature &&
                   isequal(hv.natural_variable, hvs[c].natural_variable) &&
                   isequal(hv.ω, hvs[c].ω)
        end
        isnothing(q) && throw(
            ArgumentError("The cosine quadrature $(hvs[c].name) has no sine quadrature."),
        )
        return (c, q)
    end
    complex_pairs = [
        (i, imaginary_partner(hvs, hvs[i])) for i in findall(hv -> hv.kind == RealPart, hvs)
    ]
    return PolynomialSpectrum(
        _compile_matrix_wrapped(reduce(hcat, Js), sym_order; rules),
        length(Js) - 1,
        _compile_matrix_wrapped(reshape(harmonics, :, 1), sym_order; rules),
        reference,
        spacing,
        quadratures,
        complex_pairs,
        findall(hv -> hv.kind == ZeroHarmonic, hvs),
        unrotated,
        unrotated_exponents,
        rotated_exponents,
    )
end

"""
The spectrum of the steady states of `eom` with the first-order `jacobian`, compiled as a
function of `sym_order` with the `rules` substituted, e.g. the fixed parameters.
"""
function stability_spectrum(eom::HarmonicEquation, jacobian, sym_order, rules)
    hvs = eom.variables
    natural = [hv.natural_variable for hv in hvs]
    families = unique(natural)
    own = Dict(x => findall(isequal(x), natural) for x in families)
    # The counting rule: the `m` harmonic variables of a natural variable that keep its
    # slow-time derivatives up to `slow` give `m slow` eigenvalues. Those of a variable that
    # is not rotated are its Floquet exponents. A rotated one has the exponents of its
    # natural equation of order `n`, `n` per real part, once its harmonic equations keep
    # that order (Hill's method); the other eigenvalues are copies. The slow flow keeps less,
    # and all its eigenvalues stand for exponents.
    copies = any(x -> _family_exponents(eom, hvs, x, own[x], 1) < length(own[x]), families)
    # the eigenvalues of a first-order Jacobian without copies are the exponents
    slow_order(eom) <= 1 && !copies && return FirstOrderSpectrum(jacobian)
    poly = _build_polynomial_spectrum(eom, sym_order, rules, hvs, natural, families, own)
    return isnothing(poly) ? FirstOrderSpectrum(jacobian) : poly
end

"The order of the natural equation of `x`, a variable or a complex variable of `diff_eq`."
function natural_order(diff_eq::DifferentialEquation, x::Num)
    return QuestBase.derivative_order(diff_eq, first(QuestBase.parts(diff_eq, x)))
end

"The order of the highest slow-time derivative of a harmonic variable in `eom`."
function slow_order(eom::HarmonicEquation)
    return maximum(values(QuestBase.derivative_orders(eom)); init=0)
end
