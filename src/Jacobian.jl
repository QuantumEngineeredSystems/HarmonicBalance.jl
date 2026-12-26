"""
Compile the Jacobian from `prob`, inserting `fixed_parameters`.
Returns a function that takes a vector of variables and `swept_parameters` to give the Jacobian.
The order of the vector is first the variables, then the swept parameters.
For LC variables called "hopf", the Jacobian is already compiled.
For Type stability the function is wrapped in a FunctionWrapper.

The Jacobian is evaluated implicitly, see [`get_implicit_Jacobian`](@ref), or with `backend`
if one is given, see [`get_ad_Jacobian`](@ref). Neither reads `eom.jacobian`, the Jacobian of
the system rearranged so the derivatives stand alone on one side. All three give the same
matrix at a steady state, but the rearrangement inverts the mass matrix symbolically and the
result is compiled as one expression:

| system                   | rearranged | implicit | first call | per call    |
|:-------------------------|-----------:|---------:|-----------:|------------:|
| Duffing                  |    181     |    69    | 0.02/0.13s | 0.17/1.18µs |
| two-tone Duffing         |   1632     |   340    | 0.10/0.13s | 0.60/2.38µs |
| two-tone, `η*x^2*d(x,t)` | 366698     |  1036    | 583/0.12s  | 610/5.9µs   |

Nonlinear damping over several harmonics blows the rearranged expression up by two orders of
magnitude, and LLVM then needs ten minutes on the first call. The implicit route pays a small
dense solve per call instead, which costs about a microsecond on the systems where the
rearranged Jacobian was cheap and wins outright everywhere else.
"""
function _compile_Jacobian(
    eom::HarmonicEquation,
    ::Type{SolT},
    swept::OrderedDict,
    fixed::OrderedDict;
    backend=nothing,
) where {SolT}
    sym_order = _free_symbols(eom, swept)
    if any(hv -> hv.kind == LimitCycleFrequency, eom.variables)
        return JacobianFunction(SolT)(eom.jacobian) # already a compiled gauge-fixed function, see LimitCycles
    elseif isnothing(backend)
        return get_implicit_Jacobian(eom; sym_order, rules=fixed)
    else
        return JacobianFunction(SolT)(get_ad_Jacobian(eom; sym_order, rules=fixed, backend))
    end
end

"""
Take a matrix containing symbolic variables `variables` and keys of `fixed_parameters`.
Substitute the values according to `fixed_parameters` and build a zero-LLVM-compile
`StraightLinePrograms` evaluator taking numerical arguments in the order set in `variables`.
"""
function compile_matrix(mat::Matrix{Num}, variables::Vector{Num}; rules=Dict())::_SLPMatrix
    return _build_slp_matrix(mat, variables; rules)
end

function _compile_matrix_wrapped(
    mat::Matrix{Num}, variables::Vector{Num}; rules=Dict()
)::JacobianFunction(ComplexF64)
    m = _build_slp_matrix(mat, variables; rules)
    return JacobianFunction(ComplexF64)(m)
end

function compute_and_compile_Jacobian(
    equations::Vector{Num},
    variables::Vector{Num},
    soltype::DataType,
    swept::AbstractDict,
    fixed::AbstractDict,
)
    return _build_slp_direct_jacobian(equations, variables, swept, fixed)
end

function _declare_eom_variables(eom::HarmonicEquation)::Vector{Num}
    vars = get_variables(eom)
    out = Vector{Num}(undef, length(vars))
    for i in eachindex(vars)
        out[i] = declare_variable(var_name(vars[i]))
    end
    return out
end

function _free_symbols(eom::HarmonicEquation, swept::OrderedDict)::Vector{Num}
    return vcat(_declare_eom_variables(eom), collect(keys(swept)))
end

"""
Code follows for an implicit treatment of the Jacobian. Usually we rearrange the linear response
equations to have time-derivatives on one side. This may be extremely costly. Implicit evaluation
means only solving the equations AFTER numerical values have been plugged in, giving a constant
time cost per run.
"""

# # TODO COMPILE THIS?
"""
$(TYPEDSIGNATURES)

Construct a function for the Jacobian of `eom` using `rules=Dict()`.

Necessary matrix inversions are only performed AFTER substituting numerical values at each call,
avoiding huge symbolic operations.

Returns a function `f(soln::OrderedDict{Num,T})::Matrix{T}`.
"""
function get_implicit_Jacobian(eom::HarmonicEquation; sym_order, rules=Dict())
    return _build_slp_implicit_jacobian(eom, sym_order, rules)
end

"Compile the harmonic equations as `f([u..., u̇..., swept...])`, the residual the Jacobian blocks are the derivatives of."
function _compile_residual(eom::HarmonicEquation, sym_order::Vector{Num}; rules=Dict())
    T = get_independent_variables(eom)[1]
    vars = get_variables(eom)
    n = length(vars)
    dsyms = [declare_variable("__du" * string(i)) for i in 1:n]
    subs = Dict{Num,Num}()
    for i in 1:n
        v = vars[i]
        subs[d(v, T, 1)] = dsyms[i]
        subs[v] = remove_brackets(v)
    end
    R = Num[
        substitute_all(Symbolics.expand_derivatives(eq.lhs - eq.rhs), subs) for
        eq in eom.equations
    ]
    R = substitute_all.(R, Ref(rules))
    args = Num[sym_order[1:n]..., dsyms..., sym_order[(n + 1):end]...]
    f = Symbolics.build_function(R, args; expression=Val(false), cse=true)
    return (f isa Tuple ? f[1] : f), n
end

_split(o) = vcat(real.(o), imag.(o))

"""
$(TYPEDSIGNATURES)

Construct a function for the Jacobian of `eom`, differentiating the harmonic equations with
`backend` rather than symbolically.

`backend` is an ADTypes backend such as `AutoForwardDiff()`; load the differentiation package
it names to make it available. Both this and [`get_implicit_Jacobian`](@ref) solve for the
derivatives only once the parameters have values, so they agree at every steady state.

Returns a function `f(vals::Vector)::Matrix`.
"""
function get_ad_Jacobian(eom::HarmonicEquation; sym_order, rules=Dict(), backend)
    f, n = _compile_residual(eom, sym_order; rules)

    # The harmonic equations are polynomial, hence holomorphic, so a perturbation along the
    # real axis already carries the full complex derivative. Differentiating that and splitting
    # the result into real and imaginary parts keeps every backend on the real inputs they all
    # accept, while still admitting the complex solutions the Jacobian is evaluated at.
    gu(a, c) = _split(f(vcat(complex.(a, c[1]), zeros(Complex{eltype(a)}, n), c[2])))
    gd(b, c) = _split(f(vcat(c[1], complex.(b, zeros(length(b))), c[2])))

    # No `prepare_jacobian`: `classify_solutions` evaluates the Jacobian under `Threads.@threads`,
    # and a preparation object holds buffers the backend writes into, so sharing one across
    # threads races and silently misclassifies the odd solution.
    function jacfunc(vals::Vector)
        u = ComplexF64.(vals[1:n])
        rest = ComplexF64.(vals[(n + 1):end])
        M0 = DifferentiationInterface.jacobian(
            gu, backend, real.(u), Constant((imag.(u), rest))
        )
        M1 = DifferentiationInterface.jacobian(gd, backend, zeros(n), Constant((u, rest)))
        J0 = complex.(M0[1:n, :], M0[(n + 1):(2n), :])
        J1 = complex.(M1[1:n, :], M1[(n + 1):(2n), :])
        # `check=false` to match the implicit route: solution arrays are NaN-padded, and a
        # Jacobian at a padded entry has to come back NaN rather than throw.
        ldiv!(lu!(J1; check=false), J0)
        return J0 .= .-J0
    end
    return jacfunc
end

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
    jac_ws::_ImplicitJacobianWorkspace{ComplexF64}
    J_real::Matrix{Float64}
end

function _spectrum_workspace(s::FirstOrderSpectrum{_SLPImplicitJacobian})
    n = s.jacobian.n
    return _FirstOrderSpectrumWorkspace(
        _ImplicitJacobianWorkspace(s.jacobian), Matrix{Float64}(undef, n, n)
    )
end

struct _DirectSpectrumWorkspace
    jac_ws::_DirectJacobianWorkspace
    J_real::Matrix{Float64}
end

function _spectrum_workspace(s::FirstOrderSpectrum{_SLPDirectJacobian})
    n = s.jacobian.n
    return _DirectSpectrumWorkspace(
        _DirectJacobianWorkspace(s.jacobian), Matrix{Float64}(undef, n, n)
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
    s::FirstOrderSpectrum{_SLPImplicitJacobian},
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
    s::FirstOrderSpectrum{_SLPDirectJacobian},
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

function get_implicit_Jacobian(p::SteadyStateProblem)
    eom = _harmonic_equation(p, "compile an implicit Jacobian")
    return get_implicit_Jacobian(eom; sym_order=_free_symbols(p), rules=p.fixed_parameters)
end

# for implicit evaluation, the numerical values precede the rearrangement
# for limit cycles, the zero eigenvalue causes the rearrangement to fail -> filter it out
# THIS SETS ALL DERIVATIVES TO ZERO - assumes use for steady states
# `order=k` is the coefficient of the `k`-th slow-time derivatives, which the harmonic
# equations keep for an unrotated variable up to its order, and for a rotated one below the
# `degree` of the slow flow
function _get_J_matrix(eom::HarmonicEquation; order=0)
    vars_simp = Dict([var => remove_brackets(var) for var in get_variables(eom)])
    T = get_independent_variables(eom)[1]
    # J = Symbolics.jacobian(eom.equations, d(get_variables(eom), T, order))
    J = get_Jacobian(eom.equations, d(get_variables(eom), T, order))

    return Symbolics.expand_derivatives.(substitute_all(J, vars_simp)) # a symbolic matrix to be compiled
end

# ∨ this is atm a temporary duplicate code from HarmonicBalance
" Get the Jacobian of a set of equations `eqs` with respect to the variables `vars`. "
function get_Jacobian(eqs::Vector{Num}, vars::Vector{Num})::Matrix{Num}
    length(eqs) == length(vars) || error("Jacobians are only defined for square systems!")
    M = Matrix{Num}(undef, length(vars), length(vars))

    for idx in CartesianIndices(M)
        M[idx] = Symbolics.expand_derivatives(d(eqs[idx[1]], vars[idx[2]]))
    end
    return M
end # TODO should replace with Symbolics.jacobian

function get_Jacobian(eqs::Vector{Symbolics.Equation}, vars::Vector{Num})::Matrix{Num}
    expr = Num[getfield(eq, :lhs) - getfield(eq, :rhs) for eq in eqs]
    return get_Jacobian(expr, vars)
end
