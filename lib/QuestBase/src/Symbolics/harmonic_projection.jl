
"The addends of a sum, or `x` itself."
function summands_of(x::SymbolicNode)
    return @match x begin
        BSImpl.AddMul(; variant) && if variant === AddMulVariant.ADD
        end => arguments(x)
        _ => SymbolicArguments(SymbolicUtils.ArgsT{NUM_VARTYPE}((x,)))
    end
end

"The factors of a product, or `x` itself."
function factors_of(x::SymbolicNode)
    return @match x begin
        BSImpl.AddMul(; variant) && if variant === AddMulVariant.MUL
        end => arguments(x)
        _ => SymbolicArguments(SymbolicUtils.ArgsT{NUM_VARTYPE}((x,)))
    end
end

"The product of `factors`, which may be empty."
function monomial(factors::Vector{SymbolicNode})
    isempty(factors) && return SYMBOLIC_ONE
    length(factors) == 1 && return only(factors)
    return mul_worker(NUM_VARTYPE, copy(factors))
end

"The sum of `terms`, which may be empty."
function polynomial(terms::Vector{SymbolicNode})
    isempty(terms) && return SYMBOLIC_ZERO
    length(terms) == 1 && return only(terms)
    return add_worker(NUM_VARTYPE, terms)
end

@enum ProjectionKind ConstantPart CosinePart SinePart

"Symbolic monomials numbered in order of appearance."
struct AtomTable
    index::Dict{SymbolicNode,Int}
    atoms::Vector{SymbolicNode}
end
AtomTable() = AtomTable(Dict{SymbolicNode,Int}(), SymbolicNode[])

function atom_index!(table::AtomTable, atom::SymbolicNode)
    return get!(table.index, atom) do
        push!(table.atoms, atom)
        return length(table.atoms)
    end
end

"A linear combination of atoms, as `atom index => numeric constant` pairs."
const AtomCombination = Vector{Pair{Int,SymbolicNode}}

"The argument `ν t + φ` of a trig factor, split into frequency and phase."
struct TrigArgument
    frequency::AtomCombination
    phase::AtomCombination
end

"A trig factor `cos(ν t + φ)` or `sin(ν t + φ)`."
struct TrigFactor
    sine::Bool
    argument::TrigArgument
end

"A requested harmonic: the constant part, or the coefficient of `cos(ωt)` or `sin(ωt)`."
struct HarmonicTarget
    kind::ProjectionKind
    frequency::AtomCombination
end

"""
An addend `coefficient * Π rest * Π_k trig_k^p_k / denominator`, with its trig part stored
as `k => p_k` pairs sorted by `k`. The `t`-free factors `rest` are sorted by hash, so equal
products compare equal without being built as expressions.
"""
struct ScannedAddend
    coefficient::SymbolicNode
    rest::Vector{SymbolicNode}
    denominator::SymbolicNode
    signature::Vector{Pair{Int,Int}}
end

"""
The number type a projection is computed in, read off the constants of the expression:
`Rational{Int}` unless a constant needs a big integer (`big`) or is inexact (`inexact`).
"""
struct NumericKind
    big::Bool
    inexact::Bool
end

NumericKind(::Union{Int,Bool,Rational{Int}}) = NumericKind(false, false)
NumericKind(::Union{BigInt,Rational{BigInt}}) = NumericKind(true, false)
NumericKind(::Union{Float64,Float32,Irrational}) = NumericKind(false, true)
NumericKind(::BigFloat) = NumericKind(true, true)
function NumericKind(value::Complex)
    iszero(imag(value)) && return NumericKind(real(value))
    return throw(
        ArgumentError("Fourier projection requires real coefficients, found $value.")
    )
end

"The kind that holds the constants of both `a` and `b`."
Base.:|(a::NumericKind, b::NumericKind) = NumericKind(a.big | b.big, a.inexact | b.inexact)

"The expanded expression in the form `ProjectionProblem` consumes."
struct ScannedExpression
    addends::Vector{ScannedAddend}
    trig_factors::Vector{TrigFactor}
    targets::Vector{HarmonicTarget}
    frequencies::AtomTable
    phases::AtomTable
    numeric_kind::NumericKind
end

"State of `scan_projection`."
struct ProjectionScan
    time::SymbolicNode
    frequencies::AtomTable
    phases::AtomTable
    trig_index::Dict{SymbolicNode,Int}
    trig_factors::Vector{TrigFactor}
    time_dependence::Dict{SymbolicNode,Bool}
    numeric_kind::Base.RefValue{NumericKind}
end

function ProjectionScan(time::SymbolicNode)
    return ProjectionScan(
        time,
        AtomTable(),
        AtomTable(),
        Dict{SymbolicNode,Int}(),
        TrigFactor[],
        Dict{SymbolicNode,Bool}(),
        Ref(NumericKind(false, false)),
    )
end

"Return `true` if `x` contains the time variable of `scan`."
function depends_on_time(scan::ProjectionScan, x::SymbolicNode)
    return get!(scan.time_dependence, x) do
        isequal(x, scan.time) && return true
        iscall(x) || return false
        return any(argument -> depends_on_time(scan, argument), arguments(x))
    end
end

"Record the numeric kind of the constant `node` and return its product with `coefficient`."
function numeric_constant!(
    scan::ProjectionScan, coefficient::SymbolicNode, node::SymbolicNode
)
    scan.numeric_kind[] |= with_const(NumericKind, node)
    return isequal(coefficient, SYMBOLIC_ONE) ? node : coefficient * node
end

function non_polynomial(factor::SymbolicNode)
    return throw(ArgumentError("Cannot project the non-polynomial trig factor $factor."))
end

"The exponent of a trig factor `f(ν t + φ)^p`, which must be a positive integer."
function trig_power(factor::SymbolicNode)
    exponent = last(base_exponent(factor))
    isconst(exponent) || non_polynomial(factor)
    v = unwrap_const(exponent)
    _is_expanded_power(v) && return _repetitions(v)
    return non_polynomial(factor)
end

"""
Whether the trig factor `factor` enters the spectrum, which needs a positive integer power. A
time-free factor that fails this, such as `1/cos(ψ)`, is a plain coefficient instead.
"""
function is_spectral_power(factor::SymbolicNode)
    exponent = last(base_exponent(factor))
    return isconst(exponent) && _is_expanded_power(unwrap_const(exponent))
end

function nonlinear_argument(argument::SymbolicNode)
    return throw(ArgumentError("The trig argument $argument is not linear in time."))
end

"Parse `ν t + φ` into frequency and phase combinations, requiring linearity in `t`."
function scan_argument(scan::ProjectionScan, argument::SymbolicNode)
    frequency = AtomCombination()
    phase = AtomCombination()
    factors = SymbolicNode[]
    for term in expanded_terms(argument)
        depends_on_time(scan, term.denominator) && nonlinear_argument(argument)
        coefficient = SYMBOLIC_ONE
        time_power = 0
        empty!(factors)
        for factor in term.factors
            if isconst(factor)
                coefficient = numeric_constant!(scan, coefficient, factor)
            elseif isequal(factor, scan.time)
                time_power += 1
            elseif depends_on_time(scan, factor)
                nonlinear_argument(argument)
            else
                push!(factors, factor)
            end
        end
        time_power <= 1 || nonlinear_argument(argument)
        atom = term_expression(ExpandedTerm(factors, term.denominator))
        if isone(time_power)
            push!(frequency, atom_index!(scan.frequencies, atom) => coefficient)
        else
            push!(phase, atom_index!(scan.phases, atom) => coefficient)
        end
    end
    return TrigArgument(frequency, phase)
end

function trig_factor_index!(scan::ProjectionScan, trig::SymbolicNode)
    return get!(scan.trig_index, trig) do
        argument = scan_argument(scan, first(arguments(trig)))
        push!(scan.trig_factors, TrigFactor(operation(trig) === sin, argument))
        return length(scan.trig_factors)
    end
end

function scan_target(scan::ProjectionScan, ω, f)
    f === cos ||
        f === sin ||
        throw(ArgumentError("Harmonics are projected onto cos or sin, not $f."))
    isequal(ω, 0) &&
        return HarmonicTarget(f === cos ? ConstantPart : SinePart, AtomCombination())
    frequency = Num(ω)
    depends_on_time(scan, unwrap(frequency)) &&
        throw(ArgumentError("The harmonic frequency $ω must not depend on time."))
    argument = scan_argument(scan, unwrap(frequency * Num(scan.time)))
    return HarmonicTarget(f === cos ? CosinePart : SinePart, argument.frequency)
end

"Split one expanded term into its coefficient, `t`-free factors and trig part."
function scan_addend(scan::ProjectionScan, term::ExpandedTerm)
    depends_on_time(scan, term.denominator) && throw(
        ArgumentError("Cannot project: time enters the denominator $(term.denominator)."),
    )
    coefficient = SYMBOLIC_ONE
    rest = SymbolicNode[]
    signature = Pair{Int,Int}[]
    for factor in term.factors
        if isconst(factor)
            coefficient = numeric_constant!(scan, coefficient, factor)
            continue
        end
        base = first(base_exponent(factor))
        if is_trig_call(base) &&
            (is_spectral_power(factor) || depends_on_time(scan, factor))
            push!(signature, trig_factor_index!(scan, base) => trig_power(factor))
        elseif depends_on_time(scan, factor)
            throw(
                ArgumentError(
                    "Cannot project $factor: time enters other than through cos or sin."
                ),
            )
        else
            push!(rest, factor)
        end
    end
    if length(rest) == 2
        if hash(@inbounds rest[1]) > hash(@inbounds rest[2])
            @inbounds rest[1], rest[2] = rest[2], rest[1]
        end
    elseif length(rest) > 2
        sort!(rest; by=hash)
    end
    if length(signature) > 1
        sort!(signature)
        merge_powers!(signature)
    end
    return ScannedAddend(coefficient, rest, term.denominator, signature)
end

"The sorted signature `k => p_k` with the powers of a repeated trig factor `k` summed."
function merge_powers!(signature::Vector{Pair{Int,Int}})
    merged = 0
    for (index, power) in signature
        if merged > 0 && first(signature[merged]) == index
            signature[merged] = index => last(signature[merged]) + power
        else
            signature[merged += 1] = index => power
        end
    end
    return resize!(signature, merged)
end

"""
Record what `ProjectionProblem` needs from the expanded `terms`, or throw if they cannot be
projected.
"""
function scan_projection(terms::Vector{ExpandedTerm}, time, specs)
    scan = ProjectionScan(unwrap(Num(time)))
    targets = [scan_target(scan, ω, f) for (ω, f) in specs]
    addends = ScannedAddend[scan_addend(scan, term) for term in terms]
    return ScannedExpression(
        addends,
        scan.trig_factors,
        targets,
        scan.frequencies,
        scan.phases,
        scan.numeric_kind[],
    )
end

"""
The weights of the exponentials `exp(i k⋅atoms)` of a trig product, keyed by `k`. Keys are
stored packed in a flat `Vector{R}` of length `key_length * length(weights)` so convolution
and lookup avoid per-key vector allocations.
"""
struct Spectrum{R}
    key_length::Int
    keys::Vector{R}
    weights::Vector{Complex{R}}
end

Spectrum{R}(key_length::Int) where {R} = Spectrum{R}(key_length, R[], Complex{R}[])
Base.isempty(s::Spectrum) = isempty(s.weights)
Base.length(s::Spectrum) = length(s.weights)

@inline function _spectrum_key_eq(
    keys::Vector{R}, off::Int, key::AbstractVector{R}, n::Int
)::Bool where {R}
    @inbounds for j in 1:n
        keys[off + j] == key[j] || return false
    end
    return true
end

"Add the weight `w` at `key` to `spectrum`, merging it into an equal key."
function accumulate!(spectrum::Spectrum{R}, key::AbstractVector{R}, w::Complex{R}) where {R}
    n = spectrum.key_length
    keys = spectrum.keys
    weights = spectrum.weights
    @inbounds for i in eachindex(weights)
        if _spectrum_key_eq(keys, (i - 1) * n, key, n)
            weights[i] += w
            return spectrum
        end
    end
    @inbounds for j in 1:n
        push!(keys, key[j])
    end
    push!(weights, w)
    return spectrum
end

"A target with its frequency as a dense coefficient vector."
struct DenseTarget{R}
    kind::ProjectionKind
    frequency::Vector{R}
end

"The scanned expression with every numeric constant read into type `R`."
struct ProjectionProblem{R}
    addends::Vector{ScannedAddend}
    coefficients::Vector{R}
    factor_spectra::Vector{Spectrum{R}}
    targets::Vector{DenseTarget{R}}
    phase_atoms::Vector{SymbolicNode}
    key_length::Int
end

function dense_combination(::Type{R}, combination::AtomCombination, n::Int) where {R}
    vector = zeros(R, n)
    for (index, coefficient) in combination
        vector[index] =
            R <: Rational ? with_exact(R, coefficient) : with_const(R, coefficient)
    end
    return vector
end

function trig_spectrum(::Type{R}, factor::TrigFactor, nf::Int, np::Int) where {R}
    n = nf + np
    key = Vector{R}(undef, n)
    fill!(key, zero(R))
    @inbounds for (index, coefficient) in factor.argument.frequency
        key[index] = R <: Rational ? with_exact(R, coefficient) : with_const(R, coefficient)
    end
    @inbounds for (index, coefficient) in factor.argument.phase
        key[nf + index] =
            R <: Rational ? with_exact(R, coefficient) : with_const(R, coefficient)
    end
    half = one(R) / 2
    w₊, w₋ = if factor.sine
        Complex(zero(half), -half), Complex(zero(half), half)
    else
        Complex(half, zero(half)), Complex(half, zero(half))
    end
    spec = Spectrum{R}(n)
    sizehint!(spec.keys, 2 * n)
    sizehint!(spec.weights, 2)
    accumulate!(spec, key, w₊)
    @inbounds for j in 1:n
        key[j] = -key[j]
    end
    return accumulate!(spec, key, w₋)
end

function ProjectionProblem{R}(scanned::ScannedExpression) where {R}
    nf = length(scanned.frequencies.atoms)
    np = length(scanned.phases.atoms)
    coeffs = if R <: Rational
        R[with_exact(R, addend.coefficient) for addend in scanned.addends]
    else
        R[with_const(R, addend.coefficient) for addend in scanned.addends]
    end
    return ProjectionProblem{R}(
        scanned.addends,
        coeffs,
        [trig_spectrum(R, factor, nf, np) for factor in scanned.trig_factors],
        [
            DenseTarget{R}(target.kind, dense_combination(R, target.frequency, nf)) for
            target in scanned.targets
        ],
        scanned.phases.atoms,
        nf + np,
    )
end

@noinline _with_problem_typed(::Type{R}, f::F, scanned::ScannedExpression) where {R,F} =
    f(ProjectionProblem{R}(scanned))

@noinline function _with_problem_big(
    @nospecialize(f), scanned::ScannedExpression, inexact::Bool
)
    return if inexact
        Base.invokelatest(_with_problem_typed, BigFloat, f, scanned)
    else
        Base.invokelatest(_with_problem_typed, Rational{BigInt}, f, scanned)
    end
end

"""
    with_problem(f, scanned)

`f` applied to the `ProjectionProblem` of `scanned` in the number type its constants need.
The common machine-precision branches (`Rational{Int}` and `Float64`) stay statically
compiled; the rare arbitrary-precision branches (`Rational{BigInt}`, `BigFloat`) defer
compilation until needed so they do not bloat the package image.
"""
function with_problem(f::F, scanned::ScannedExpression) where {F}
    kind = scanned.numeric_kind
    if kind.big
        return _with_problem_big(f, scanned, kind.inexact)
    end
    kind.inexact && return _with_problem_typed(Float64, f, scanned)
    return _with_problem_typed(Rational{Int}, f, scanned)
end

"The constant `x`, with integer-valued rationals stored as integers."
symbolic_number(x::Real) = Const{NUM_VARTYPE}(x)
function symbolic_number(x::Rational)
    return Const{NUM_VARTYPE}(isone(denominator(x)) ? numerator(x) : x)
end

"`cosine * cos(φ) + sine * sin(φ)` for the phase `φ` numbered `phase`; phase 1 is zero."
struct PhaseContribution{R}
    phase::Int
    cosine::R
    sine::R
end

"""
Canonical phases, with `cos(φ)` and `sin(φ)` built once per phase. The atom
`SYMBOLIC_ONE`, if present, carries the numeric offset of a phase and is left out of the
canonical `order`.
"""
struct PhaseTable{R}
    index::Dict{Vector{R},Int}
    cosines::Vector{SymbolicNode}
    sines::Vector{SymbolicNode}
    atoms::Vector{SymbolicNode}
    order::Vector{Int}
end

function PhaseTable{R}(atoms::Vector{SymbolicNode}) where {R}
    symbolic = findall(atom -> !isequal(atom, SYMBOLIC_ONE), atoms)
    order = symbolic[sortperm(atoms[symbolic]; lt=SymbolicUtils.:<ₑ)]
    index = Dict(zeros(R, length(atoms)) => 1)
    return PhaseTable{R}(index, [SYMBOLIC_ONE], [SYMBOLIC_ZERO], atoms, order)
end

"The first nonzero symbolic coefficient of `phase` in the canonical order of its atoms."
function leading_coefficient(table::PhaseTable{R}, phase::AbstractVector{R}) where {R}
    @inbounds for i in table.order
        iszero(phase[i]) || return phase[i]
    end
    return zero(R)
end

"Build `cos(φ)` and `sin(φ)` for a canonical phase and return its number."
function add_phase!(table::PhaseTable{R}, phase::Vector{R}) where {R}
    if iszero(leading_coefficient(table, phase))
        push!(table.cosines, Const{NUM_VARTYPE}(cos(sum(phase))))
        push!(table.sines, Const{NUM_VARTYPE}(sin(sum(phase))))
    else
        terms = [
            symbolic_number(c) * atom for (c, atom) in zip(phase, table.atoms) if !iszero(c)
        ]
        angle = polynomial(terms)
        push!(table.cosines, cos(angle))
        push!(table.sines, sin(angle))
    end
    return table.index[phase] = length(table.cosines)
end

"""
Number `phase` after fixing its sign so that its first nonzero symbolic coefficient is
positive. Return the number and whether the sign was flipped, which negates `sin(φ)` and
leaves `cos(φ)`.
"""
function phase_index!(
    table::PhaseTable{R}, phase::AbstractVector{R}, scratch::Vector{R}
) where {R}
    flipped = leading_coefficient(table, phase) < 0
    if !flipped
        index = get(table.index, phase, 0)
        iszero(index) && (index = add_phase!(table, Vector{R}(phase)))
        return index, false
    end
    @inbounds for i in eachindex(phase, scratch)
        scratch[i] = -phase[i]
    end
    index = get(table.index, scratch, 0)
    iszero(index) && (index = add_phase!(table, copy(scratch)))
    return index, true
end

function convolve(
    a::Spectrum{R}, b::Spectrum{R}, scratch::Vector{R}=Vector{R}(undef, a.key_length)
) where {R}
    n = a.key_length
    (isempty(a) || isempty(b)) && return Spectrum{R}(n)
    la, lb = length(a), length(b)
    est = la * lb
    keys = sizehint!(R[], n * est)
    weights = sizehint!(Complex{R}[], est)
    product = Spectrum{R}(n, keys, weights)
    ak, aw = a.keys, a.weights
    bk, bw = b.keys, b.weights
    @inbounds for ia in 1:la
        offa = (ia - 1) * n
        wa = aw[ia]
        for ib in 1:lb
            offb = (ib - 1) * n
            for k in 1:n
                scratch[k] = ak[offa + k] + bk[offb + k]
            end
            accumulate!(product, scratch, wa * bw[ib])
        end
    end
    # Compact out zero-weight entries in place
    out = 0
    @inbounds for i in eachindex(weights)
        w = weights[i]
        iszero(w) && continue
        out += 1
        if out != i
            weights[out] = w
            off_src = (i - 1) * n
            off_dst = (out - 1) * n
            for k in 1:n
                keys[off_dst + k] = keys[off_src + k]
            end
        end
    end
    if out != length(weights)
        resize!(weights, out)
        resize!(keys, out * n)
    end
    return product
end

"Whether the frequency part of `key` equals `+ω` and `-ω`."
@inline function frequency_match(keys::Vector{R}, off::Int, ω::Vector{R}) where {R}
    plus = true
    minus = true
    @inbounds for i in eachindex(ω)
        ki = keys[off + i]
        ωi = ω[i]
        plus &= ki == ωi
        minus &= ki == -ωi
    end
    return plus, minus
end

"""
Coefficients of one target in the spectrum ``\\sum w e^{i(\\nu t + \\varphi)}``. With
``w = a + ib``, a term contributes
``\\mathrm{Re}(w e^{i\\varphi}) = a \\cos\\varphi - b \\sin\\varphi`` to the constant part
and to ``\\cos\\omega t`` when ``\\nu = \\pm\\omega``, and
``\\mp\\mathrm{Im}(w e^{i\\varphi}) = \\mp(a \\sin\\varphi + b \\cos\\varphi)`` to
``\\sin\\omega t`` when ``\\nu = \\pm\\omega``.
"""
function project_spectrum(
    spectrum::Spectrum{R}, target::DenseTarget{R}, phases::PhaseTable{R}
) where {R}
    nf = length(target.frequency)
    n = spectrum.key_length
    phase_buf = Vector{R}(undef, length(phases.atoms))
    totals = Dict{Int,Tuple{R,R}}()
    keys = spectrum.keys
    weights = spectrum.weights
    @inbounds for i in eachindex(weights)
        off = (i - 1) * n
        plus, minus = frequency_match(keys, off, target.frequency)
        plus | minus || continue
        w = weights[i]
        a, b = real(w), imag(w)
        α, β = if target.kind != SinePart
            (a, -b)
        elseif plus && minus
            (zero(R), zero(R))
        else
            plus ? (-b, -a) : (b, a)
        end
        index, flipped = phase_index!(
            phases, @view(keys[(off + nf + 1):(off + n)]), phase_buf
        )
        α₀, β₀ = get(totals, index, (zero(R), zero(R)))
        totals[index] = (α₀ + α, β₀ + (flipped ? -β : β))
    end
    contributions = PhaseContribution{R}[]
    for (index, (α, β)) in totals
        iszero(α) && iszero(β) || push!(contributions, PhaseContribution{R}(index, α, β))
    end
    return contributions
end

"The spectra of trig products already convolved, keyed by their signature."
const SpectrumCache{R} = Dict{Vector{Pair{Int,Int}},Spectrum{R}}

"""
The spectrum of the trig product `signature`. It is the spectrum of `signature` with one
power of its last factor removed, convolved with that factor; the shorter product is looked
up in `spectra` too, so signatures that share a prefix share its convolutions.
"""
function product_spectrum(
    problem::ProjectionProblem{R},
    signature::Vector{Pair{Int,Int}},
    spectra::SpectrumCache{R},
    scratch::Vector{R}=Vector{R}(undef, problem.key_length),
) where {R}
    if isempty(signature)
        return Spectrum{R}(
            problem.key_length, zeros(R, problem.key_length), Complex{R}[one(Complex{R})]
        )
    end
    cached = get(spectra, signature, nothing)
    cached !== nothing && return cached
    factor, power = last(signature)
    prefix = signature[1:(end - 1)]
    power > 1 && push!(prefix, factor => power - 1)
    spectrum = convolve(
        product_spectrum(problem, prefix, spectra, scratch),
        problem.factor_spectra[factor],
        scratch,
    )
    spectra[signature] = spectrum
    return spectrum
end

"Projections of the trig product `signature` onto every target."
function signature_contributions(
    problem::ProjectionProblem{R},
    signature::Vector{Pair{Int,Int}},
    phases::PhaseTable{R},
    spectra::SpectrumCache{R},
    scratch::Vector{R}=Vector{R}(undef, problem.key_length),
) where {R}
    spectrum = product_spectrum(problem, signature, spectra, scratch)
    return [project_spectrum(spectrum, target, phases) for target in problem.targets]
end

"""
The numeric weight of every term `rest * trig` of one numerator. Like terms are summed here,
in exact arithmetic, so each surviving term is built as an expression only once.
"""
const TermWeights{R} = OrderedDict{Tuple{Vector{SymbolicNode},SymbolicNode},R}

"""
The terms of one projected coefficient, grouped by the denominator of the addend they came
from. Unit-denominator terms go directly into `unit` without allocating an outer dictionary.
"""
mutable struct DenominatorGroups{R}
    unit::TermWeights{R}
    others::Union{Nothing,OrderedDict{SymbolicNode,TermWeights{R}}}
end
DenominatorGroups{R}() where {R} = DenominatorGroups{R}(TermWeights{R}(), nothing)

function push_term!(
    groups::DenominatorGroups{R}, weight::R, addend::ScannedAddend, trig::SymbolicNode
) where {R}
    iszero(weight) && return groups
    weights = if isequal(addend.denominator, SYMBOLIC_ONE)
        groups.unit
    else
        others = groups.others
        if others === nothing
            others = OrderedDict{SymbolicNode,TermWeights{R}}()
            groups.others = others
        end
        get!(TermWeights{R}, others, addend.denominator)
    end
    key = (addend.rest, trig)
    idx = OrderedCollections.ht_keyindex2(weights, key)
    if idx > 0
        @inbounds weights.vals[idx] += weight
    else
        OrderedCollections._setindex!(weights, weight, key, -idx)
    end
    return groups
end

"The sum of every group's numerator over its denominator."
function grouped_sum(groups::DenominatorGroups{R}) where {R}
    others = groups.others
    if others === nothing
        return isempty(groups.unit) ? SYMBOLIC_ZERO : weighted_sum(groups.unit)
    end
    fractions = SymbolicNode[]
    if !isempty(groups.unit)
        numerator = weighted_sum(groups.unit)
        isequal(numerator, SYMBOLIC_ZERO) || push!(fractions, numerator)
    end
    for (denominator, weights) in others
        numerator = weighted_sum(weights)
        isequal(numerator, SYMBOLIC_ZERO) && continue
        push!(fractions, numerator / denominator)
    end
    return polynomial(fractions)
end

@inline function _value_as(::Type{R}, @nospecialize(v))::R where {R}
    v isa R && return v
    v isa Int && return R(v)
    v isa BigInt && return R(v)
    return throw(ArgumentError("Unexpected weight value of type $(typeof(v))."))
end

"""
The sum `Σ weight * Π rest * trig` as one expression, built from its coefficient dictionary
with `SymbolicUtils.Add` rather than by adding a node per term. Keys that name the same
monomial, such as a phase factor kept in `rest` or in `trig`, have their weights summed.
"""
function weighted_sum(weights::TermWeights{R}) where {R}
    isempty(weights) && return SYMBOLIC_ZERO
    constant = zero(R)
    nw = length(weights)
    kh = Vector{UInt}(undef, nw)
    ks = Vector{SymbolicNode}(undef, nw)
    vs = Vector{Number}(undef, nw)
    n = 0
    @inbounds for ((rest, trig), weight) in weights
        iszero(weight) && continue
        key = monomial_node(rest, trig)
        if isequal(key, SYMBOLIC_ONE)
            constant += weight
        else
            n += 1
            ks[n] = key
            kh[n] = hash(key)::UInt
            vs[n] = number_value(weight)
        end
    end
    n == 0 && return Const{NUM_VARTYPE}(number_value(constant))
    if n < nw
        resize!(kh, n)
        resize!(ks, n)
        resize!(vs, n)
    end
    if n > 1
        _sort_vecdict_arrays!(kh, ks, vs)
        # Merge any duplicate monomials (only possible within equal-hash tie runs)
        has_hash_tie = false
        @inbounds for i in 2:n
            if kh[i] == kh[i - 1]
                has_hash_tie = true
                break
            end
        end
        if has_hash_tie
            out = 0
            i = 1
            @inbounds while i <= n
                h = kh[i]
                j = i + 1
                while j <= n && kh[j] == h
                    j += 1
                end
                if j - i == 1
                    out += 1
                    if out != i
                        kh[out] = h
                        ks[out] = ks[i]
                        vs[out] = vs[i]
                    end
                else
                    run_start = out + 1
                    for ii in i:(j - 1)
                        ki = ks[ii]
                        vi = _value_as(R, vs[ii])
                        merged = false
                        for jj in run_start:out
                            if isequal(ks[jj], ki)
                                updated = _value_as(R, vs[jj]) + vi
                                vs[jj] = number_value(updated)
                                merged = true
                                break
                            end
                        end
                        if !merged
                            out += 1
                            kh[out] = h
                            ks[out] = ki
                            vs[out] = number_value(vi)
                        end
                    end
                end
                i = j
            end
            # Drop any entries that cancelled to zero during tie-run merging
            kept = 0
            @inbounds for idx in 1:out
                iszero(_value_as(R, vs[idx])) && continue
                kept += 1
                if kept != idx
                    kh[kept] = kh[idx]
                    ks[kept] = ks[idx]
                    vs[kept] = vs[idx]
                end
            end
            if kept != n
                resize!(kh, kept)
                resize!(ks, kept)
                resize!(vs, kept)
            end
        end
    end
    return SymbolicUtils.Add{NUM_VARTYPE}(
        number_value(constant), SymbolicUtils.ACDict{NUM_VARTYPE}(kh, ks, vs); type=Real
    )
end

"""
The monomial `Π rest * trig` with unit coefficient. Plain atoms go straight into the power
dictionary of `SymbolicUtils.Mul`; a factor that is itself a power, such as `x^(1//2)`, has
to merge its exponent with any other power of the same base, which `mul_worker` does.
"""
function monomial_node(rest::Vector{SymbolicNode}, trig::SymbolicNode)
    has_trig = !isequal(trig, SYMBOLIC_ONE)
    nr = length(rest)
    n = nr + (has_trig ? 1 : 0)
    n == 0 && return SYMBOLIC_ONE
    if n == 1
        return has_trig ? trig : @inbounds(rest[1])
    end
    needs_worker = has_trig && !isequal(last(base_exponent(trig)), SYMBOLIC_ONE)
    if !needs_worker
        @inbounds for factor in rest
            if !isequal(last(base_exponent(factor)), SYMBOLIC_ONE)
                needs_worker = true
                break
            end
        end
    end
    if needs_worker
        factors = has_trig ? SymbolicNode[rest; trig] : copy(rest)
        return mul_worker(NUM_VARTYPE, factors)
    end
    if n == 2
        @inbounds f1 = rest[1]
        f2 = has_trig ? trig : @inbounds(rest[2])
        isequal(f1, f2) && return f1^2
        h1 = hash(f1)::UInt
        h2 = hash(f2)::UInt
        if h1 <= h2
            kh = UInt[h1, h2]
            ks = SymbolicNode[f1, f2]
        else
            kh = UInt[h2, h1]
            ks = SymbolicNode[f2, f1]
        end
        return SymbolicUtils.Mul{NUM_VARTYPE}(
            1, SymbolicUtils.ACDict{NUM_VARTYPE}(kh, ks, Number[1, 1]); type=Real
        )
    end
    # Fast path when all factors in `rest` are identical (e.g. a^3 or a^2 * cos(2θ)).
    if nr >= 2
        @inbounds f0 = rest[1]
        all_same = true
        @inbounds for i in 2:nr
            if !isequal(rest[i], f0)
                all_same = false
                break
            end
        end
        if all_same
            if !has_trig
                return f0^nr
            elseif isequal(trig, f0)
                return f0^(nr + 1)
            else
                h1 = hash(f0)::UInt
                h2 = hash(trig)::UInt
                if h1 <= h2
                    kh = UInt[h1, h2]
                    ks = SymbolicNode[f0, trig]
                    vs = Number[nr, 1]
                else
                    kh = UInt[h2, h1]
                    ks = SymbolicNode[trig, f0]
                    vs = Number[1, nr]
                end
                return SymbolicUtils.Mul{NUM_VARTYPE}(
                    1, SymbolicUtils.ACDict{NUM_VARTYPE}(kh, ks, vs); type=Real
                )
            end
        end
    end
    # `rest` is already sorted by `hash` in `scan_addend`. Deduplicate in a single linear pass
    # and insert `trig` at its sorted hash position.
    kh = Vector{UInt}(undef, n)
    ks = Vector{SymbolicNode}(undef, n)
    vs = Vector{Number}(undef, n)
    len = 0
    @inbounds for i in 1:nr
        f = rest[i]
        hf = hash(f)::UInt
        merged = false
        j = len
        while j >= 1 && kh[j] == hf
            if isequal(ks[j], f)
                vs[j] = (vs[j]::Int) + 1
                merged = true
                break
            end
            j -= 1
        end
        if !merged
            len += 1
            kh[len] = hf
            ks[len] = f
            vs[len] = 1
        end
    end
    if has_trig
        ht = hash(trig)::UInt
        pos = len + 1
        merged = false
        @inbounds for j in 1:len
            hj = kh[j]
            if hj == ht && isequal(ks[j], trig)
                vs[j] = (vs[j]::Int) + 1
                merged = true
                break
            elseif hj > ht
                pos = j
                break
            end
        end
        if !merged
            len += 1
            @inbounds for j in len:-1:(pos + 1)
                kh[j] = kh[j - 1]
                ks[j] = ks[j - 1]
                vs[j] = vs[j - 1]
            end
            @inbounds kh[pos] = ht
            @inbounds ks[pos] = trig
            @inbounds vs[pos] = 1
        end
    end
    if len == 1
        return @inbounds(ks[1])^(@inbounds(vs[1])::Int)
    end
    if len < n
        resize!(kh, len)
        resize!(ks, len)
        resize!(vs, len)
    end
    return SymbolicUtils.Mul{NUM_VARTYPE}(
        1, SymbolicUtils.ACDict{NUM_VARTYPE}(kh, ks, vs); type=Real
    )
end

"The coefficient of every target of `problem`."
function project(problem::ProjectionProblem{R}) where {R}
    terms = [DenominatorGroups{R}() for _ in problem.targets]
    phases = PhaseTable{R}(problem.phase_atoms)
    cache = Dict{Vector{Pair{Int,Int}},Vector{Vector{PhaseContribution{R}}}}()
    spectra = SpectrumCache{R}()
    scratch = Vector{R}(undef, problem.key_length)
    for (addend, c) in zip(problem.addends, problem.coefficients)
        projected = get!(cache, addend.signature) do
            return signature_contributions(
                problem, addend.signature, phases, spectra, scratch
            )
        end
        for (target_terms, contributions) in zip(terms, projected), q in contributions
            push_term!(target_terms, c * q.cosine, addend, phases.cosines[q.phase])
            q.phase == 1 && continue
            push_term!(target_terms, c * q.sine, addend, phases.sines[q.phase])
        end
    end
    return SymbolicNode[grouped_sum(groups) for groups in terms]
end

"""
    fourier_terms(x, t, specs)

Coefficients of `f(ω*t)` in `x` for every `(ω, f)` pair in `specs`, where each `f` is
`cos` or `sin`. The pair `(0, cos)` selects the time-independent part.

`x` must be polynomial in `cos` and `sin` of arguments linear in `t`, with real
coefficients and `t` entering nowhere else; denominators must be free of `t`. Phases such
as `cos(ωt + ψ)` are allowed and produce `cos(ψ)` and `sin(ψ)` factors. Throws an
`ArgumentError` otherwise, since such inputs have no finite Fourier series.

The coefficients are read off the exact exponential spectrum of each expanded addend,
which is built once for every distinct trig product in `x`.
"""
function fourier_terms(x, t, specs)
    scanned = scan_projection(expanded_terms(unwrap(Num(x))), t, specs)
    raw = with_problem(project, scanned)::Vector{SymbolicNode}
    return Num[Num(term) for term in raw]
end

function fourier_terms(x::Complex{Num}, t, specs)
    isequal(x.im, 0) ||
        throw(ArgumentError("Fourier projection requires a real expression, found $x."))
    return fourier_terms(x.re, t, specs)
end

function fourier_terms(x::Equation, t, specs)
    lhs = fourier_terms(x.lhs, t, specs)
    rhs = fourier_terms(x.rhs, t, specs)
    return [Equation(l, r) for (l, r) in zip(lhs, rhs)]
end

"One harmonic of a Fourier series: `cosine * cos(frequency * t) + sine * sin(frequency * t)`."
struct FourierComponent
    frequency::Num
    cosine::Num
    sine::Num
end

"""
The first nonzero entry of the frequency vector `ν`, whose sign fixes the canonical sign of
the harmonic: `cos` is even and `sin` odd, so `-ν` is folded onto `ν`.
"""
function leading_entry(ν::AbstractVector{R}) where {R}
    for value in ν
        iszero(value) || return value
    end
    return zero(R)
end

"Pre-folded harmonic contributions of one trig signature for `series!`."
struct SeriesContribution{R}
    frequency::Vector{R}
    is_zero_freq::Bool
    phase::Int
    cos_cos::R
    cos_sin::R
    sin_cos::R
    sin_sin::R
end

function signature_series(
    problem::ProjectionProblem{R},
    signature::Vector{Pair{Int,Int}},
    phases::PhaseTable{R},
    spectra::SpectrumCache{R},
    nf::Int,
    freq_buf::Vector{R},
    phase_buf::Vector{R},
    scratch::Vector{R}=Vector{R}(undef, problem.key_length),
) where {R}
    spectrum = product_spectrum(problem, signature, spectra, scratch)
    n = spectrum.key_length
    keys = spectrum.keys
    weights = spectrum.weights
    nspec = length(weights)
    est = cld(nspec, 2)
    freqs = sizehint!(Vector{R}[], est)
    phase_ids = sizehint!(Int[], est)
    acc = sizehint!(NTuple{4,R}[], est)
    z = zero(R)
    @inbounds for idx in 1:nspec
        off = (idx - 1) * n
        ν_view = @view keys[(off + 1):(off + nf)]
        folded = leading_entry(ν_view) < 0
        if folded
            for i in 1:nf
                freq_buf[i] = -ν_view[i]
            end
        else
            for i in 1:nf
                freq_buf[i] = ν_view[i]
            end
        end
        index, flipped = phase_index!(
            phases, @view(keys[(off + nf + 1):(off + n)]), phase_buf
        )
        w = weights[idx]
        a, b = real(w), imag(w)
        s = flipped ? -one(R) : one(R)
        is_zero_f = iszero(freq_buf)
        sign = folded ? one(R) : -one(R)
        cc = a
        cs = index == 1 ? z : -b * s
        sc = is_zero_f ? z : sign * b
        ss = (is_zero_f || index == 1) ? z : sign * a * s
        slot = 0
        for j in eachindex(phase_ids)
            if phase_ids[j] == index && freqs[j] == freq_buf
                slot = j
                break
            end
        end
        if slot == 0
            push!(freqs, copy(freq_buf))
            push!(phase_ids, index)
            push!(acc, (cc, cs, sc, ss))
        else
            prev = acc[slot]
            acc[slot] = (prev[1] + cc, prev[2] + cs, prev[3] + sc, prev[4] + ss)
        end
    end
    contributions = SeriesContribution{R}[]
    sizehint!(contributions, length(acc))
    @inbounds for i in eachindex(acc)
        cc, cs, sc, ss = acc[i]
        (iszero(cc) && iszero(cs) && iszero(sc) && iszero(ss)) && continue
        ν = freqs[i]
        push!(
            contributions, SeriesContribution{R}(ν, iszero(ν), phase_ids[i], cc, cs, sc, ss)
        )
    end
    return contributions
end

"""
Accumulate every harmonic of `problem` into `cosines` and `sines`, keyed by the canonical
frequency vector.

A spectral term ``w e^{i(\\nu t + \\varphi)}`` with ``w = a + ib`` contributes its real part
``(a \\cos\\varphi - b \\sin\\varphi) \\cos\\nu t - (a \\sin\\varphi + b \\cos\\varphi) \\sin\\nu t``.
The spectrum of a real expression pairs every term with its conjugate, so summing real parts
over all terms gives the series. Folding ``\\nu < 0`` onto ``-\\nu`` flips the sign of the
sine part.
"""
function series!(
    cosines::Dict{Vector{R},DenominatorGroups{R}},
    sines::Dict{Vector{R},DenominatorGroups{R}},
    problem::ProjectionProblem{R},
    nf::Int,
) where {R}
    phases = PhaseTable{R}(problem.phase_atoms)
    spectra = SpectrumCache{R}()
    cache = Dict{Vector{Pair{Int,Int}},Vector{SeriesContribution{R}}}()
    freq_buf = Vector{R}(undef, nf)
    phase_buf = Vector{R}(undef, length(phases.atoms))
    scratch = Vector{R}(undef, problem.key_length)
    for (addend, c) in zip(problem.addends, problem.coefficients)
        contributions = get!(cache, addend.signature) do
            return signature_series(
                problem, addend.signature, phases, spectra, nf, freq_buf, phase_buf, scratch
            )
        end
        for q in contributions
            if !iszero(q.cos_cos) || !iszero(q.cos_sin)
                cosine = get!(DenominatorGroups{R}, cosines, q.frequency)
                iszero(q.cos_cos) ||
                    push_term!(cosine, c * q.cos_cos, addend, phases.cosines[q.phase])
                iszero(q.cos_sin) ||
                    push_term!(cosine, c * q.cos_sin, addend, phases.sines[q.phase])
            end
            if !q.is_zero_freq && (!iszero(q.sin_cos) || !iszero(q.sin_sin))
                sine = get!(DenominatorGroups{R}, sines, q.frequency)
                iszero(q.sin_cos) ||
                    push_term!(sine, c * q.sin_cos, addend, phases.cosines[q.phase])
                iszero(q.sin_sin) ||
                    push_term!(sine, c * q.sin_sin, addend, phases.sines[q.phase])
            end
        end
    end
    return cosines, sines
end

"The frequency `Σ ν_i atom_i` of a harmonic."
function frequency_expression(ν::AbstractVector{<:Real}, atoms::Vector{SymbolicNode})
    return polynomial(
        SymbolicNode[
            symbolic_number(value) * atom for
            (value, atom) in zip(ν, atoms) if !iszero(value)
        ],
    )
end

"""
    fourier_series(x, t)

The Fourier series of `x` in `t`, as one [`FourierComponent`](@ref) per harmonic present.
The time-independent part comes first, at frequency zero with a zero sine, followed by the
harmonics in increasing order of their frequency vectors. Harmonics whose coefficients
cancel are dropped.

`x` must satisfy the same conditions as for [`fourier_terms`](@ref).
"""
fourier_series(x, t) = expanded_fourier_series(expanded_terms(unwrap(Num(x))), t)

"[`fourier_series`](@ref) of the expanded `terms`."
function expanded_fourier_series(terms::Vector{ExpandedTerm}, t)
    scanned = scan_projection(terms, t, Tuple{Num,typeof(cos)}[])
    atoms = scanned.frequencies.atoms
    return with_problem(
        problem -> fourier_series(problem, atoms), scanned
    )::Vector{FourierComponent}
end

function fourier_series(
    problem::ProjectionProblem{R}, frequency_atoms::Vector{SymbolicNode}
) where {R}
    nf = length(frequency_atoms)
    cosines = Dict{Vector{R},DenominatorGroups{R}}()
    sines = Dict{Vector{R},DenominatorGroups{R}}()
    series!(cosines, sines, problem, nf)
    keys_sorted = sort!(collect(union(keys(cosines), keys(sines))))
    components = FourierComponent[]
    ordered = vcat(filter(iszero, keys_sorted), filter(!iszero, keys_sorted))
    for ν in ordered
        cg = get(cosines, ν, nothing)
        sg = get(sines, ν, nothing)
        cosine = cg === nothing ? Num(SYMBOLIC_ZERO) : Num(grouped_sum(cg))
        sine = sg === nothing ? Num(SYMBOLIC_ZERO) : Num(grouped_sum(sg))
        isequal(cosine, 0) && isequal(sine, 0) && continue
        push!(
            components,
            FourierComponent(Num(frequency_expression(ν, frequency_atoms)), cosine, sine),
        )
    end
    return components
end

"""
    fourier_cos_term(x, ω, t)

Coefficient of `cos(ω*t)` in `x`; `ω = 0` gives the time-independent part.
See [`fourier_terms`](@ref) for the admissible inputs.
"""
fourier_cos_term(x, ω, t) = only(fourier_terms(x, t, [(ω, cos)]))

"""
    fourier_sin_term(x, ω, t)

Coefficient of `sin(ω*t)` in `x`. See [`fourier_terms`](@ref) for the admissible inputs.
"""
fourier_sin_term(x, ω, t) = only(fourier_terms(x, t, [(ω, sin)]))
