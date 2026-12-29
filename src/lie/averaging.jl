### Averaging ###

"""
$(TYPEDSIGNATURES)

The autonomous slow flow of ``\\dot u = f(u, t)``, with ``f`` = `field`, to the given
`order`, by Hori-Deprit averaging.

The flow is the vector field ``X = \\partial_t + \\varepsilon X_1`` with ``X_1 = f``, and
the generator of the near-identity transformation is
``W = \\sum_n \\varepsilon^{n-1} W_n / (n-1)!``. Deprit's triangle

```math
T_{k,j} = T_{k-1,j+1} + \\sum_m \\binom{j}{m} L_{W_{m+1}} T_{k-1,j-m} \\,, \\qquad T_{0,j} = X_j \\,,
```

with the Lie derivative ``L_W Z = DW \\cdot Z - DZ \\cdot W`` and
``L_W \\partial_t = \\partial_t W``, gives the transformed field
``\\sum_n \\varepsilon^n T_{n,0} / n!``. Only ``T_{1,n-1}`` contains ``W_n``, through
``\\partial_t W_n``, and it passes unchanged into every ``T_{k,n-k}``. Without it,
``T_{n,0}`` is the known part ``K_n``, and the homological equation
``\\partial_t W_n = g_n - K_n`` makes ``T_{n,0} = g_n`` autonomous.

The variables marked `reflected` change sign in the result, ``v_i \\to -v_i`` in the
averaged flow as in its time derivatives.

Every field is held by its Fourier coefficients in `t`, which are sparse Laurent
polynomials over the factors of the coefficients of `field`, with packed exponents.
Denominators, the frequencies and those of `field`, enter as negative powers, or as atoms
standing for their inverses if they are not monomials. The recursion thus only multiplies,
adds and differentiates polynomials; Symbolics reads `field` and writes the result.
"""
function lie_transform_average(
    field::Vector{Num},
    variables::Vector{Num},
    t::Num,
    order::Int;
    reflected::Vector{Bool}=fill(false, length(variables)),
)
    return first(
        lie_transform(
            field, variables, t, order, reflected, FourierComponent[], Int[], Int[]
        ),
    )
end

"""
$(TYPEDSIGNATURES)

The averaged flow of [`lie_transform_average`](@ref), and the natural variables in terms of
the averaged variables. Each natural variable is ``\\sum_r c_r u_{s_r}``, with ``c_r`` =
`carriers[r]` and ``s_r`` = `sources[r]`, over the read-outs ``r`` with `natural[r]` its
index, such as
``u \\cos\\omega t - v \\sin\\omega t``, in the variables ``u_j`` before the near-identity
transformation. These follow from the averaged ones by Deprit's triangle for the identity,
``u = \\sum_n F_{n,0} / n!`` with ``F_{0,0} = u``, ``F_{0,j} = 0`` and the Lie derivative
``L_W F = -DF \\cdot W`` of a function, as one [`FourierComponent`](@ref) per harmonic.
"""
function lie_transform(
    field::Vector{Num},
    variables::Vector{Num},
    t::Num,
    order::Int,
    reflected::Vector{Bool},
    carriers::Vector{FourierComponent},
    natural::Vector{Int},
    sources::Vector{Int},
)
    series = [fourier_series(component, t) for component in field]
    return lie_transform(
        series,
        variables,
        order,
        reflected,
        carriers,
        natural,
        sources,
        coefficient_type(series),
    )
end

@enum FieldTransformKind::UInt8 begin
    DirectField = 0
    RealVanDerPolSine = 1
    RealVanDerPolCosine = 2
    ComplexVanDerPolReal = 3
    ComplexVanDerPolImag = 4
end

"""
Describes how a field component is formed from pre-computed Fourier series in `raw_series`:
- `DirectField`: direct (`raw_series[primary_source]`)
- `RealVanDerPolSine`: `-raw_series[primary_source] * sin(ωt) / ω`
- `RealVanDerPolCosine`: `-raw_series[primary_source] * cos(ωt) / ω`
- `ComplexVanDerPolReal`: `raw_series[primary_source] * cos(ωt) - raw_series[secondary_source] * sin(ωt)`
- `ComplexVanDerPolImag`: `raw_series[primary_source] * sin(ωt) + raw_series[secondary_source] * cos(ωt)`
"""
struct FieldTransform
    kind::FieldTransformKind
    primary_source::Int
    secondary_source::Int
    frequency::Num
end

const HarmonicTerms{C} = Tuple{
    FrequencyKey,Vector{Tuple{SparseMonomial,C}},Vector{Tuple{SparseMonomial,C}}
}
const TransformData{C} = Tuple{FrequencyKey,Bool,C,SparseMonomial}

struct PreparedLieInputs{C}
    basis::FrequencyBasis
    atoms::AtomTable
    input::Vector{Vector{HarmonicTerms{C}}}
    carrier_input::Vector{HarmonicTerms{C}}
    sparse_inverses::Dict{FrequencyKey,Tuple{C,SparseMonomial}}
    transforms::Vector{FieldTransform}
    transform_data::Vector{TransformData{C}}
end

function prepare_lie_inputs(
    series::Vector{Vector{FourierComponent}},
    variables::Vector{Num},
    order::Int,
    carriers::Vector{FourierComponent},
    ::Type{C},
    transforms::Vector{FieldTransform}=FieldTransform[],
) where {C}
    extra_freqs = FourierComponent[
        FourierComponent(tr.frequency, Num(0), Num(0)) for
        tr in transforms if tr.kind != DirectField
    ]
    basis = FrequencyBasis(
        isempty(extra_freqs) ? [series; [carriers]] : [series; [carriers]; [extra_freqs]]
    )
    atoms = AtomTable(variables)
    # every atom is registered before the exponents are packed
    input = [
        HarmonicTerms{C}[
            (
                frequency_key(basis, c.frequency),
                sparse_terms!(atoms, C, c.cosine),
                sparse_terms!(atoms, C, c.sine),
            ) for c in components
        ] for components in series
    ]
    carrier_input = HarmonicTerms{C}[
        (
            frequency_key(basis, c.frequency),
            sparse_terms!(atoms, C, c.cosine),
            sparse_terms!(atoms, C, c.sine),
        ) for c in carriers
    ]
    transform_data = TransformData{C}[]
    keys = FrequencyKey[]
    if isempty(transforms)
        for components in input, (key, _, _) in components
            push!(keys, first(canonical(key)))
        end
    else
        sizehint!(transform_data, length(transforms))
        inv_cache = Dict{Num,Tuple{C,SparseMonomial}}()
        for tr in transforms
            if tr.kind == DirectField
                push!(transform_data, (zero_key(basis), false, one(C), SparseMonomial()))
                for (key, _, _) in input[tr.primary_source]
                    push!(keys, first(canonical(key)))
                end
            else
                ckey, flipped = canonical(frequency_key(basis, tr.frequency))
                c_inv, m_inv =
                    if tr.kind == RealVanDerPolSine || tr.kind == RealVanDerPolCosine
                        get!(inv_cache, tr.frequency) do
                            return sparse_inverse!(atoms, C, tr.frequency)
                        end
                    else
                        (one(C), SparseMonomial())
                    end
                push!(transform_data, (ckey, flipped, c_inv, m_inv))
                for (key, _, _) in input[tr.primary_source]
                    push!(keys, first(canonical(key + ckey)))
                    push!(keys, first(canonical(key - ckey)))
                end
                if tr.secondary_source > 0
                    for (key, _, _) in input[tr.secondary_source]
                        push!(keys, first(canonical(key + ckey)))
                        push!(keys, first(canonical(key - ckey)))
                    end
                end
            end
        end
    end
    unique!(keys)
    sparse_inverses = if order > 1
        Dict{FrequencyKey,Tuple{C,SparseMonomial}}(
            key => sparse_inverse!(atoms, C, frequency(basis, key)) for
            key in reachable_frequencies(keys, order - 1) if !all(iszero, key)
        )
    else
        Dict{FrequencyKey,Tuple{C,SparseMonomial}}()
    end
    return PreparedLieInputs{C}(
        basis, atoms, input, carrier_input, sparse_inverses, transforms, transform_data
    )
end

function dispatch_average_packed(
    prepared::PreparedLieInputs,
    order::Int,
    reflected::Vector{Bool},
    natural::Vector{Int},
    sources::Vector{Int},
)
    W = words_for(prepared.atoms)
    return if W == 4
        average_packed(Val(4), prepared, order, reflected, natural, sources)
    else
        average_packed(Val(W), prepared, order, reflected, natural, sources)
    end
end

function lie_transform(
    series::Vector{Vector{FourierComponent}},
    variables::Vector{Num},
    order::Int,
    reflected::Vector{Bool},
    carriers::Vector{FourierComponent},
    natural::Vector{Int},
    sources::Vector{Int},
    ::Type{C},
    transforms::Vector{FieldTransform}=FieldTransform[],
) where {C}
    prepared = prepare_lie_inputs(series, variables, order, carriers, C, transforms)
    return dispatch_average_packed(prepared, order, reflected, natural, sources)
end

"""
Whether all probes in `all_probes` enter `prepared` only with nonnegative integer powers
and outside compound denominators, so first-order probes can be tracked in packed
polynomial arithmetic.
"""
function probes_admit_packed_tracking(
    prepared::PreparedLieInputs, all_probes::Vector{Num}
)::Bool
    atoms = prepared.atoms
    for denom in values(atoms.denominators)
        any(ξ -> QuestBase.occurs_in(ξ, denom), all_probes) && return false
    end
    all_probe_atoms = Int[atoms.index[ξ] for ξ in all_probes if haskey(atoms.index, ξ)]
    isempty(all_probe_atoms) && return true
    for (_, m) in values(prepared.sparse_inverses), (i, _) in m
        i in all_probe_atoms && return false
    end
    for (_, _, _, m) in prepared.transform_data, (i, _) in m
        i in all_probe_atoms && return false
    end
    for components in prepared.input, (_, cos_t, sin_t) in components
        for (m, _) in cos_t, (i, e) in m
            e < 0 && i in all_probe_atoms && return false
        end
        for (m, _) in sin_t, (i, e) in m
            e < 0 && i in all_probe_atoms && return false
        end
    end
    return true
end

function dispatch_average_packed_probed(
    prepared::PreparedLieInputs,
    order::Int,
    reflected::Vector{Bool},
    natural::Vector{Int},
    sources::Vector{Int},
    probe_atom_for_var::Vector{Int},
    all_probe_atoms::Vector{Int},
)
    W = words_for(prepared.atoms)
    return if W == 4
        average_packed_probed(
            Val(4),
            prepared,
            order,
            reflected,
            natural,
            sources,
            probe_atom_for_var,
            all_probe_atoms,
        )
    else
        average_packed_probed(
            Val(W),
            prepared,
            order,
            reflected,
            natural,
            sources,
            probe_atom_for_var,
            all_probe_atoms,
        )
    end
end

function build_trig_carrier(
    ::Type{P},
    key::FrequencyKey,
    flipped::Bool,
    weight::C,
    factor::PackedMonomial{W},
    is_cos::Bool,
) where {C,W,P<:Polynomial{C,W}}
    s = Spectrum{P}()
    if is_cos
        p = P()
        p.terms[factor] = weight
        s.cosines[key] = p
    elseif !all(iszero, key)
        p = P()
        p.terms[factor] = flipped ? -weight : weight
        s.sines[key] = p
    end
    return s
end

function deprit_recursion(
    ::Val{W},
    prepared::PreparedLieInputs{C},
    order::Int,
    reflected::Vector{Bool},
    natural::Vector{Int},
    sources::Vector{Int},
    probe_filter::ProbeFilter,
) where {C,W}
    P = Polynomial{C,W}
    basis = prepared.basis
    atoms = prepared.atoms
    input = prepared.input
    carrier_input = prepared.carrier_input
    transforms = prepared.transforms
    transform_data = prepared.transform_data
    variable_atoms = [variable_index(atoms, j) for j in eachindex(atoms.variables)]
    inverses = Dict{FrequencyKey,Tuple{C,PackedMonomial{W}}}(
        key => (c, pack(Val(W), m)) for (key, (c, m)) in prepared.sparse_inverses
    )
    function make_poly(terms::Vector{Tuple{SparseMonomial,C}})
        p = P()
        for (m, c) in terms
            pm = pack(Val(W), m)
            exceeds_probe_order(pm, probe_filter) && continue
            add_term!(p, pm, c)
        end
        return p
    end
    raw_specs = map(input) do harmonics
        spectrum = Spectrum{P}()
        for (key, cosine, sine) in harmonics
            ckey, flipped = canonical(key)
            isempty(cosine) ||
                add!(coefficient!(spectrum.cosines, ckey), make_poly(cosine), one(C))
            if !isempty(sine) && !all(iszero, ckey)
                add!(
                    coefficient!(spectrum.sines, ckey),
                    make_poly(sine),
                    flipped ? -one(C) : one(C),
                )
            end
        end
        return spectrum
    end
    components = if isempty(transforms)
        raw_specs
    else
        id_mon = ntuple(_ -> BIAS_WORD, Val(W))
        out = Vector{Spectrum{P}}(undef, length(transforms))
        for (i, tr) in enumerate(transforms)
            if tr.kind == DirectField
                out[i] = raw_specs[tr.primary_source]
            elseif tr.kind == RealVanDerPolSine || tr.kind == RealVanDerPolCosine
                ckey, flipped, c_inv, m_inv = transform_data[i]
                car = build_trig_carrier(
                    P,
                    ckey,
                    flipped,
                    -c_inv,
                    pack(Val(W), m_inv),
                    tr.kind == RealVanDerPolCosine,
                )
                out[i] = add_product!(
                    Spectrum{P}(),
                    raw_specs[tr.primary_source],
                    car,
                    one(C),
                    probe_filter,
                )
            else
                ckey, flipped, _, _ = transform_data[i]
                is_real_part = tr.kind == ComplexVanDerPolReal
                primary_car = build_trig_carrier(
                    P, ckey, flipped, one(C), id_mon, is_real_part
                )
                secondary_car = build_trig_carrier(
                    P,
                    ckey,
                    flipped,
                    is_real_part ? -one(C) : one(C),
                    id_mon,
                    !is_real_part,
                )
                s = Spectrum{P}()
                add_product!(
                    s, raw_specs[tr.primary_source], primary_car, one(C), probe_filter
                )
                add_product!(
                    s,
                    raw_specs[tr.secondary_source],
                    secondary_car,
                    one(C),
                    probe_filter,
                )
                out[i] = s
            end
        end
        out
    end
    ncomp = length(components)
    first_order = SpectralField(components, variable_atoms, order > 1)
    empty_field = SpectralField([Spectrum{P}() for _ in 1:ncomp], variable_atoms, false)

    triangle = Dict{Tuple{Int,Int},SpectralField{P}}()
    for j in 1:order
        triangle[(0, j)] = j == 1 ? first_order : empty_field
    end
    generators = SpectralField{P}[]
    averages = Vector{P}[]
    zero = zero_key(basis)
    for n in 1:order
        if n == order
            if order == 1
                avg_n = P[
                    mean_value(component, basis) for component in first_order.components
                ]
            else
                avg_n = P[P() for _ in 1:ncomp]
                for k in 1:order
                    j = order - k
                    for m in 0:(j - (k == 1))
                        lower = triangle[(k - 1, j - m)]
                        is_zero(lower) && continue
                        add_lie_derivative_mean!(
                            avg_n,
                            C(binomial(j, m)),
                            generators[m + 1],
                            lower,
                            zero,
                            probe_filter,
                        )
                    end
                end
            end
            push!(averages, avg_n)
            break
        end
        for k in 1:n
            j = n - k
            entry = map(copy, triangle[(k - 1, j + 1)].components)
            for m in 0:(j - (k == 1))
                lower = triangle[(k - 1, j - m)]
                is_zero(lower) && continue
                add_lie_derivative!(
                    entry, C(binomial(j, m)), generators[m + 1], lower, probe_filter
                )
            end
            triangle[(k, j)] = SpectralField(entry, variable_atoms, false)
        end
        known = triangle[(n, 0)]
        avg_n = P[mean_value(component, basis) for component in known.components]
        push!(averages, avg_n)
        push!(generators, homological_generator(known, inverses, variable_atoms))
        for k in 1:(n - 1)
            entry = triangle[(k, n - k)].components
            for (spectrum, oscillating) in zip(entry, known.components)
                add_oscillations!(spectrum, oscillating, -one(C))
            end
            triangle[(k, n - k)] = SpectralField(entry, variable_atoms, true)
        end
        mean_entry = Spectrum{P}[
            let s = Spectrum{P}()
                isempty(avg_p) || (s.cosines[zero] = copy(avg_p))
                s
            end for avg_p in avg_n
        ]
        triangle[(n, 0)] = SpectralField(mean_entry, variable_atoms, true)
    end
    reflected_atoms = [variable_atoms[j] for j in eachindex(variable_atoms) if reflected[j]]
    isempty(natural) && return averages, reflected_atoms, Spectrum{P}[]

    identity = map(variable_atoms) do atom
        spectrum = Spectrum{P}()
        spectrum.cosines[zero] = P([(SparseMonomial([atom => 1]), one(C))])
        return spectrum
    end
    functions = Dict{Tuple{Int,Int},SpectralField{P}}(
        (0, 0) => SpectralField(identity, variable_atoms, order > 1)
    )
    empty_function = SpectralField([Spectrum{P}() for _ in 1:ncomp], variable_atoms, true)
    for j in 1:(order - 1)
        functions[(0, j)] = empty_function
    end
    for n in 1:(order - 2), k in 1:n
        j = n - k
        entry = map(copy, functions[(k - 1, j + 1)].components)
        for m in 0:j
            lower = functions[(k - 1, j - m)]
            is_zero(lower) && continue
            for i in eachindex(entry), l in eachindex(lower.components)
                add_product!(
                    entry[i],
                    lower.jacobian[i, l],
                    generators[m + 1].components[l],
                    -C(binomial(j, m)),
                    probe_filter,
                )
            end
        end
        functions[(k, j)] = SpectralField(entry, variable_atoms, true)
    end
    last_func = if order >= 2
        entry = [Spectrum{P}() for _ in 1:ncomp]
        for k in 1:(order - 1)
            j = (order - 1) - k
            for m in 0:j
                lower = functions[(k - 1, j - m)]
                is_zero(lower) && continue
                w = -C(binomial(j, m))
                for i in eachindex(entry), l in eachindex(lower.components)
                    add_product!(
                        entry[i],
                        lower.jacobian[i, l],
                        generators[m + 1].components[l],
                        w,
                        probe_filter,
                    )
                end
            end
        end
        foreach(prune!, entry)
        entry
    else
        Spectrum{P}[]
    end
    original = map(1:ncomp) do i
        spectrum = Spectrum{P}()
        for n in 0:(order - 1)
            comp = if n == order - 1 && order >= 2
                last_func[i]
            else
                functions[(n, 0)].components[i]
            end
            w = inv(C(factorial(n)))
            for (key, p) in comp.cosines
                add!(coefficient!(spectrum.cosines, key), p, w)
            end
            for (key, p) in comp.sines
                add!(coefficient!(spectrum.sines, key), p, w)
            end
        end
        prune!(spectrum)
        foreach(p -> reflect!(p, reflected_atoms), values(spectrum.cosines))
        foreach(p -> reflect!(p, reflected_atoms), values(spectrum.sines))
        return spectrum
    end

    naturals = [Spectrum{P}() for _ in 1:maximum(natural)]
    for (j, (key, cosine, sine)) in enumerate(carrier_input)
        carrier = Spectrum{P}()
        isempty(cosine) || (carrier.cosines[key] = make_poly(cosine))
        isempty(sine) || (carrier.sines[key] = make_poly(sine))
        add_product!(
            naturals[natural[j]], carrier, original[sources[j]], one(C), probe_filter
        )
    end
    return averages, reflected_atoms, naturals
end

function accumulate_averaged_polynomial(
    averages::Vector{Vector{P}},
    order::Int,
    i::Int,
    is_reflected::Bool,
    reflected_atoms::Vector{Int},
)::P where {C,W,P<:Polynomial{C,W}}
    acc = P()
    sign = is_reflected ? -1 : 1
    for n in 1:order
        add!(acc, averages[n][i], inv(C(factorial(n))) * sign)
    end
    return reflect!(acc, reflected_atoms)
end

function average_packed(
    ::Val{W},
    prepared::PreparedLieInputs{C},
    order::Int,
    reflected::Vector{Bool},
    natural::Vector{Int},
    sources::Vector{Int},
)::Tuple{Vector{Num},Vector{Vector{FourierComponent}},Vector{Num}} where {C,W}
    P = Polynomial{C,W}
    basis = prepared.basis
    atoms = prepared.atoms
    averages, reflected_atoms, naturals = deprit_recursion(
        Val(W), prepared, order, reflected, natural, sources, NoProbeFilter()
    )
    nrows =
        isempty(prepared.transforms) ? length(prepared.input) : length(prepared.transforms)
    averaged = Num[
        fraction(
            accumulate_averaged_polynomial(
                averages, order, i, reflected[i], reflected_atoms
            ),
            atoms,
        ) for i in 1:nrows
    ]
    last_order = if order >= 2
        Num[
            let term = P()
                add!(
                    term,
                    averages[order][i],
                    inv(C(factorial(order))) * (reflected[i] ? -1 : 1),
                )
                fraction(reflect!(term, reflected_atoms), atoms)
            end for i in 1:nrows
        ]
    else
        Num[]
    end
    isempty(natural) && return averaged, Vector{FourierComponent}[], last_order

    components = map(naturals) do spectrum
        prune!(spectrum)
        frequencies = unique(
            [collect(keys(spectrum.cosines)); collect(keys(spectrum.sines))]
        )
        return FourierComponent[
            FourierComponent(
                frequency(basis, key),
                if haskey(spectrum.cosines, key)
                    fraction(spectrum.cosines[key], atoms)
                else
                    Num(0)
                end,
                haskey(spectrum.sines, key) ? fraction(spectrum.sines[key], atoms) : Num(0),
            ) for key in frequencies
        ]
    end
    return averaged, components, last_order
end

function split_polynomial_probes(
    p::Polynomial{C,W},
    probe_filter::LinearProbeFilter{W},
    atom_to_col::Vector{Int};
    negate_probe::Bool=false,
) where {C,W}
    P = Polynomial{C,W}
    p0 = P()
    sizehint!(p0.terms, length(p.terms))
    cols = Dict{Int,P}()
    probe_mask = probe_filter.mask
    all_probe_atoms = probe_filter.atoms
    for (m, c) in p.terms
        if !has_probe(m, probe_mask)
            p0.terms[m] = c
        else
            for atom in all_probe_atoms
                if exponent(m, atom) == 1
                    col = @inbounds atom_to_col[atom]
                    if col > 0
                        pc = get!(P, cols, col)
                        pc.terms[lowered(m, atom)] = negate_probe ? -c : c
                    end
                    break
                end
            end
        end
    end
    return p0, cols
end

function average_packed_probed(
    ::Val{W},
    prepared::PreparedLieInputs{C},
    order::Int,
    reflected::Vector{Bool},
    natural::Vector{Int},
    sources::Vector{Int},
    probe_atom_for_var::Vector{Int},
    all_probe_atoms::Vector{Int},
)::Tuple{
    Vector{Num},
    Vector{Vector{FourierComponent}},
    Vector{Num},
    Matrix{Num},
    Vector{Matrix{FourierComponent}},
} where {C,W}
    P = Polynomial{C,W}
    basis = prepared.basis
    atoms = prepared.atoms
    probe_filter = LinearProbeFilter(Val(W), all_probe_atoms)
    probe_mask = probe_filter.mask
    averages, reflected_atoms, naturals = deprit_recursion(
        Val(W), prepared, order, reflected, natural, sources, probe_filter
    )
    ncols = length(probe_atom_for_var)
    atom_to_col = zeros(Int, length(atoms.expressions))
    for (col, atom) in enumerate(probe_atom_for_var)
        atom > 0 && (atom_to_col[atom] = col)
    end

    nrows =
        isempty(prepared.transforms) ? length(prepared.input) : length(prepared.transforms)
    averaged = Vector{Num}(undef, nrows)
    probe_matrix = fill(Num(0), nrows, ncols)
    for i in 1:nrows
        acc = accumulate_averaged_polynomial(
            averages, order, i, reflected[i], reflected_atoms
        )
        p0, cols = split_polynomial_probes(
            acc, probe_filter, atom_to_col; negate_probe=true
        )
        averaged[i] = fraction(p0, atoms)
        for (j, pc) in cols
            probe_matrix[i, j] = fraction(pc, atoms)
        end
    end

    last_order = if order >= 2
        Num[
            let term = P()
                w = inv(C(factorial(order))) * (reflected[i] ? -1 : 1)
                for (m, c) in averages[order][i].terms
                    has_probe(m, probe_mask) && continue
                    add_term!(term, m, w * c)
                end
                fraction(reflect!(term, reflected_atoms), atoms)
            end for i in 1:nrows
        ]
    else
        Num[]
    end
    if isempty(natural)
        return averaged,
        Vector{FourierComponent}[], last_order, probe_matrix,
        Matrix{FourierComponent}[]
    end

    empty_cols = Dict{Int,P}()
    components = Vector{Vector{FourierComponent}}(undef, length(naturals))
    component_probes = Vector{Matrix{FourierComponent}}(undef, length(naturals))
    for (k, spectrum) in enumerate(naturals)
        prune!(spectrum)
        frequencies = unique(
            [collect(keys(spectrum.cosines)); collect(keys(spectrum.sines))]
        )
        nfreq = length(frequencies)
        comps = Vector{FourierComponent}(undef, nfreq)
        pmat = Matrix{FourierComponent}(undef, nfreq, ncols)
        for (fi, key) in enumerate(frequencies)
            freq = frequency(basis, key)
            if haskey(spectrum.cosines, key)
                c0, ccols = split_polynomial_probes(
                    spectrum.cosines[key], probe_filter, atom_to_col; negate_probe=false
                )
                c0_expr = fraction(c0, atoms)
            else
                ccols = empty_cols
                c0_expr = Num(0)
            end
            if haskey(spectrum.sines, key)
                s0, scols = split_polynomial_probes(
                    spectrum.sines[key], probe_filter, atom_to_col; negate_probe=false
                )
                s0_expr = fraction(s0, atoms)
            else
                scols = empty_cols
                s0_expr = Num(0)
            end
            comps[fi] = FourierComponent(freq, c0_expr, s0_expr)
            for j in 1:ncols
                c_p = haskey(ccols, j) ? fraction(ccols[j], atoms) : Num(0)
                s_p = haskey(scols, j) ? fraction(scols[j], atoms) : Num(0)
                pmat[fi, j] = FourierComponent(freq, c_p, s_p)
            end
        end
        components[k] = comps
        component_probes[k] = pmat
    end
    return averaged, components, last_order, probe_matrix, component_probes
end

"""
The type of the polynomial coefficients: exact rationals, unless `series` carries a
floating-point constant.
"""
function coefficient_type(
    series::Vector{Vector{FourierComponent}},
    transforms::Vector{FieldTransform}=FieldTransform[],
)
    exact = all(series) do components
        all(components) do c
            return constants_are_rational(c.cosine) && constants_are_rational(c.sine)
        end
    end
    if exact && !isempty(transforms)
        exact = all(
            tr -> tr.kind == DirectField || constants_are_rational(tr.frequency), transforms
        )
    end
    return exact ? Rational{Int} : Float64
end

function constants_are_rational(x::Num)
    return all(QuestBase.expanded_terms(unwrap(x))) do term
        all(term.factors) do factor
            return !SymbolicUtils.isconst(factor) ||
                   SymbolicUtils.unwrap_const(factor) isa Union{Integer,Rational}
        end
    end
end
