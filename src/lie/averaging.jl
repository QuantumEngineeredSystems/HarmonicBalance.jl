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

"""
Describes how a field component is formed from pre-computed Fourier series in `raw_series`:
- `kind == 0`: direct (`raw_series[src1]`)
- `kind == 1`: `-raw_series[src1] * sin(ωt) / ω`
- `kind == 2`: `-raw_series[src1] * cos(ωt) / ω`
- `kind == 3`: `raw_series[src1] * cos(ωt) - raw_series[src2] * sin(ωt)`
- `kind == 4`: `raw_series[src1] * sin(ωt) + raw_series[src2] * cos(ωt)`
"""
struct FieldTransform
    kind::UInt8
    src1::Int
    src2::Int
    ω::Num
end

function _prepare_lie_inputs(
    series::Vector{Vector{FourierComponent}},
    variables::Vector{Num},
    order::Int,
    carriers::Vector{FourierComponent},
    ::Type{C},
    transforms::Vector{FieldTransform}=FieldTransform[],
) where {C}
    extra_freqs = FourierComponent[
        FourierComponent(tr.ω, Num(0), Num(0)) for tr in transforms if tr.kind != 0
    ]
    basis = FrequencyBasis(
        isempty(extra_freqs) ? [series; [carriers]] : [series; [carriers]; [extra_freqs]]
    )
    atoms = AtomTable(variables)
    # every atom is registered before the exponents are packed
    input = [
        Tuple{FrequencyKey,Vector{Tuple{SparseMonomial,C}},Vector{Tuple{SparseMonomial,C}}}[
            (
                frequency_key(basis, c.frequency),
                sparse_terms!(atoms, C, c.cosine),
                sparse_terms!(atoms, C, c.sine),
            ) for c in components
        ] for components in series
    ]
    carrier_input = Tuple{
            FrequencyKey,Vector{Tuple{SparseMonomial,C}},Vector{Tuple{SparseMonomial,C}}
        }[
        (
            frequency_key(basis, c.frequency),
            sparse_terms!(atoms, C, c.cosine),
            sparse_terms!(atoms, C, c.sine),
        ) for c in carriers
    ]
    tr_data = Tuple{FrequencyKey,Bool,C,SparseMonomial}[]
    keys = FrequencyKey[]
    if isempty(transforms)
        for components in input, (key, _, _) in components
            push!(keys, first(canonical(key)))
        end
    else
        sizehint!(tr_data, length(transforms))
        inv_cache = Dict{Num,Tuple{C,SparseMonomial}}()
        for tr in transforms
            if tr.kind == 0
                push!(tr_data, (zero_key(basis), false, one(C), SparseMonomial()))
                for (key, _, _) in input[tr.src1]
                    push!(keys, first(canonical(key)))
                end
            else
                ckey, flipped = canonical(frequency_key(basis, tr.ω))
                c_inv, m_inv = if tr.kind == 1 || tr.kind == 2
                    get!(inv_cache, tr.ω) do
                        return sparse_inverse!(atoms, C, tr.ω)
                    end
                else
                    (one(C), SparseMonomial())
                end
                push!(tr_data, (ckey, flipped, c_inv, m_inv))
                for (key, _, _) in input[tr.src1]
                    push!(keys, first(canonical(key + ckey)))
                    push!(keys, first(canonical(key - ckey)))
                end
                if tr.src2 > 0
                    for (key, _, _) in input[tr.src2]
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
    return basis, atoms, input, carrier_input, sparse_inverses, tr_data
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
    basis, atoms, input, carrier_input, sparse_inverses, tr_data = _prepare_lie_inputs(
        series, variables, order, carriers, C, transforms
    )
    W = words_for(atoms)
    return if W == 4
        average_packed(
            Val(4),
            input,
            sparse_inverses,
            basis,
            atoms,
            order,
            reflected,
            carrier_input,
            natural,
            sources,
            transforms,
            tr_data,
        )
    else
        average_packed(
            Val(W),
            input,
            sparse_inverses,
            basis,
            atoms,
            order,
            reflected,
            carrier_input,
            natural,
            sources,
            transforms,
            tr_data,
        )
    end
end

"""
Variant of [`lie_transform`](@ref) that tracks first-order symbolic probes directly in
packed-polynomial arithmetic, pruning quadratic-and-higher probe monomials and returning
unprobed `(averaged, series, last_order)` together with exact `(probe, series_probes)`.
Returns `nothing` if a probe appears in a denominator (caller falls back to symbolic removal).
"""
function lie_transform_probed(
    series::Vector{Vector{FourierComponent}},
    variables::Vector{Num},
    order::Int,
    reflected::Vector{Bool},
    carriers::Vector{FourierComponent},
    natural::Vector{Int},
    sources::Vector{Int},
    probe_for_var::Vector{Union{Nothing,Num}},
    all_probes::Vector{Num},
    ::Type{C},
    transforms::Vector{FieldTransform}=FieldTransform[],
) where {C}
    basis, atoms, input, carrier_input, sparse_inverses, tr_data = _prepare_lie_inputs(
        series, variables, order, carriers, C, transforms
    )
    # Check that no probe enters a compound denominator or negative exponent
    for denom in values(atoms.denominators)
        if any(ξ -> QuestBase.occurs_in(ξ, denom), all_probes)
            return nothing
        end
    end
    all_probe_atoms = Int[atoms.index[ξ] for ξ in all_probes if haskey(atoms.index, ξ)]
    if !isempty(all_probe_atoms)
        for (_, m) in values(sparse_inverses), (i, _) in m
            i in all_probe_atoms && return nothing
        end
        for (_, _, _, m) in tr_data, (i, _) in m
            i in all_probe_atoms && return nothing
        end
        for components in input, (_, cos_t, sin_t) in components
            for (m, _) in cos_t, (i, e) in m
                e < 0 && i in all_probe_atoms && return nothing
            end
            for (m, _) in sin_t, (i, e) in m
                e < 0 && i in all_probe_atoms && return nothing
            end
        end
    end
    probe_atom_for_var = Int[
        isnothing(ξ) ? 0 : get(atoms.index, ξ, 0) for ξ in probe_for_var
    ]
    W = words_for(atoms)
    return if W == 4
        average_packed_probed(
            Val(4),
            input,
            sparse_inverses,
            basis,
            atoms,
            order,
            reflected,
            carrier_input,
            natural,
            sources,
            probe_atom_for_var,
            all_probe_atoms,
            transforms,
            tr_data,
        )
    else
        average_packed_probed(
            Val(W),
            input,
            sparse_inverses,
            basis,
            atoms,
            order,
            reflected,
            carrier_input,
            natural,
            sources,
            probe_atom_for_var,
            all_probe_atoms,
            transforms,
            tr_data,
        )
    end
end

function _build_trig_carrier(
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

function _deprit_recursion(
    ::Val{W},
    input::Vector{
        Vector{
            Tuple{
                FrequencyKey,Vector{Tuple{SparseMonomial,C}},Vector{Tuple{SparseMonomial,C}}
            },
        },
    },
    sparse_inverses::Dict{FrequencyKey,Tuple{C,SparseMonomial}},
    basis::FrequencyBasis,
    atoms::AtomTable,
    order::Int,
    reflected::Vector{Bool},
    carrier_input::Vector{
        Tuple{FrequencyKey,Vector{Tuple{SparseMonomial,C}},Vector{Tuple{SparseMonomial,C}}}
    },
    natural::Vector{Int},
    sources::Vector{Int},
    probe_mask::M,
    all_probe_atoms::Vector{Int},
    transforms::Vector{FieldTransform},
    tr_data::Vector{Tuple{FrequencyKey,Bool,C,SparseMonomial}},
) where {C,W,M<:Union{Nothing,NTuple{W,UInt64}}}
    P = Polynomial{C,W}
    variable_atoms = [variable_index(atoms, j) for j in eachindex(atoms.variables)]
    inverses = Dict{FrequencyKey,Tuple{C,PackedMonomial{W}}}(
        key => (c, pack(Val(W), m)) for (key, (c, m)) in sparse_inverses
    )
    function make_poly(terms::Vector{Tuple{SparseMonomial,C}})
        p = P()
        for (m, c) in terms
            pm = pack(Val(W), m)
            if probe_mask !== nothing && probe_degree(pm, all_probe_atoms) >= 2
                continue
            end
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
            if tr.kind == 0
                out[i] = raw_specs[tr.src1]
            elseif tr.kind == 1
                ckey, flipped, c_inv, m_inv = tr_data[i]
                car = _build_trig_carrier(
                    P, ckey, flipped, -c_inv, pack(Val(W), m_inv), false
                )
                out[i] = add_product!(
                    Spectrum{P}(), raw_specs[tr.src1], car, one(C), probe_mask
                )
            elseif tr.kind == 2
                ckey, flipped, c_inv, m_inv = tr_data[i]
                car = _build_trig_carrier(
                    P, ckey, flipped, -c_inv, pack(Val(W), m_inv), true
                )
                out[i] = add_product!(
                    Spectrum{P}(), raw_specs[tr.src1], car, one(C), probe_mask
                )
            elseif tr.kind == 3
                ckey, flipped, _, _ = tr_data[i]
                c_car = _build_trig_carrier(P, ckey, flipped, one(C), id_mon, true)
                s_car = _build_trig_carrier(P, ckey, flipped, -one(C), id_mon, false)
                s = Spectrum{P}()
                add_product!(s, raw_specs[tr.src1], c_car, one(C), probe_mask)
                add_product!(s, raw_specs[tr.src2], s_car, one(C), probe_mask)
                out[i] = s
            else
                ckey, flipped, _, _ = tr_data[i]
                s_car = _build_trig_carrier(P, ckey, flipped, one(C), id_mon, false)
                c_car = _build_trig_carrier(P, ckey, flipped, one(C), id_mon, true)
                s = Spectrum{P}()
                add_product!(s, raw_specs[tr.src1], s_car, one(C), probe_mask)
                add_product!(s, raw_specs[tr.src2], c_car, one(C), probe_mask)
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
                            probe_mask,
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
                    entry, C(binomial(j, m)), generators[m + 1], lower, probe_mask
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
                    probe_mask,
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
                        probe_mask,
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
            naturals[natural[j]], carrier, original[sources[j]], one(C), probe_mask
        )
    end
    return averages, reflected_atoms, naturals
end

function average_packed(
    ::Val{W},
    input::Vector{
        Vector{
            Tuple{
                FrequencyKey,Vector{Tuple{SparseMonomial,C}},Vector{Tuple{SparseMonomial,C}}
            },
        },
    },
    sparse_inverses::Dict{FrequencyKey,Tuple{C,SparseMonomial}},
    basis::FrequencyBasis,
    atoms::AtomTable,
    order::Int,
    reflected::Vector{Bool},
    carrier_input::Vector{
        Tuple{FrequencyKey,Vector{Tuple{SparseMonomial,C}},Vector{Tuple{SparseMonomial,C}}}
    },
    natural::Vector{Int},
    sources::Vector{Int},
    transforms::Vector{FieldTransform}=FieldTransform[],
    tr_data::Vector{Tuple{FrequencyKey,Bool,C,SparseMonomial}}=Tuple{
        FrequencyKey,Bool,C,SparseMonomial
    }[],
)::Tuple{Vector{Num},Vector{Vector{FourierComponent}},Vector{Num}} where {C,W}
    P = Polynomial{C,W}
    averages, reflected_atoms, naturals = _deprit_recursion(
        Val(W),
        input,
        sparse_inverses,
        basis,
        atoms,
        order,
        reflected,
        carrier_input,
        natural,
        sources,
        nothing,
        Int[],
        transforms,
        tr_data,
    )
    nrows = isempty(transforms) ? length(input) : length(transforms)
    averaged = Num[
        let acc = P()
            for n in 1:order
                add!(acc, averages[n][i], inv(C(factorial(n))) * (reflected[i] ? -1 : 1))
            end
            fraction(reflect!(acc, reflected_atoms), atoms)
        end for i in 1:nrows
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

function _split_polynomial_probes(
    p::Polynomial{C,W},
    probe_mask::NTuple{W,UInt64},
    all_probe_atoms::Vector{Int},
    atom_to_col::Vector{Int},
    ncols::Int;
    negate_probe::Bool=false,
) where {C,W}
    P = Polynomial{C,W}
    p0 = P()
    sizehint!(p0.terms, length(p.terms))
    cols = Vector{Union{Nothing,P}}(nothing, ncols)
    for (m, c) in p.terms
        if !has_probe(m, probe_mask)
            p0.terms[m] = c
        else
            for atom in all_probe_atoms
                if exponent(m, atom) == 1
                    col = @inbounds atom_to_col[atom]
                    if col > 0
                        pc = @inbounds cols[col]
                        if pc === nothing
                            pc = P()
                            @inbounds cols[col] = pc
                        end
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
    input::Vector{
        Vector{
            Tuple{
                FrequencyKey,Vector{Tuple{SparseMonomial,C}},Vector{Tuple{SparseMonomial,C}}
            },
        },
    },
    sparse_inverses::Dict{FrequencyKey,Tuple{C,SparseMonomial}},
    basis::FrequencyBasis,
    atoms::AtomTable,
    order::Int,
    reflected::Vector{Bool},
    carrier_input::Vector{
        Tuple{FrequencyKey,Vector{Tuple{SparseMonomial,C}},Vector{Tuple{SparseMonomial,C}}}
    },
    natural::Vector{Int},
    sources::Vector{Int},
    probe_atom_for_var::Vector{Int},
    all_probe_atoms::Vector{Int},
    transforms::Vector{FieldTransform}=FieldTransform[],
    tr_data::Vector{Tuple{FrequencyKey,Bool,C,SparseMonomial}}=Tuple{
        FrequencyKey,Bool,C,SparseMonomial
    }[],
)::Tuple{
    Vector{Num},
    Vector{Vector{FourierComponent}},
    Vector{Num},
    Matrix{Num},
    Vector{Matrix{FourierComponent}},
} where {C,W}
    P = Polynomial{C,W}
    probe_mask = make_probe_mask(Val(W), all_probe_atoms)
    averages, reflected_atoms, naturals = _deprit_recursion(
        Val(W),
        input,
        sparse_inverses,
        basis,
        atoms,
        order,
        reflected,
        carrier_input,
        natural,
        sources,
        probe_mask,
        all_probe_atoms,
        transforms,
        tr_data,
    )
    ncols = length(probe_atom_for_var)
    atom_to_col = zeros(Int, length(atoms.expressions))
    for (col, atom) in enumerate(probe_atom_for_var)
        atom > 0 && (atom_to_col[atom] = col)
    end

    nrows = isempty(transforms) ? length(input) : length(transforms)
    averaged = Vector{Num}(undef, nrows)
    probe_matrix = fill(Num(0), nrows, ncols)
    for i in 1:nrows
        acc = P()
        for n in 1:order
            add!(acc, averages[n][i], inv(C(factorial(n))) * (reflected[i] ? -1 : 1))
        end
        reflect!(acc, reflected_atoms)
        p0, cols = _split_polynomial_probes(
            acc, probe_mask, all_probe_atoms, atom_to_col, ncols; negate_probe=true
        )
        averaged[i] = fraction(p0, atoms)
        for j in 1:ncols
            pc = @inbounds cols[j]
            pc === nothing || (probe_matrix[i, j] = fraction(pc, atoms))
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
            c_poly = get(spectrum.cosines, key, nothing)
            if c_poly !== nothing
                c0, ccols = _split_polynomial_probes(
                    c_poly,
                    probe_mask,
                    all_probe_atoms,
                    atom_to_col,
                    ncols;
                    negate_probe=false,
                )
                c0_expr = fraction(c0, atoms)
            else
                ccols = nothing
                c0_expr = Num(0)
            end
            s_poly = get(spectrum.sines, key, nothing)
            if s_poly !== nothing
                s0, scols = _split_polynomial_probes(
                    s_poly,
                    probe_mask,
                    all_probe_atoms,
                    atom_to_col,
                    ncols;
                    negate_probe=false,
                )
                s0_expr = fraction(s0, atoms)
            else
                scols = nothing
                s0_expr = Num(0)
            end
            comps[fi] = FourierComponent(freq, c0_expr, s0_expr)
            for j in 1:ncols
                pc = ccols === nothing ? nothing : @inbounds(ccols[j])
                ps = scols === nothing ? nothing : @inbounds(scols[j])
                c_p = pc === nothing ? Num(0) : fraction(pc, atoms)
                s_p = ps === nothing ? Num(0) : fraction(ps, atoms)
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
        exact = all(tr -> tr.kind == 0 || constants_are_rational(tr.ω), transforms)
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
