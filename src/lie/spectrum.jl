### Spectra ###

"""
One component ``\\sum_\\nu c_\\nu \\cos\\nu t + s_\\nu \\sin\\nu t`` of a periodic field, by
its coefficients. The time-independent part is the cosine coefficient at the zero frequency.
"""
struct Spectrum{P<:Polynomial}
    cosines::Dict{FrequencyKey,P}
    sines::Dict{FrequencyKey,P}
end

Spectrum{P}() where {P} = Spectrum{P}(Dict{FrequencyKey,P}(), Dict{FrequencyKey,P}())

function Base.copy(s::Spectrum{P}) where {P}
    copies(d) = Dict{FrequencyKey,P}(k => copy(p) for (k, p) in d)
    return Spectrum{P}(copies(s.cosines), copies(s.sines))
end

Base.isempty(s::Spectrum) = isempty(s.cosines) && isempty(s.sines)

coefficient!(d::Dict{FrequencyKey,P}, key::FrequencyKey) where {P} = get!(P, d, key)

function coefficient_from_buffer!(d::Dict{FrequencyKey,P}, buf::FrequencyKey) where {P}
    idx = Base.ht_keyindex(d, buf)
    idx > 0 && return @inbounds d.vals[idx]
    p = P()
    d[copy(buf)] = p
    return p
end

"Drop the coefficients that cancelled."
function prune!(s::Spectrum)
    filter!(p -> !isempty(last(p)), s.cosines)
    filter!(p -> !isempty(last(p)), s.sines)
    return s
end

function set_frequency_sum!(buf::FrequencyKey, α::FrequencyKey, β::FrequencyKey)
    @inbounds for i in eachindex(buf)
        buf[i] = α[i] + β[i]
    end
    return buf
end

function set_frequency_difference!(buf::FrequencyKey, α::FrequencyKey, β::FrequencyKey)
    @inbounds for i in eachindex(buf)
        buf[i] = α[i] - β[i]
    end
    return buf
end

function add_cosine_product!(
    s::Spectrum{P}, buf::FrequencyKey, a::P, b::P, weight::C, probe_filter::ProbeFilter
) where {C,P<:Polynomial{C}}
    canonicalize!(buf)
    add_product!(coefficient_from_buffer!(s.cosines, buf), a, b, weight, probe_filter)
    return s
end

function add_sine_product!(
    s::Spectrum{P}, buf::FrequencyKey, a::P, b::P, weight::C, probe_filter::ProbeFilter
) where {C,P<:Polynomial{C}}
    flipped = canonicalize!(buf)
    all(iszero, buf) && return s
    add_product!(
        coefficient_from_buffer!(s.sines, buf),
        a,
        b,
        flipped ? -weight : weight,
        probe_filter,
    )
    return s
end

"""
Add `weight * a * b` to `s`, with the products of harmonics turned into sums:
`cos α cos β = (cos(α-β) + cos(α+β))/2`, `sin α sin β = (cos(α-β) - cos(α+β))/2` and
`cos α sin β = (sin(α+β) - sin(α-β))/2`.
"""
function add_product!(
    s::Spectrum{P},
    a::Spectrum{P},
    b::Spectrum{P},
    weight::C,
    probe_filter::ProbeFilter=NoProbeFilter(),
) where {C,P<:Polynomial{C}}
    (isempty(a) || isempty(b)) && return s
    nb = length(isempty(a.cosines) ? first(keys(a.sines)) : first(keys(a.cosines)))
    buf = FrequencyKey(undef, nb)
    half = weight / 2
    for (α, ca) in a.cosines
        for (β, cb) in b.cosines
            set_frequency_difference!(buf, α, β)
            add_cosine_product!(s, buf, ca, cb, half, probe_filter)
            set_frequency_sum!(buf, α, β)
            add_cosine_product!(s, buf, ca, cb, half, probe_filter)
        end
        for (β, sb) in b.sines
            set_frequency_sum!(buf, α, β)
            add_sine_product!(s, buf, ca, sb, half, probe_filter)
            set_frequency_difference!(buf, α, β)
            add_sine_product!(s, buf, ca, sb, -half, probe_filter)
        end
    end
    for (α, sa) in a.sines
        for (β, cb) in b.cosines
            set_frequency_sum!(buf, α, β)
            add_sine_product!(s, buf, sa, cb, half, probe_filter)
            set_frequency_difference!(buf, α, β)
            add_sine_product!(s, buf, sa, cb, half, probe_filter)
        end
        for (β, sb) in b.sines
            set_frequency_difference!(buf, α, β)
            add_cosine_product!(s, buf, sa, sb, half, probe_filter)
            set_frequency_sum!(buf, α, β)
            add_cosine_product!(s, buf, sa, sb, -half, probe_filter)
        end
    end
    return s
end

"Add the zero-frequency (mean) part of `weight * a * b` to `p`."
function add_product_mean!(
    p::P,
    a::Spectrum{P},
    b::Spectrum{P},
    weight::C,
    zero::FrequencyKey,
    probe_filter::ProbeFilter=NoProbeFilter(),
) where {C,P<:Polynomial{C}}
    (isempty(a) || isempty(b)) && return p
    half = weight / 2
    c_small, c_large = if length(a.cosines) <= length(b.cosines)
        (a.cosines, b.cosines)
    else
        (b.cosines, a.cosines)
    end
    for (k, c1) in c_small
        idx = Base.ht_keyindex(c_large, k)
        idx > 0 || continue
        add_product!(
            p, c1, @inbounds(c_large.vals[idx]), k == zero ? weight : half, probe_filter
        )
    end
    s_small, s_large =
        length(a.sines) <= length(b.sines) ? (a.sines, b.sines) : (b.sines, a.sines)
    for (k, s1) in s_small
        idx = Base.ht_keyindex(s_large, k)
        idx > 0 || continue
        add_product!(p, s1, @inbounds(s_large.vals[idx]), half, probe_filter)
    end
    return p
end

function derivative(s::Spectrum{P}, atom::Int) where {P}
    result = Spectrum{P}()
    for (target, source) in ((result.cosines, s.cosines), (result.sines, s.sines))
        for (key, p) in source
            add_derivative_entry!(target, key, p, atom)
        end
    end
    return result
end

function mean_value(s::Spectrum{P}, basis::FrequencyBasis) where {P}
    return get(s.cosines, zero_key(basis), P())
end

"Add `weight` times the oscillating part of `source` to `s`."
function add_oscillations!(
    s::Spectrum{P}, source::Spectrum{P}, weight::C
) where {C,P<:Polynomial{C}}
    for (key, p) in source.cosines
        all(iszero, key) || add!(coefficient!(s.cosines, key), p, weight)
    end
    for (key, p) in source.sines
        add!(coefficient!(s.sines, key), p, weight)
    end
    return prune!(s)
end

### Fields ###

"""
A periodic vector field by the spectra of its components, with their Jacobian if the field
enters a Lie derivative later on, and none otherwise.
"""
struct SpectralField{P<:Polynomial}
    components::Vector{Spectrum{P}}
    jacobian::Matrix{Spectrum{P}}
end

function SpectralField(
    components::Vector{Spectrum{P}}, variable_atoms::Vector{Int}, differentiate::Bool
) where {P}
    foreach(prune!, components)
    columns = differentiate ? variable_atoms : Int[]
    jacobian = [derivative(c, atom) for c in components, atom in columns]
    return SpectralField{P}(components, jacobian)
end

is_zero(field::SpectralField) = all(isempty, field.components)

"Add `weight * L(W) F = -weight * DF⋅W` (Lie derivative of a function) to `entry`."
function add_function_lie_derivative!(
    entry::Vector{Spectrum{P}},
    weight::C,
    W::SpectralField{P},
    F::SpectralField{P},
    probe_filter::ProbeFilter=NoProbeFilter(),
) where {C,P<:Polynomial{C}}
    for i in eachindex(entry), l in eachindex(F.components)
        add_product!(entry[i], F.jacobian[i, l], W.components[l], -weight, probe_filter)
    end
    return entry
end

"Add `weight * L(W) Z = weight * (DW⋅Z - DZ⋅W)` to `entry`."
function add_lie_derivative!(
    entry::Vector{Spectrum{P}},
    weight::C,
    W::SpectralField{P},
    Z::SpectralField{P},
    probe_filter::ProbeFilter=NoProbeFilter(),
) where {C,P<:Polynomial{C}}
    for i in eachindex(entry), j in eachindex(Z.components)
        add_product!(entry[i], W.jacobian[i, j], Z.components[j], weight, probe_filter)
        add_product!(entry[i], Z.jacobian[i, j], W.components[j], -weight, probe_filter)
    end
    return entry
end

"Add the zero-frequency (mean) part of `weight * L(W) Z` to `entry`."
function add_lie_derivative_mean!(
    entry::Vector{P},
    weight::C,
    W::SpectralField{P},
    Z::SpectralField{P},
    zero::FrequencyKey,
    probe_filter::ProbeFilter=NoProbeFilter(),
) where {C,P<:Polynomial{C}}
    for i in eachindex(entry), j in eachindex(Z.components)
        add_product_mean!(
            entry[i], W.jacobian[i, j], Z.components[j], weight, zero, probe_filter
        )
        add_product_mean!(
            entry[i], Z.jacobian[i, j], W.components[j], -weight, zero, probe_filter
        )
    end
    return entry
end

"""
The zero-mean generator ``W`` with ``\\partial_t W = g - K``, for ``K`` = `known`: the
antiderivative of the oscillating part of ``K`` with opposite sign,
``(s \\cos\\nu t - c \\sin\\nu t)/\\nu`` for every harmonic. `inverses` holds ``1/\\nu`` for
every frequency.
"""
function homological_generator(
    known::SpectralField{P},
    inverses::Dict{FrequencyKey,Tuple{C,PackedMonomial{W}}},
    variable_atoms::Vector{Int},
) where {C,W,P<:Polynomial{C,W}}
    components = map(known.components) do spectrum
        generator = Spectrum{P}()
        for (key, c) in spectrum.cosines
            all(iszero, key) && continue
            inverse, inverted = inverses[key]
            generator.sines[key] = times_monomial(c, inverted, -inverse)
        end
        for (key, s) in spectrum.sines
            inverse, inverted = inverses[key]
            generator.cosines[key] = times_monomial(s, inverted, inverse)
        end
        return generator
    end
    return SpectralField(components, variable_atoms, true)
end
