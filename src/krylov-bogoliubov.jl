"""
$(TYPEDSIGNATURES)

Apply the Krylov-Bogoliubov averaging method to a specific `order` to obtain a set of ODEs (the slow-flow equations) governing the harmonics of `diff_eom`.

`diff_eom` is lowered to first order and put in the frame of its harmonics, giving
``\\dot u = f(u, t)`` with ``f`` periodic in the fast time ``t``. A variable of order ``n``
takes ``n`` amplitudes, one per state: a real one ``n/2`` distinct nonzero harmonics, as
``u \\cos\\omega t - v \\sin\\omega t`` each (van der Pol), plus the zero harmonic if ``n`` is
odd; a complex one ``n`` distinct harmonics, as ``\\sum_j (u_j + i v_j) e^{-i\\omega_j t}``. A
variable without harmonics, of any order, is averaged as it is, which gives the
high-frequency expansion. A near-identity change of variables then removes the time
dependence order by order, leaving the autonomous slow flow ``\\sum_n g_n / n!``. Each order
solves a homological equation ``\\partial_t W_n = g_n - K_n`` for the generator ``W_n`` of
the Lie transform, where ``K_n`` collects the lower orders through Deprit's recursion
(Hori-Deprit averaging): ``g_n`` is the average of ``K_n`` and ``W_n`` the zero-mean
antiderivative of its oscillating part. Both are read off the Fourier series of ``K_n`` in
``t``.

The first two orders coincide with the classical Krylov-Bogoliubov expansion. Higher orders
may differ from other averaging schemes by a near-identity change of the slow variables,
under which steady states and their stability are unchanged.

The harmonics evolve in `slow_time`, the oscillating terms themselves in `fast_time`.
If no input is used, a variable T is defined for `slow_time` and `fast_time` is taken as the independent variable
of `diff_eom`.

# Example
```julia-repl
julia> @variables t, x(t), ω0, ω, F;

# enter the simple harmonic oscillator
julia> diff_eom = DifferentialEquation( d(x,t,2) + ω0^2 * x ~ F *cos(ω*t), x);

# expand x in the harmonic ω
julia> add_harmonic!(diff_eom, x, ω);

# get equations for the harmonics evolving in the slow time T to first order
julia> harmonic_eom = get_krylov_equations(diff_eom, order = 1)

A set of 2 harmonic equations
Variables: u1(T), v1(T)
Parameters: ω, ω0, F

Harmonic ansatz:
x(t) = u1(T)*cos(ωt) + v1(T)*sin(ωt)

Harmonic equations:

(-(1//2)*v1(T)*(ω^2) + (1//2)*v1(T)*(ω0^2)) / ω ~ Differential(T, 1)(u1(T))

((1//2)*F + (1//2)*u1(T)*(ω^2) - (1//2)*u1(T)*(ω0^2)) / ω ~ Differential(T, 1)(v1(T))
```

"""
function get_krylov_equations(
    diff_eom::QuestBase.DifferentialEquation;
    order::Int64,
    fast_time=nothing,
    slow_time=nothing,
)
    proper_krylov_system(diff_eom, order)

    st::Num = isnothing(slow_time) ? (@variables T; T) : slow_time
    ft::Num = isnothing(fast_time) ? get_independent_variables(diff_eom)[1] : fast_time

    # check before rearranging: `rearrange_standard!` can hide a variable in a denominator
    assert_averageable(diff_eom, ft)

    # a probe on each natural equation, before dividing by the mass, follows the averaging
    # to give the `probe`
    was_standard = is_rearranged_standard(diff_eom)
    probed, probes = add_probes(diff_eom, ft)
    !was_standard && !is_rearranged_standard(probed) && rearrange_standard!(probed)
    dEOM = if was_standard
        copy(diff_eom)
    else
        _unprobed_copy(probed, probes)
    end
    raw_exprs, transforms, vars, readouts, parameters = _van_der_Pol_field(
        probed, ft, st; check_harmonic=_has_time_denominator(probed, ft)
    )
    var_syms = Num[hv.symbol for hv in vars]
    # the ansatz u cos(ωt) - v sin(ωt) of `van_der_Pol` turns into u cos(ωt) + v sin(ωt)
    reflected = Bool[hvar.kind == SineQuadrature for hvar in vars]
    # each natural variable, or the real or imaginary part of a complex one, is the sum of
    # its read-outs in the lab frame
    outputs = unique(Tuple{Num,Bool}[r[2] for r in readouts])
    natural = Int[something(findfirst(isequal(r[2]), outputs)) for r in readouts]
    carriers = FourierComponent[r[3] for r in readouts]
    sources = Int[r[1] for r in readouts]
    probe_for_var = Union{Nothing,Num}[
        get(probes, (hv.natural_variable, hv.ω, hv.kind), nothing) for hv in vars
    ]
    all_probes = collect(values(probes))
    raw_series = [fourier_series(component, ft) for component in raw_exprs]
    coeff_type = coefficient_type(raw_series, transforms)
    probed_result = lie_transform_probed(
        raw_series,
        var_syms,
        order,
        reflected,
        carriers,
        natural,
        sources,
        probe_for_var,
        all_probes,
        coeff_type,
        transforms,
    )
    rhs_derivs = Equation[Num(0) ~ d(sym, st) for sym in var_syms]
    if probed_result === nothing
        averaged, series, last_order = lie_transform(
            raw_series,
            var_syms,
            order,
            reflected,
            carriers,
            natural,
            sources,
            coeff_type,
            transforms,
        )
        eqs_out = Equation[a ~ eq.rhs for (a, eq) in zip(averaged, rhs_derivs)]
        ansatz = Dict{Num,Vector{FourierComponent}}()
        natural_variables = QuestBase.natural_variables(dEOM)
        for (k, (x, imaginary)) in enumerate(outputs)
            (imaginary || !any(isequal(x), natural_variables)) && continue
            j = findfirst(isequal((x, true)), outputs)
            ansatz[x] =
                isnothing(j) ? series[k] : complex_amplitude(series[k], series[j], Num(0))
        end
        eom = HarmonicEquation(
            eqs_out,
            vars,
            parameters,
            QuestBase.dummy_symbolic_Jacobian(length(vars)),
            zeros(Num, length(eqs_out), 0),
            ansatz,
            QuestBase.unprobed_ansatz(ansatz, 0),
            dEOM,
            last_order,
        )
        return remove_probes!(eom, probes, dEOM)
    end
    averaged, series, last_order, probe_matrix, series_probes = probed_result
    eqs_out = Equation[a ~ eq.rhs for (a, eq) in zip(averaged, rhs_derivs)]
    ansatz = Dict{Num,Vector{FourierComponent}}()
    ansatz_probe = Dict{Num,Matrix{FourierComponent}}()
    natural_variables = QuestBase.natural_variables(dEOM)
    for (k, (x, imaginary)) in enumerate(outputs)
        # the derivatives a lowering adds are no natural variables
        (imaginary || !any(isequal(x), natural_variables)) && continue
        j = findfirst(isequal((x, true)), outputs)
        if isnothing(j)
            ansatz[x] = series[k]
            ansatz_probe[x] = series_probes[k]
        else
            ansatz[x], ansatz_probe[x] = complex_amplitude_with_probes(
                series[k], series[j], series_probes[k], series_probes[j], Num(0)
            )
        end
    end
    probe_set = Set{Num}(all_probes)
    filter!(p -> !(p in probe_set), parameters)
    return HarmonicEquation(
        eqs_out,
        vars,
        parameters,
        QuestBase.dummy_symbolic_Jacobian(length(vars)),
        probe_matrix,
        ansatz,
        ansatz_probe,
        dEOM,
        last_order,
    )
end

function _unprobed_copy(probed::DifferentialEquation, probes)
    unprobed = copy(probed)
    symbols = Dict{BasicSymbolic{SymReal},Num}(unwrap(ξ) => ξ for ξ in values(probes))
    fallback_rules = Dict{Num,Int}(ξ => 0 for ξ in values(probes))
    for (p, eq) in probed.equations
        lhs_clean, _ = _split_linear_probes(unwrap(eq.lhs), symbols, fallback_rules)
        rhs_clean, _ = _split_linear_probes(unwrap(eq.rhs), symbols, fallback_rules)
        unprobed.equations[p] = Num(lhs_clean) ~ Num(rhs_clean)
    end
    return unprobed
end

function _has_time_denominator(eom::DifferentialEquation, t::Num)
    tu = unwrap(t)
    for eq in values(eom.equations)
        _node_has_time_denominator(unwrap(eq.lhs), tu) && return true
        _node_has_time_denominator(unwrap(eq.rhs), tu) && return true
    end
    return false
end

function _node_has_time_denominator(
    node::BasicSymbolic{SymReal}, tu::BasicSymbolic{SymReal}
)
    if SymbolicUtils.isdiv(node)
        num, den = QuestBase.numerator_denominator(node)
        any(v -> isequal(v, tu), get_variables(den)) && return true
        return _node_has_time_denominator(num, tu)
    elseif SymbolicUtils.isadd(node)
        for k in keys(node.dict)
            _node_has_time_denominator(k, tu) && return true
        end
    elseif SymbolicUtils.ismul(node)
        for k in keys(node.dict)
            _node_has_time_denominator(k, tu) && return true
        end
    end
    return false
end

function proper_krylov_system(diff_eom::QuestBase.DifferentialEquation, order::Int)
    order < 1 && error("The order of the Krylov-Bogoliubov method must be at least 1!")
    orders = QuestBase.derivative_orders(diff_eom)
    # the frame of a variable of order n takes n amplitudes, one per state
    for x in QuestBase.natural_variables(diff_eom)
        is_rotated(diff_eom, x) || continue
        n = orders[first(QuestBase.parts(diff_eom, x))]
        harmonics = diff_eom.harmonics[x]
        if haskey(diff_eom.complex_variables, x)
            length(harmonics) == n || error(
                "The complex variable $x is of order $n, so its rotating frame takes $n \
                distinct harmonics, one complex amplitude each, but it has \
                $(length(harmonics)).",
            )
        else
            amplitudes = sum(ω -> iszero(ω) ? 1 : 2, harmonics)
            amplitudes == n || error(
                "The real variable $x is of order $n, so its rotating frame takes $n \
                amplitudes: $(n ÷ 2) distinct nonzero harmonics, each with two \
                quadratures$(isodd(n) ? ", and the zero harmonic" : ""). Its harmonics \
                give $amplitudes. Without harmonics, Krylov-Bogoliubov averages it as it is.",
            )
        end
    end
    return nothing
end

"""
$(TYPEDSIGNATURES)

`eom` lowered to first order and put in the frame of its harmonics, the system
``\\dot u = f(u, t)`` that Krylov-Bogoliubov averages, and how each natural variable reads
out of the new variables. A variable of order ``n`` has the ``n`` states
``x, \\dot x, \\dots, x^{(n-1)}``, which become as many amplitudes: a pair
``x = u \\cos\\omega t - v \\sin\\omega t`` for each nonzero harmonic of a real variable, plus
a constant for its zero harmonic, and ``a = \\sum_j (u_j + i v_j) e^{-i\\omega_j t}`` for a
complex one. The derivative ``x^{(k)}`` is that of the ansatz with the amplitudes held
fixed (variation of parameters), which determines the flow of the amplitudes when the
harmonics are distinct. A variable without harmonics is taken as it is, with its
derivatives below its order.

Each read-out `(j, output, carrier)` adds the variable `j` times `carrier` to `output`,
`(x, false)` for a real variable or the real part of a complex one, `(x, true)` for its
imaginary part, in the lab frame.
"""
function _vdp_trig_deriv(
    ω::Num,
    t::Num,
    k::Int,
    is_cosine::Bool,
    trig_cache::Dict{Tuple{BasicSymbolic{SymReal},Bool},Num},
)::Num
    if iszero(ω)
        return (k == 0 && is_cosine) ? Num(1) : Num(0)
    end
    shift = mod(k + (is_cosine ? 0 : 3), 4)
    trig_is_cos = (shift == 0 || shift == 2)
    trig_sign = (shift == 1 || shift == 2) ? -1 : 1
    ωu = unwrap(ω)
    trig = get!(trig_cache, (ωu, trig_is_cos)) do
        θ = ω * t
        return trig_is_cos ? cos(θ) : sin(θ)
    end
    factor = k == 0 ? trig : (k == 1 ? ω * trig : (ω^k) * trig)
    return trig_sign == 1 ? factor : -factor
end

function _vdp_linear_combo(
    terms::Vector{Tuple{Num,Int,Num,Bool}},
    t::Num,
    k::Int,
    trig_cache::Dict{Tuple{BasicSymbolic{SymReal},Bool},Num},
)::Num
    acc = Num(0)
    has_term = false
    for (amp, sgn, ω, is_cos) in terms
        c = _vdp_trig_deriv(ω, t, k, is_cos, trig_cache)
        isequal(c, 0) && continue
        term = sgn == 1 ? amp * c : -amp * c
        acc = has_term ? acc + term : term
        has_term = true
    end
    return acc
end

function _vdp_sub_rhs(rhs, rules::Dict{Num,Num})::Num
    u = unwrap(rhs)
    has_d = any(Symbolics.is_derivative, get_variables(u))
    sub = substitute_all(Num(u), rules)
    return has_d ? expand_derivatives(sub) : sub
end

function _vdp_extract_parameters(
    exprs::Vector{Num}, vars::Vector{HarmonicVariable}, ft::Num, st::Num
)::Vector{Num}
    excluded = Set{BasicSymbolic{SymReal}}()
    push!(excluded, unwrap(ft))
    push!(excluded, unwrap(st))
    for hv in vars
        push!(excluded, unwrap(hv.symbol))
    end
    params = Num[]
    seen = Set{BasicSymbolic{SymReal}}()
    for expr in exprs
        for v in get_variables(unwrap(expr))
            Symbolics.is_derivative(v) && continue
            (v in excluded || v in seen) && continue
            push!(seen, v)
            push!(params, Num(v))
        end
    end
    for hv in vars
        for v in get_variables(unwrap(hv.ω))
            (v in excluded || v in seen) && continue
            push!(seen, v)
            push!(params, Num(v))
        end
    end
    return params
end

struct _VdpBlock
    kind::UInt8 # 0=unrotated, 1=real2, 2=complex1, 3=general
    start_idx::Int
    end_idx::Int
    order::Int
    states::Vector{Num}
    ω::Num
    frozen1::Num
    frozen2::Num
    part_terms::Vector{Vector{Tuple{Num,Int,Num,Bool}}}
    part_dterms::Vector{Vector{Tuple{Num,Int,Num,Bool}}}
end

function _van_der_Pol_field(
    eom::QuestBase.DifferentialEquation, ft::Num, st::Num; check_harmonic::Bool=true
)
    orders = QuestBase.derivative_orders(eom)
    dEOM = copy(eom)
    first_order_transform!(dEOM, ft)

    check_harmonic &&
        !is_harmonic(dEOM, ft) &&
        error("The differential equation is not harmonic in ", ft, " !")

    rules = Dict{Num,Num}()
    vars = HarmonicVariable[]
    readouts = Tuple{Int,Tuple{Num,Bool},FourierComponent}[]
    constant = FourierComponent(Num(0), Num(1), Num(0))
    read!(output, carrier) = push!(readouts, (length(vars), output, carrier))
    trig_cache = Dict{Tuple{BasicSymbolic{SymReal},Bool},Num}()

    # Block descriptors so we can substitute all states first, then solve each natural
    # variable's derivative block independently (in closed form for standard orders).
    blocks = _VdpBlock[]
    empty_terms = Vector{Tuple{Num,Int,Num,Bool}}[]
    uv_idx = 1
    a_idx = 1
    ft_u = unwrap(ft)
    for nvar in QuestBase.natural_variables(eom)
        parts = QuestBase.parts(eom, nvar)
        n = orders[first(parts)]
        complex = haskey(eom.complex_variables, nvar)
        state(part, k) = Num(lower_varname(unwrap(part), ft_u, k))
        start_idx = length(vars) + 1
        if !is_rotated(eom, nvar) && !(complex && n == 1)
            top_states = Num[]
            for (p, part) in enumerate(parts)
                for k in 0:(n - 1)
                    st_k = state(part, k)
                    k == n - 1 && push!(top_states, st_k)
                    rule, hvar = create_harmonic_variable(
                        st_k, Num(0), st, ZeroHarmonic; new_symbol="a" * string(a_idx)
                    )
                    rules[st_k] = rule
                    push!(vars, hvar)
                    k == 0 && read!((nvar, p == 2), constant)
                    a_idx += 1
                end
            end
            push!(
                blocks,
                _VdpBlock(
                    0x00,
                    start_idx,
                    length(vars),
                    n,
                    top_states,
                    Num(0),
                    Num(0),
                    Num(0),
                    empty_terms,
                    empty_terms,
                ),
            )
            continue
        end

        if !complex && n == 2 && length(eom.harmonics[nvar]) == 1
            ω = first(eom.harmonics[nvar])
            _, hvar_u = create_harmonic_variable(
                nvar, ω, st, CosineQuadrature; new_symbol="u" * string(uv_idx)
            )
            _, hvar_v = create_harmonic_variable(
                nvar, ω, st, SineQuadrature; new_symbol="v" * string(uv_idx)
            )
            u, v = hvar_u.symbol, hvar_v.symbol
            c = _vdp_trig_deriv(ω, ft, 0, true, trig_cache)
            s = _vdp_trig_deriv(ω, ft, 0, false, trig_cache)
            x0 = u * c - v * s
            x1 = -ω * u * s - ω * v * c
            x2_frozen = -(ω^2) * x0
            rules[state(nvar, 0)] = x0
            rules[state(nvar, 1)] = x1
            push!(vars, hvar_u)
            read!((nvar, false), FourierComponent(ω, Num(1), Num(0)))
            push!(vars, hvar_v)
            read!((nvar, false), FourierComponent(ω, Num(0), Num(-1)))
            uv_idx += 1
            push!(
                blocks,
                _VdpBlock(
                    0x01,
                    start_idx,
                    length(vars),
                    2,
                    Num[state(nvar, 1)],
                    ω,
                    x2_frozen,
                    Num(0),
                    empty_terms,
                    empty_terms,
                ),
            )
            continue
        end

        if complex && n == 1 && length(rotations(eom, nvar)) == 1
            ω = first(rotations(eom, nvar))
            hvar_u, hvar_v = complex_amplitude_variables(nvar, ω, st, uv_idx)
            u, v = hvar_u.symbol, hvar_v.symbol
            re_part, im_part = parts[1], parts[2]
            if iszero(ω)
                rules[state(re_part, 0)] = u
                rules[state(im_part, 0)] = v
                dr_frozen, di_frozen = Num(0), Num(0)
            else
                c = _vdp_trig_deriv(ω, ft, 0, true, trig_cache)
                s = _vdp_trig_deriv(ω, ft, 0, false, trig_cache)
                rules[state(re_part, 0)] = u * c + v * s
                rules[state(im_part, 0)] = v * c - u * s
                dr_frozen = -ω * u * s + ω * v * c
                di_frozen = -ω * v * s - ω * u * c
            end
            push!(vars, hvar_u)
            read!((nvar, false), FourierComponent(ω, Num(1), Num(0)))
            iszero(ω) || read!((nvar, true), FourierComponent(ω, Num(0), Num(-1)))
            push!(vars, hvar_v)
            iszero(ω) || read!((nvar, false), FourierComponent(ω, Num(0), Num(1)))
            read!((nvar, true), FourierComponent(ω, Num(1), Num(0)))
            uv_idx += 1
            push!(
                blocks,
                _VdpBlock(
                    0x02,
                    start_idx,
                    length(vars),
                    1,
                    Num[state(re_part, 0), state(im_part, 0)],
                    ω,
                    dr_frozen,
                    di_frozen,
                    empty_terms,
                    empty_terms,
                ),
            )
            continue
        end

        # General rotated block (higher order or multi-harmonic)
        part_terms = [Tuple{Num,Int,Num,Bool}[] for _ in parts]
        part_dterms = [Tuple{Num,Int,Num,Bool}[] for _ in parts]
        if complex
            for ω in rotations(eom, nvar)
                hvar_u, hvar_v = complex_amplitude_variables(nvar, ω, st, uv_idx)
                u, v = hvar_u.symbol, hvar_v.symbol
                du, dv = d(u, st), d(v, st)
                push!(part_terms[1], (u, 1, ω, true), (v, 1, ω, false))
                push!(part_terms[2], (v, 1, ω, true), (u, -1, ω, false))
                push!(part_dterms[1], (du, 1, ω, true), (dv, 1, ω, false))
                push!(part_dterms[2], (dv, 1, ω, true), (du, -1, ω, false))
                push!(vars, hvar_u)
                read!((nvar, false), FourierComponent(ω, Num(1), Num(0)))
                iszero(ω) || read!((nvar, true), FourierComponent(ω, Num(0), Num(-1)))
                push!(vars, hvar_v)
                iszero(ω) || read!((nvar, false), FourierComponent(ω, Num(0), Num(1)))
                read!((nvar, true), FourierComponent(ω, Num(1), Num(0)))
                uv_idx += 1
            end
        else
            for ω in eom.harmonics[nvar]
                if iszero(ω)
                    _, hvar = create_harmonic_variable(
                        nvar, Num(0), st, ZeroHarmonic; new_symbol="a" * string(a_idx)
                    )
                    a = hvar.symbol
                    push!(part_terms[1], (a, 1, Num(0), true))
                    push!(part_dterms[1], (d(a, st), 1, Num(0), true))
                    push!(vars, hvar)
                    read!((nvar, false), constant)
                    a_idx += 1
                    continue
                end
                _, hvar_u = create_harmonic_variable(
                    nvar, ω, st, CosineQuadrature; new_symbol="u" * string(uv_idx)
                )
                _, hvar_v = create_harmonic_variable(
                    nvar, ω, st, SineQuadrature; new_symbol="v" * string(uv_idx)
                )
                u, v = hvar_u.symbol, hvar_v.symbol
                push!(part_terms[1], (u, 1, ω, true), (v, -1, ω, false))
                push!(part_dterms[1], (d(u, st), 1, ω, true), (d(v, st), -1, ω, false))
                push!(vars, hvar_u)
                read!((nvar, false), FourierComponent(ω, Num(1), Num(0)))
                push!(vars, hvar_v)
                read!((nvar, false), FourierComponent(ω, Num(0), Num(-1)))
                uv_idx += 1
            end
        end
        top_states = Num[state(part, n - 1) for part in parts]
        for (p, part) in enumerate(parts)
            for k in 0:(n - 1)
                rules[state(part, k)] = _vdp_linear_combo(part_terms[p], ft, k, trig_cache)
            end
        end
        push!(
            blocks,
            _VdpBlock(
                0x03,
                start_idx,
                length(vars),
                n,
                top_states,
                Num(0),
                Num(0),
                Num(0),
                part_terms,
                part_dterms,
            ),
        )
    end

    raw_exprs = Num[]
    transforms = Vector{FieldTransform}(undef, length(vars))
    for blk in blocks
        if blk.kind == 0x00
            idx = blk.start_idx
            n = blk.order
            for top_st in blk.states
                for _ in 0:(n - 2)
                    push!(raw_exprs, vars[idx + 1].symbol)
                    transforms[idx] = FieldTransform(0x00, length(raw_exprs), 0, Num(0))
                    idx += 1
                end
                push!(raw_exprs, _vdp_sub_rhs(dEOM.equations[top_st].rhs, rules))
                transforms[idx] = FieldTransform(0x00, length(raw_exprs), 0, Num(0))
                idx += 1
            end
        elseif blk.kind == 0x01
            rhs_sub = _vdp_sub_rhs(dEOM.equations[blk.states[1]].rhs, rules)
            push!(raw_exprs, rhs_sub - blk.frozen1)
            src = length(raw_exprs)
            transforms[blk.start_idx] = FieldTransform(0x01, src, 0, blk.ω)
            transforms[blk.start_idx + 1] = FieldTransform(0x02, src, 0, blk.ω)
        elseif blk.kind == 0x02
            rhs_r = _vdp_sub_rhs(dEOM.equations[blk.states[1]].rhs, rules)
            rhs_i = _vdp_sub_rhs(dEOM.equations[blk.states[2]].rhs, rules)
            if iszero(blk.ω)
                push!(raw_exprs, rhs_r)
                transforms[blk.start_idx] = FieldTransform(
                    0x00, length(raw_exprs), 0, Num(0)
                )
                push!(raw_exprs, rhs_i)
                transforms[blk.start_idx + 1] = FieldTransform(
                    0x00, length(raw_exprs), 0, Num(0)
                )
            else
                push!(raw_exprs, rhs_r - blk.frozen1)
                src_r = length(raw_exprs)
                push!(raw_exprs, rhs_i - blk.frozen2)
                src_i = length(raw_exprs)
                transforms[blk.start_idx] = FieldTransform(0x03, src_r, src_i, blk.ω)
                transforms[blk.start_idx + 1] = FieldTransform(0x04, src_r, src_i, blk.ω)
            end
        else
            n = blk.order
            block_vars = vars[blk.start_idx:blk.end_idx]
            block_eqs = Equation[]
            sizehint!(block_eqs, length(block_vars))
            for p in eachindex(blk.states)
                rhs_top = _vdp_sub_rhs(dEOM.equations[blk.states[p]].rhs, rules)
                lhs_top =
                    _vdp_linear_combo(blk.part_dterms[p], ft, n - 1, trig_cache) +
                    _vdp_linear_combo(blk.part_terms[p], ft, n, trig_cache)
                push!(block_eqs, lhs_top ~ rhs_top)
                for k in (n - 2):-1:0
                    push!(
                        block_eqs,
                        _vdp_linear_combo(blk.part_dterms[p], ft, k, trig_cache) ~ Num(0),
                    )
                end
            end
            block_eom = HarmonicEquation(block_eqs, block_vars, Num[], dEOM)
            block_syms = Num[hv.symbol for hv in block_vars]
            rearrange!(block_eom, d(block_syms, st))
            for (offset, eq) in enumerate(block_eom.equations)
                push!(raw_exprs, eq.lhs)
                transforms[blk.start_idx + offset - 1] = FieldTransform(
                    0x00, length(raw_exprs), 0, Num(0)
                )
            end
        end
    end
    parameters = _vdp_extract_parameters(raw_exprs, vars, ft, st)
    return raw_exprs, transforms, vars, readouts, parameters
end

function van_der_Pol(eom::QuestBase.DifferentialEquation, t::Num; check_harmonic::Bool=true)
    orders = QuestBase.derivative_orders(eom)
    dEOM = copy(eom)
    first_order_transform!(dEOM, t)

    check_harmonic &&
        !is_harmonic(dEOM, t) &&
        error("The differential equation is not harmonic in ", t, " !")
    rules = Dict{Num,Num}()
    lhs_rules = Dict{Num,Num}()
    vars = HarmonicVariable[]
    readouts = Tuple{Int,Tuple{Num,Bool},FourierComponent}[]
    constant = FourierComponent(Num(0), Num(1), Num(0))
    read!(output, carrier) = push!(readouts, (length(vars), output, carrier))
    trig_cache = Dict{Tuple{BasicSymbolic{SymReal},Bool},Num}()

    # keep count to label new variables
    uv_idx = 1
    a_idx = 1
    t_u = unwrap(t)
    for nvar in QuestBase.natural_variables(eom)
        parts = QuestBase.parts(eom, nvar)
        n = orders[first(parts)]
        complex = haskey(eom.complex_variables, nvar)
        state(part, k) = Num(lower_varname(unwrap(part), t_u, k))
        if !is_rotated(eom, nvar) && !(complex && n == 1)
            # the variable and its derivatives below its order, as the lowering names them;
            # each reads out as itself
            for (p, part) in enumerate(parts), k in 0:(n - 1)
                st_k = state(part, k)
                rule, hvar = create_harmonic_variable(
                    st_k, Num(0), t, ZeroHarmonic; new_symbol="a" * string(a_idx)
                )
                rules[st_k] = rule
                lhs_rules[st_k] = d(hvar.symbol, t)
                push!(vars, hvar)
                k == 0 && read!((nvar, p == 2), constant)
                a_idx += 1
            end
            continue
        end
        part_terms = [Tuple{Num,Int,Num,Bool}[] for _ in parts]
        part_dterms = [Tuple{Num,Int,Num,Bool}[] for _ in parts]
        if complex
            for ω in rotations(eom, nvar)
                hvar_u, hvar_v = complex_amplitude_variables(nvar, ω, t, uv_idx)
                u, v = hvar_u.symbol, hvar_v.symbol
                du, dv = d(u, t), d(v, t)
                push!(part_terms[1], (u, 1, ω, true), (v, 1, ω, false))
                push!(part_terms[2], (v, 1, ω, true), (u, -1, ω, false))
                push!(part_dterms[1], (du, 1, ω, true), (dv, 1, ω, false))
                push!(part_dterms[2], (dv, 1, ω, true), (du, -1, ω, false))
                push!(vars, hvar_u)
                read!((nvar, false), FourierComponent(ω, Num(1), Num(0)))
                iszero(ω) || read!((nvar, true), FourierComponent(ω, Num(0), Num(-1)))
                push!(vars, hvar_v)
                iszero(ω) || read!((nvar, false), FourierComponent(ω, Num(0), Num(1)))
                read!((nvar, true), FourierComponent(ω, Num(1), Num(0)))
                uv_idx += 1
            end
        else
            for ω in eom.harmonics[nvar]
                if iszero(ω)
                    _, hvar = create_harmonic_variable(
                        nvar, Num(0), t, ZeroHarmonic; new_symbol="a" * string(a_idx)
                    )
                    a = hvar.symbol
                    push!(part_terms[1], (a, 1, Num(0), true))
                    push!(part_dterms[1], (d(a, t), 1, Num(0), true))
                    push!(vars, hvar)
                    read!((nvar, false), constant)
                    a_idx += 1
                    continue
                end
                _, hvar_u = create_harmonic_variable(
                    nvar, ω, t, CosineQuadrature; new_symbol="u" * string(uv_idx)
                )
                _, hvar_v = create_harmonic_variable(
                    nvar, ω, t, SineQuadrature; new_symbol="v" * string(uv_idx)
                )
                u, v = hvar_u.symbol, hvar_v.symbol
                push!(part_terms[1], (u, 1, ω, true), (v, -1, ω, false))
                push!(part_dterms[1], (d(u, t), 1, ω, true), (d(v, t), -1, ω, false))
                push!(vars, hvar_u)
                read!((nvar, false), FourierComponent(ω, Num(1), Num(0)))
                push!(vars, hvar_v)
                read!((nvar, false), FourierComponent(ω, Num(0), Num(-1)))
                uv_idx += 1
            end
        end
        for (p, part) in enumerate(parts)
            ansatz_k = _vdp_linear_combo(part_terms[p], t, 0, trig_cache)
            for k in 0:(n - 1)
                st_k = state(part, k)
                rules[st_k] = ansatz_k
                ansatz_next = _vdp_linear_combo(part_terms[p], t, k + 1, trig_cache)
                lhs_rules[st_k] =
                    _vdp_linear_combo(part_dterms[p], t, k, trig_cache) + ansatz_next
                ansatz_k = ansatz_next
            end
        end
    end
    eqs = Equation[
        let rhs_n = Num(eq.rhs)
            rhs_sub = haskey(rules, rhs_n) ? rules[rhs_n] : _vdp_sub_rhs(eq.rhs, rules)
            lhs_rules[st_var] ~ rhs_sub
        end for (st_var, eq) in dEOM.equations
    ]
    return HarmonicEquation(eqs, vars, eom), readouts
end

"""
$(TYPEDSIGNATURES)

The terms ``(A + iB) e^{-i\\nu t}`` of a complex variable ``a = z e^{-i\\omega t}`` whose
amplitude ``z = z_r + i z_i`` has the real Fourier series `real` and `imaginary`: a harmonic
``c \\cos\\nu t + s \\sin\\nu t`` of ``z`` gives ``(c + is)/2`` at ``\\omega + \\nu`` and
``(c - is)/2`` at ``\\omega - \\nu``.
"""
function complex_amplitude(
    real::Vector{FourierComponent}, imaginary::Vector{FourierComponent}, ω::Num
)
    same(a, b) = isequal(Symbolics.expand(a - b), 0)
    frequencies = Num[]
    for c in [real; imaginary]
        any(ν -> same(ν, c.frequency), frequencies) || push!(frequencies, c.frequency)
    end
    coefficients(series, ν) = (
        sum(c -> c.cosine, filter(c -> same(c.frequency, ν), series); init=Num(0)),
        sum(c -> c.sine, filter(c -> same(c.frequency, ν), series); init=Num(0)),
    )
    terms = FourierComponent[]
    for ν in frequencies
        (cᵣ, sᵣ), (cᵢ, sᵢ) = coefficients(real, ν), coefficients(imaginary, ν)
        candidates = if isequal(ν, 0)
            [(ω, cᵣ, cᵢ)]
        else
            [(ω + ν, (cᵣ - sᵢ) / 2, (cᵢ + sᵣ) / 2), (ω - ν, (cᵣ + sᵢ) / 2, (cᵢ - sᵣ) / 2)]
        end
        for (frequency, cosine, sine) in candidates
            # the halves of the lab-frame parts combine into one fraction
            cosine, sine = map((cosine, sine)) do c
                return Symbolics.simplify_fractions(Symbolics.expand(c))
            end
            iszero(cosine) && iszero(sine) && continue
            push!(terms, FourierComponent(frequency, cosine, sine))
        end
    end
    return terms
end

function complex_amplitude_with_probes(
    real::Vector{FourierComponent},
    imaginary::Vector{FourierComponent},
    real_probes::Matrix{FourierComponent},
    imaginary_probes::Matrix{FourierComponent},
    ω::Num,
)
    same(a, b) = isequal(Symbolics.expand(a - b), 0)
    frequencies = Num[]
    for c in [real; imaginary]
        any(ν -> same(ν, c.frequency), frequencies) || push!(frequencies, c.frequency)
    end
    ncols = size(real_probes, 2)
    terms = FourierComponent[]
    probe_rows = Vector{Vector{FourierComponent}}()
    simp(x) = iszero(x) ? Num(0) : Symbolics.simplify_fractions(Symbolics.expand(x))
    for ν in frequencies
        r_idxs = findall(c -> same(c.frequency, ν), real)
        i_idxs = findall(c -> same(c.frequency, ν), imaginary)
        cᵣ = sum((real[idx].cosine for idx in r_idxs); init=Num(0))
        sᵣ = sum((real[idx].sine for idx in r_idxs); init=Num(0))
        cᵢ = sum((imaginary[idx].cosine for idx in i_idxs); init=Num(0))
        sᵢ = sum((imaginary[idx].sine for idx in i_idxs); init=Num(0))

        pcᵣ = Num[
            sum((real_probes[idx, j].cosine for idx in r_idxs); init=Num(0)) for
            j in 1:ncols
        ]
        psᵣ = Num[
            sum((real_probes[idx, j].sine for idx in r_idxs); init=Num(0)) for j in 1:ncols
        ]
        pcᵢ = Num[
            sum((imaginary_probes[idx, j].cosine for idx in i_idxs); init=Num(0)) for
            j in 1:ncols
        ]
        psᵢ = Num[
            sum((imaginary_probes[idx, j].sine for idx in i_idxs); init=Num(0)) for
            j in 1:ncols
        ]

        candidates = if isequal(ν, 0)
            [(ω, cᵣ, cᵢ, pcᵣ, pcᵢ)]
        else
            [
                (
                    ω + ν,
                    (cᵣ - sᵢ) / 2,
                    (cᵢ + sᵣ) / 2,
                    Num[(pcᵣ[j] - psᵢ[j]) / 2 for j in 1:ncols],
                    Num[(pcᵢ[j] + psᵣ[j]) / 2 for j in 1:ncols],
                ),
                (
                    ω - ν,
                    (cᵣ + sᵢ) / 2,
                    (cᵢ - sᵣ) / 2,
                    Num[(pcᵣ[j] + psᵢ[j]) / 2 for j in 1:ncols],
                    Num[(pcᵢ[j] - psᵣ[j]) / 2 for j in 1:ncols],
                ),
            ]
        end
        for (frequency, cosine, sine, pcos, psin) in candidates
            cosine = simp(cosine)
            sine = simp(sine)
            pcos_s = Num[simp(x) for x in pcos]
            psin_s = Num[simp(x) for x in psin]
            if iszero(cosine) && iszero(sine) && all(iszero, pcos_s) && all(iszero, psin_s)
                continue
            end
            push!(terms, FourierComponent(frequency, cosine, sine))
            push!(
                probe_rows,
                FourierComponent[
                    FourierComponent(frequency, pcos_s[j], psin_s[j]) for j in 1:ncols
                ],
            )
        end
    end
    probe_mat = Matrix{FourierComponent}(undef, length(terms), ncols)
    for i in eachindex(terms), j in 1:ncols
        probe_mat[i, j] = probe_rows[i][j]
    end
    return terms, probe_mat
end
