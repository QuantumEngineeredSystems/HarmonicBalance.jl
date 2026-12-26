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

    slow_time = isnothing(slow_time) ? (@variables T; T) : slow_time
    fast_time = isnothing(fast_time) ? get_independent_variables(diff_eom)[1] : fast_time

    # check before rearranging: `rearrange_standard!` can hide a variable in a denominator
    assert_averageable(diff_eom, fast_time)

    dEOM = deepcopy(diff_eom)
    !is_rearranged_standard(dEOM) ? rearrange_standard!(dEOM) : nothing
    # a probe on each natural equation, before dividing by the mass, follows the averaging
    # to give the `probe`
    probed, probes = add_probes(diff_eom, fast_time)
    !is_rearranged_standard(probed) ? rearrange_standard!(probed) : nothing
    eom, readouts = van_der_Pol(probed, fast_time)

    eom = slow_flow(eom; fast_time=fast_time, slow_time=slow_time, degree=2)

    rearrange!(eom, d(get_variables(eom), slow_time))
    field = Num[eq.lhs for eq in eom.equations]
    # the ansatz u cos(ωt) - v sin(ωt) of `van_der_Pol` turns into u cos(ωt) + v sin(ωt)
    reflected = [hvar.kind == SineQuadrature for hvar in eom.variables]
    # each natural variable, or the real or imaginary part of a complex one, is the sum of
    # its read-outs in the lab frame
    outputs = unique(getindex.(readouts, 2))
    natural = [findfirst(isequal(output), outputs) for (_, output, _) in readouts]
    averaged, series, last_order = lie_transform(
        field,
        get_variables(eom),
        fast_time,
        order,
        reflected,
        getindex.(readouts, 3),
        natural,
        getindex.(readouts, 1),
    )
    eom.equations = averaged .~ getfield.(eom.equations, :rhs)
    eom.last_order = last_order
    # the natural variables follow from the averaged ones by the near-identity transformation
    eom.ansatz = Dict{Num,Vector{FourierComponent}}()
    natural_variables = QuestBase.natural_variables(dEOM)
    for (k, (x, imaginary)) in enumerate(outputs)
        # the derivatives a lowering adds are no natural variables
        (imaginary || !any(isequal(x), natural_variables)) && continue
        j = findfirst(isequal((x, true)), outputs)
        eom.ansatz[x] =
            isnothing(j) ? series[k] : complex_amplitude(series[k], series[j], Num(0))
    end
    return remove_probes!(eom, probes, dEOM)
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
function van_der_Pol(eom::QuestBase.DifferentialEquation, t::Num)
    orders = QuestBase.derivative_orders(eom)
    dEOM = deepcopy(eom)
    first_order_transform!(dEOM, t)

    !is_harmonic(dEOM, t) && error("The differential equation is not harmonic in ", t, " !")
    eqs = get_equations(dEOM)
    rules = Dict{Num,Num}()
    vars = HarmonicVariable[]
    readouts = Tuple{Int,Tuple{Num,Bool},FourierComponent}[]
    constant = FourierComponent(Num(0), Num(1), Num(0))
    read!(output, carrier) = push!(readouts, (length(vars), output, carrier))

    # keep count to label new variables
    uv_idx = 1
    a_idx = 1
    D = Differential(t)
    for nvar in QuestBase.natural_variables(eom)
        parts = QuestBase.parts(eom, nvar)
        n = orders[first(parts)]
        complex = haskey(eom.complex_variables, nvar)
        state(part, k) = Num(lower_varname(unwrap(part), unwrap(t), k))
        if !is_rotated(eom, nvar) && !(complex && n == 1)
            # the variable and its derivatives below its order, as the lowering names them;
            # each reads out as itself
            for (p, part) in enumerate(parts), k in 0:(n - 1)
                rule, hvar = create_harmonic_variable(
                    state(part, k), Num(0), t, ZeroHarmonic; new_symbol="a" * string(a_idx)
                )
                rules[state(part, k)] = rule
                push!(vars, hvar)
                k == 0 && read!((nvar, p == 2), constant)
                a_idx += 1
            end
            continue
        end
        # the ansatz of each part, and its amplitudes, which the derivatives hold fixed
        ansatz = [Num(0) for _ in parts]
        amplitudes = Num[]
        if complex
            for ω in rotations(eom, nvar)
                hvar_u, hvar_v = complex_amplitude_variables(nvar, ω, t, uv_idx)
                u, v = hvar_u.symbol, hvar_v.symbol
                c, s = cos(ω * t), sin(ω * t)
                ansatz .+= [u * c + v * s, v * c - u * s]
                push!(vars, hvar_u)
                read!((nvar, false), FourierComponent(ω, Num(1), Num(0)))
                iszero(ω) || read!((nvar, true), FourierComponent(ω, Num(0), Num(-1)))
                push!(vars, hvar_v)
                iszero(ω) || read!((nvar, false), FourierComponent(ω, Num(0), Num(1)))
                read!((nvar, true), FourierComponent(ω, Num(1), Num(0)))
                append!(amplitudes, (u, v))
                uv_idx += 1
            end
        else
            for ω in eom.harmonics[nvar]
                if iszero(ω)
                    rule, hvar = create_harmonic_variable(
                        nvar, Num(0), t, ZeroHarmonic; new_symbol="a" * string(a_idx)
                    )
                    push!(vars, hvar)
                    read!((nvar, false), constant)
                    a_idx += 1
                    ansatz[1] += rule
                    push!(amplitudes, hvar.symbol)
                    continue
                end
                rule_u, hvar_u = create_harmonic_variable(
                    nvar, ω, t, CosineQuadrature; new_symbol="u" * string(uv_idx)
                )
                rule_v, hvar_v = create_harmonic_variable(
                    nvar, ω, t, SineQuadrature; new_symbol="v" * string(uv_idx)
                )
                # the ansatz is u cos(ωt) - v sin(ωt); averaging reflects v back to
                # u cos(ωt) + v sin(ωt)
                ansatz[1] += rule_u - rule_v
                push!(vars, hvar_u)
                read!((nvar, false), FourierComponent(ω, Num(1), Num(0)))
                push!(vars, hvar_v)
                read!((nvar, false), FourierComponent(ω, Num(0), Num(-1)))
                append!(amplitudes, (hvar_u.symbol, hvar_v.symbol))
                uv_idx += 1
            end
        end
        frozen = Dict(D(a) => 0 for a in amplitudes)
        for (part, x) in zip(parts, ansatz)
            derivative = x
            for k in 0:(n - 1)
                rules[state(part, k)] = derivative
                derivative = Symbolics.substitute(expand_derivatives(D(derivative)), frozen)
            end
        end
    end
    eqs = expand_derivatives.(substitute_all(eqs, rules))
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
