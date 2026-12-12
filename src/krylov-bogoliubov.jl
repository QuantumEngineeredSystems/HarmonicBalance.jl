"""
$(TYPEDSIGNATURES)

Apply the Krylov-Bogoliubov averaging method to a specific `order` to obtain a set of ODEs (the slow-flow equations) governing the harmonics of `diff_eom`.

`diff_eom` is lowered to first order and put in the frame of each harmonic, giving
``\\dot u = f(u, t)`` with ``f`` periodic in the fast time ``t``: by van der Pol for a real
second-order variable, as ``(u + i v) e^{-i\\omega t}`` for a complex first-order one. A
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
    eom = van_der_Pol(probed, fast_time)

    eom = slow_flow(eom; fast_time=fast_time, slow_time=slow_time, degree=2)

    rearrange!(eom, d(get_variables(eom), slow_time))
    field = Num[eq.lhs for eq in eom.equations]
    # the ansatz u cos(ωt) - v sin(ωt) of `van_der_Pol` turns into u cos(ωt) + v sin(ωt)
    reflected = [hvar.kind == SineQuadrature for hvar in eom.variables]
    # each natural variable is the sum of its variables times their carriers; the parts of
    # a complex variable are read out on their own, as its complex amplitude
    readouts = [
        (hvar.natural_variable, hvar.kind == ImaginaryPart) for hvar in eom.variables
    ]
    outputs = unique(readouts)
    natural = [only(findall(isequal(r), outputs)) for r in readouts]
    carriers = map(eom.variables) do hvar
        ω = hvar.ω
        hvar.kind == SineQuadrature && return FourierComponent(ω, Num(0), Num(-1))
        hvar.kind == CosineQuadrature && return FourierComponent(ω, Num(1), Num(0))
        return FourierComponent(Num(0), Num(1), Num(0))
    end
    averaged, series, last_order = lie_transform(
        field, get_variables(eom), fast_time, order, reflected, carriers, natural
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
        eom.ansatz[x] = if isnothing(j)
            series[k]
        else
            ω = eom.variables[findfirst(isequal((x, true)), readouts)].ω
            complex_amplitude(series[k], series[j], ω)
        end
    end
    return remove_probes!(eom, probes, dEOM)
end
function proper_krylov_system(diff_eom::QuestBase.DifferentialEquation, order::Int)
    order < 1 && error("The order of the Krylov-Bogoliubov method must be at least 1!")
    orders = QuestBase.derivative_orders(diff_eom)
    for x in QuestBase.natural_variables(diff_eom)
        length(diff_eom.harmonics[x]) > 1 &&
            error("Krylov-Bogoliubov method only supports a single harmonic per variable!")
        n = orders[first(QuestBase.parts(diff_eom, x))]
        if haskey(diff_eom.complex_variables, x)
            n == 1 || error(
                "Krylov-Bogoliubov method supports complex variables of first order, but \
                $x is of order $n.",
            )
        elseif is_rotated(diff_eom, x) && n != 2
            error(
                "The real variable $x is of order $n, so it has no rotating frame: only a \
                second-order variable rotates, as `u cos(ωt) - v sin(ωt)`. Remove its \
                harmonic; Krylov-Bogoliubov averages a variable without harmonics as it is."
            )
        end
    end
    return nothing
end

"""
$(TYPEDSIGNATURES)

`eom` lowered to first order and put in the frame of each harmonic, the system
``\\dot u = f(u, t)`` that Krylov-Bogoliubov averages:
``x = u \\cos\\omega t - v \\sin\\omega t`` for a real second-order variable,
``a = (u + i v) e^{-i\\omega t}`` for a complex one, and a variable without harmonics as it
is, with its derivatives below its order.
"""
function van_der_Pol(eom::QuestBase.DifferentialEquation, t::Num)
    orders = QuestBase.derivative_orders(eom)
    dEOM = deepcopy(eom)
    first_order_transform!(dEOM, t)

    !is_harmonic(dEOM, t) && error("The differential equation is not harmonic in ", t, " !")
    eqs = get_equations(dEOM)
    rules = Dict{Num,Num}()
    vars = HarmonicVariable[]

    # keep count to label new variables
    uv_idx = 1
    a_idx = 1
    D = Differential(t)
    for nvar in QuestBase.natural_variables(eom)
        if haskey(eom.complex_variables, nvar)
            ω = Num(first(rotations(eom, nvar)))
            hvar_u, hvar_v = complex_amplitude_variables(nvar, ω, t, uv_idx)
            append!(vars, (hvar_u, hvar_v))
            u, v = hvar_u.symbol, hvar_v.symbol
            re, im = eom.complex_variables[nvar]
            c, s = cos(ω * t), sin(ω * t)
            rules[re] = u * c + v * s
            rules[im] = v * c - u * s
            uv_idx += 1
        elseif !is_rotated(eom, nvar)
            # the variable and its derivatives below its order, as the lowering names them;
            # each reads out as itself
            for k in 0:(orders[nvar] - 1)
                state = Num(lower_varname(unwrap(nvar), unwrap(t), k))
                rule, hvar = create_harmonic_variable(
                    state, Num(0), t, ZeroHarmonic; new_symbol="a" * string(a_idx)
                )
                rules[state] = rule
                push!(vars, hvar)
                a_idx += 1
            end
        else
            # each variable rotates at its own harmonic; the harmonics may be
            # commensurate (e.g. ω and 3ω) but need not be equal
            ω = first(eom.harmonics[nvar])
            rule_u, hvar_u = create_harmonic_variable(
                nvar, ω, t, CosineQuadrature; new_symbol="u" * string(uv_idx)
            )
            rule_v, hvar_v = create_harmonic_variable(
                nvar, ω, t, SineQuadrature; new_symbol="v" * string(uv_idx)
            )
            rule = rule_u - rule_v
            # the ansatz is u cos(ωt) - v sin(ωt); averaging reflects v back to u cos(ωt) + v sin(ωt)
            rules[nvar] = rule

            nvar_t = diff2term(D(unwrap(nvar)))
            vdP_rules = Dict(D(hvar_u.symbol) => 0, D(hvar_v.symbol) => 0)
            rules[nvar_t] = Symbolics.substitute(expand_derivatives(D(rule)), vdP_rules)

            uv_idx += 1
            push!(vars, hvar_u, hvar_v)
        end
    end
    eqs = expand_derivatives.(substitute_all(eqs, rules))
    return HarmonicEquation(eqs, vars, eom)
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
            cosine, sine = Symbolics.expand(cosine), Symbolics.expand(sine)
            iszero(cosine) && iszero(sine) && continue
            push!(terms, FourierComponent(frequency, cosine, sine))
        end
    end
    return terms
end
