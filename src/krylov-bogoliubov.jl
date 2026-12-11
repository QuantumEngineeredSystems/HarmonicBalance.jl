"""
$(TYPEDSIGNATURES)

Apply the Krylov-Bogoliubov averaging method to a specific `order` to obtain a set of ODEs (the slow-flow equations) governing the harmonics of `diff_eom`.

`diff_eom` is lowered to first order and put in the frames of its variables, giving
`du/dT = f(u, t)` with `f` periodic in the fast time `t`. A second-order variable with a
harmonic rotates by van der Pol, `x = u cos(ωt) - v sin(ωt)`, and a complex first-order
variable as `a = (u + i v) e^{-iωt}`. A real variable without harmonics, of any order, is
averaged as it is, so the method also gives the high-frequency expansion of an equation with
fast terms. A real variable of an order other than two has no rotating frame, so a harmonic
on it errors. A near-identity change of variables then removes the time dependence
order by order, leaving the autonomous slow flow `Σₙ gₙ / n!`. Each order solves a
homological equation `∂ₜWₙ = gₙ - Kₙ` for the generator `Wₙ` of the Lie transform, where
`Kₙ` collects the lower orders through Deprit's recursion (Hori-Deprit averaging):
`gₙ` is the average of `Kₙ` and `Wₙ` the zero-mean antiderivative of its oscillating part.
Both are read off the Fourier series of `Kₙ` in `t`.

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
    # a force on each natural equation, before dividing by the mass, follows the averaging
    # to give the `forcing`
    probed, forces = add_probe_forces(diff_eom, fast_time)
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
    averaged, series = lie_transform(
        field, get_variables(eom), fast_time, order, reflected, carriers, natural
    )
    eom.equations = averaged .~ getfield.(eom.equations, :rhs)
    # the natural variables follow from the averaged ones by the near-identity transformation
    eom.ansatz = Dict{Num,Vector{FourierComponent}}()
    natural_variables = [collect(keys(dEOM.complex_variables)); get_variables(dEOM)]
    for (k, (x, imaginary)) in enumerate(outputs)
        # the derivatives a lowering adds are no variables of the system
        (imaginary || !any(isequal(x), natural_variables)) && continue
        j = findfirst(isequal((x, true)), outputs)
        eom.ansatz[x] = if isnothing(j)
            series[k]
        else
            ω = eom.variables[findfirst(isequal((x, true)), readouts)].ω
            complex_amplitude(series[k], series[j], ω)
        end
    end
    return remove_probe_forces!(eom, forces, dEOM)
end
function proper_krylov_system(diff_eom::QuestBase.DifferentialEquation, order::Int)
    order < 1 && error("The order of the Krylov-Bogoliubov method must be at least 1!")
    imaginary_parts = [last(parts) for parts in values(diff_eom.complex_variables)]
    for x in get_variables(diff_eom)
        any(isequal(x), imaginary_parts) && continue
        harmonics = diff_eom.harmonics[x]
        length(harmonics) > 1 &&
            error("Krylov-Bogoliubov method only supports a single harmonic per variable!")
        complex = any(parts -> isequal(first(parts), x), values(diff_eom.complex_variables))
        n = QuestBase.derivative_order(diff_eom, x)
        if complex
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

The harmonic equations of `eom` lowered to first order and put in the frames of its
variables, a system `du/dt = f(u, t)` in the slow variables `u` that Krylov-Bogoliubov
averaging takes:
- a second-order variable `x` with a harmonic rotates by van der Pol: `x = u cos(ωt) - v sin(ωt)`
  and `ẋ = -ω u sin(ωt) - ω v cos(ωt)`;
- a complex variable `a = aᵣ + i aᵢ` rotates as `a = (u + i v) e^{-iωt}`, at `ω = 0` if it has
  no harmonic;
- a real variable without harmonics is averaged as it is: it and its derivatives below its
  order are slow variables.
"""
function van_der_Pol(eom::QuestBase.DifferentialEquation, t::Num)
    orders = OrderedDict(
        x => QuestBase.derivative_order(eom, x) for x in get_variables(eom)
    )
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
    imaginary_parts = [last(parts) for parts in values(eom.complex_variables)]
    for (nvar, n) in orders
        any(isequal(nvar), imaginary_parts) && continue
        i = findfirst(parts -> isequal(first(parts), nvar), eom.complex_variables)
        if !isnothing(i)
            ω = Num(first(rotations(eom, nvar)))
            u = declare_variable("u" * string(uv_idx), t)
            v = declare_variable("v" * string(uv_idx), t)
            for (symbol, kind) in ((u, RealPart), (v, ImaginaryPart))
                name =
                    QuestBase.kind_label(kind) * "_{" * var_name(i) * "," * string(ω) * "}"
                push!(vars, HarmonicVariable(symbol, name, kind, ω, i))
            end
            re, im = eom.complex_variables[i]
            c, s = cos(ω * t), sin(ω * t)
            rules[re] = u * c + v * s
            rules[im] = v * c - u * s
            uv_idx += 1
        elseif !is_rotated(eom, nvar)
            # the variable and its derivatives below its order, as the lowering names them;
            # each reads out as itself
            for k in 0:(n - 1)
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

The terms `(A + iB) e^{-iνt}` of a complex variable `a = z e^{-iωt}` whose amplitude
`z = zᵣ + i zᵢ` has the real Fourier series `real` and `imaginary`: a harmonic
`c cos(νt) + s sin(νt)` of `z` gives `(c + is)/2` at `ω + ν` and `(c - is)/2` at `ω - ν`.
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
