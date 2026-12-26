"""
    harmonic_ansatz(eom::DifferentialEquation, time::Num; coordinates="Cartesian")

Expand each variable of `diff_eom` using the harmonics assigned to it with `time` as the
time variable. For each harmonic of each variable, instance(s) of `HarmonicVariable` are
automatically created and named.
"""
function harmonic_ansatz(diff_eom::DifferentialEquation, time::Num)
    assert_averageable(diff_eom, time)
    rules, vars = harmonic_variables(diff_eom, time)
    eqs = substitute_all(collect(values(diff_eom.equations)), rules)
    return HarmonicEquation(eqs, vars, diff_eom)
end

"""
The harmonic variables of `diff_eom` with `time` as the time variable, and for each natural
variable the sum of its harmonics that replaces it.
"""
function harmonic_variables(diff_eom::DifferentialEquation, time::Num)
    vars = HarmonicVariable[]
    # keep count to label new variables
    uv_idx = 1
    a_idx = 1
    for nvar in QuestBase.natural_variables(diff_eom)
        complex = haskey(diff_eom.complex_variables, nvar)
        for ω in rotations(diff_eom, nvar)
            if complex # (u + i v) e^{-iωt}
                append!(vars, complex_amplitude_variables(nvar, Num(ω), time, uv_idx))
                uv_idx += 1
            elseif !isequal(ω, 0) # nonzero harmonic - create u,v
                for (kind, symbol) in ((CosineQuadrature, "u"), (SineQuadrature, "v"))
                    _, hvar = create_harmonic_variable(
                        nvar, Num(ω), time, kind; new_symbol=symbol * string(uv_idx)
                    )
                    push!(vars, hvar)
                end
                uv_idx += 1
            else # zero harmonic - create a
                _, hvar = create_harmonic_variable(
                    nvar, Num(ω), time, ZeroHarmonic; new_symbol="a" * string(a_idx)
                )
                a_idx += 1
                push!(vars, hvar)
            end
        end
    end
    rules = Dict{Num,Num}(
        x => sum(terms; init=Num(0)) do (sign, hvar)
            return sign * QuestBase.coordinate_transform(hvar.symbol, hvar.ω, time, hvar.kind)
        end for (x, terms) in ansatz_contributions(diff_eom, vars)
    )
    return rules, vars
end

"""
The real and imaginary parts ``u`` and ``v`` of the amplitude ``(u + i v) e^{-i\\omega t}``
of the complex variable `a`, as harmonic variables numbered `index`.
"""
function complex_amplitude_variables(a::Num, ω::Num, time::Num, index::Int)
    return map(((RealPart, "u"), (ImaginaryPart, "v"))) do (kind, symbol)
        name = QuestBase.kind_label(kind) * "_{" * var_name(a) * "," * string(ω) * "}"
        return HarmonicVariable(
            declare_variable(symbol * string(index), time), name, kind, ω, a
        )
    end
end

"""
The harmonics of the natural variable `x` of `diff_eom`, or the zero harmonic if it has
none.
"""
function rotations(diff_eom::DifferentialEquation, x::Num)
    harmonics = diff_eom.harmonics[x]
    return isempty(harmonics) ? OrderedSet{Num}([Num(0)]) : harmonics
end

"""
The terms of the harmonic ansatz of each variable of `diff_eom`, as a sign and a harmonic
variable of `vars` whose carrier ``\\cos\\omega t``, ``\\sin\\omega t`` or ``1`` it
multiplies. The parts of a complex variable ``(u + i v) e^{-i\\omega t}`` are
``a_r = u \\cos\\omega t + v \\sin\\omega t`` and
``a_i = v \\cos\\omega t - u \\sin\\omega t``.
"""
function ansatz_contributions(
    diff_eom::DifferentialEquation, vars::Vector{HarmonicVariable}
)
    contributions = OrderedDict{Num,Vector{Tuple{Int,HarmonicVariable}}}(
        x => Tuple{Int,HarmonicVariable}[] for x in get_variables(diff_eom)
    )
    # a component at zero frequency is the zero harmonic of its part
    as(hv, kind) = HarmonicVariable(
        hv.symbol,
        hv.name,
        isequal(hv.ω, 0) ? ZeroHarmonic : kind,
        hv.ω,
        hv.natural_variable,
    )
    for hv in vars
        hv.kind == ImaginaryPart && continue
        if hv.kind == RealPart
            v = vars[imaginary_partner(vars, hv)]
            re, im = diff_eom.complex_variables[hv.natural_variable]
            push!(contributions[re], (1, as(hv, CosineQuadrature)))
            push!(contributions[im], (1, as(v, CosineQuadrature)))
            # the sine terms vanish at zero frequency
            isequal(hv.ω, 0) && continue
            push!(contributions[re], (1, as(v, SineQuadrature)))
            push!(contributions[im], (-1, as(hv, SineQuadrature)))
        else
            push!(contributions[hv.natural_variable], (1, hv))
        end
    end
    return contributions
end

function slow_flow!(eom::HarmonicEquation; fast_time::Num, slow_time::Num, degree=2)
    eom.equations = expand_derivatives.(eom.equations) # expand all the derivatives

    # a variable that is not rotated is its own slow variable, and keeps every derivative
    highest = maximum(values(QuestBase.derivative_orders(eom)); init=degree)
    rotated(x) = any(h -> isequal(h.natural_variable, x) && !isequal(h.ω, 0), eom.variables)
    kept(hvar) = rotated(hvar.natural_variable) ? degree : highest + 1

    # fast_time => slow_time for the kept derivatives
    vars = Num[hvar.symbol for hvar in eom.variables]
    new_vars = Num[substitute_all(var, fast_time => slow_time) for var in vars]
    replace0 = map(Pair, vars, new_vars) # zeroth degree derivative is separate since Differential^0 does not work
    replace_degrees = [
        d(var, fast_time, deg) => d(new_var, slow_time, deg) for
        (hvar, var, new_var) in zip(eom.variables, vars, new_vars) for
        deg in 1:(kept(hvar) - 1)
    ]
    replace = flatten([replace0, replace_degrees])

    # the other derivatives are removed
    drop = Pair{Num,Int}[
        d(var, fast_time, k) => 0 for (hvar, var) in zip(eom.variables, vars) for
        k in kept(hvar):highest
    ]

    eqs_dropped = isempty(drop) ? eom.equations : substitute_all(eom.equations, drop)
    eom.equations = substitute_all(eqs_dropped, replace)
    eom.variables = substitute_all(eom.variables, replace)
    replace0_dict = Dict(replace0)
    ansatz = Dict{Num,Vector{FourierComponent}}()
    sizehint!(ansatz, length(eom.ansatz))
    for (x, series) in eom.ansatz
        ansatz[x] = FourierComponent[substitute_all(c, replace0_dict) for c in series]
    end
    eom.ansatz = ansatz
    return nothing
end

"""
    slow_flow(eom::HarmonicEquation; fast_time::Num, slow_time::Num, degree=2)

Removes all derivatives w.r.t `fast_time` (and their products) in `eom` of power `degree`.
In the remaining derivatives, `fast_time` is replaced by `slow_time`. A variable without
harmonics keeps all its derivatives.
"""
function slow_flow(
    eom::HarmonicEquation; fast_time::Num, slow_time::Num, degree=2
)::HarmonicEquation
    new_eq = copy(eom)
    slow_flow!(new_eq; fast_time=fast_time, slow_time=slow_time, degree=degree)
    return new_eq
end

"""
$(TYPEDSIGNATURES)

The harmonic ansatz of `diff_eom` followed by the slow flow, equal to
`slow_flow(harmonic_ansatz(diff_eom, fast_time); fast_time, slow_time, degree)`.

Rather than substituting the ansatz into the equations, expanding every derivative there
and then rewriting the result, each derivative of a natural variable is written down in
closed form and substituted once. For a harmonic ``u(t) f(\\omega t)``, Leibniz' rule gives

```math
\\frac{d^k}{dt^k} \\left[u f(\\omega t)\\right] = \\sum_j \\binom{k}{j} u^{(j)} \\omega^{k-j} f^{(k-j)}(\\omega t) \\,,
```

and the slow flow turns ``u^{(j)}`` into the ``j``-th derivative of ``u(T)`` in the slow
time for `j < degree` and drops it for `j ≥ degree`. A variable without harmonics keeps all
its derivatives.
"""
function slow_flow_ansatz(
    diff_eom::DifferentialEquation; fast_time::Num, slow_time::Num, degree::Int=2
)
    assert_averageable(diff_eom, fast_time)
    return _slow_flow_ansatz(diff_eom; fast_time, slow_time, degree)
end

function _collect_parameters!(
    parameters::Vector{Num},
    seen::Set{BasicSymbolic{SymReal}},
    excluded::Set{BasicSymbolic{SymReal}},
    expr;
    skip_derivatives::Bool=true,
)
    for v in get_variables(expr)
        skip_derivatives && Symbolics.is_derivative(v) && continue
        (v in excluded || v in seen) && continue
        push!(seen, v)
        push!(parameters, Num(v))
    end
    return parameters
end

function _extract_harmonic_parameters(
    ansatz_eqs::Vector{Equation}, fast_vars::Vector{HarmonicVariable}, fast_time::Num
)
    excluded = Set{BasicSymbolic{SymReal}}()
    push!(excluded, unwrap(fast_time))
    for hv in fast_vars
        push!(excluded, unwrap(hv.symbol))
    end
    parameters = Num[]
    seen = Set{BasicSymbolic{SymReal}}()
    for eq in ansatz_eqs, side in (eq.lhs, eq.rhs)
        _collect_parameters!(parameters, seen, excluded, side)
    end
    return parameters
end

function _needs_expand_derivatives(
    eq::Equation, states_u::Vector{BasicSymbolic{SymReal}}, ft_u::BasicSymbolic{SymReal}
)
    for side in (eq.lhs, eq.rhs)
        for v in get_variables(side)
            Symbolics.is_derivative(v) || continue
            D = Symbolics.operation(v)
            isequal(D.x, ft_u) || return true
            arg = first(Symbolics.arguments(v))
            any(s -> isequal(s, arg), states_u) || return true
        end
    end
    return false
end

function _slow_flow_ansatz(
    diff_eom::DifferentialEquation;
    fast_time::Num,
    slow_time::Num,
    degree::Int=2,
    param_source::DifferentialEquation=diff_eom,
)
    # The parameters in the order `harmonic_ansatz` finds them. The order is observable, as
    # downstream solvers draw their generic parameters by position, so it is read off the
    # same substituted equations; a parameter the slow flow eliminates is kept as well.
    fast_rules, fast_vars = harmonic_variables(param_source, fast_time)
    ansatz_eqs = substitute_all(collect(values(param_source.equations)), fast_rules)
    parameters = _extract_harmonic_parameters(ansatz_eqs, fast_vars, fast_time)
    vars = HarmonicVariable[
        HarmonicVariable(
            declare_variable(var_name(hvar.symbol), slow_time),
            hvar.name,
            hvar.kind,
            hvar.ω,
            hvar.natural_variable,
        ) for hvar in fast_vars
    ]
    states = get_variables(diff_eom)
    states_u = unwrap.(states)
    ft_u = unwrap(fast_time)
    # expanding first leaves every derivative of a natural variable as `Dᵏ(x(t))`
    eqs = Equation[
        _needs_expand_derivatives(eq, states_u, ft_u) ? expand_derivatives(eq) : eq for
        eq in values(diff_eom.equations)
    ]
    # a variable that is not rotated is its own slow variable, and keeps every derivative
    rotated = Dict(
        p => is_rotated(diff_eom, x) for x in QuestBase.natural_variables(diff_eom) for
        p in QuestBase.parts(diff_eom, x)
    )

    contributions = ansatz_contributions(diff_eom, vars)
    rules = Dict{Num,Num}()
    pieces = DerivativePieces()
    terms_buf = BasicSymbolic{SymReal}[]
    factors_buf = BasicSymbolic{SymReal}[]
    for eq in eqs, side in (eq.lhs, eq.rhs), node in get_variables(side)
        nnode = Num(node)
        haskey(rules, nnode) && continue
        nvar, order = derivative_of(node, states, fast_time)
        order < 0 && continue
        kept = rotated[nvar] ? degree : order + 1
        empty!(terms_buf)
        for (sign, hvar) in contributions[nvar]
            _append_harmonic_derivative!(
                terms_buf,
                factors_buf,
                sign,
                hvar,
                order,
                pieces;
                fast_time,
                slow_time,
                degree=kept,
            )
        end
        rules[nnode] = isempty(terms_buf) ? Num(0) : Num(add_worker(SymReal, terms_buf))
    end
    return HarmonicEquation(substitute_all(eqs, rules), vars, parameters, diff_eom)
end

"""
The variable among `states` that `node` is a `time` derivative of, and the order of the
derivative; order zero is the variable itself and order -1 means `node` is neither.
"""
function derivative_of(node::BasicSymbolic, states::Vector{Num}, time::Num)
    target, order = differentiated(node, time)
    index = findfirst(x -> isequal(unwrap(x), target), states)
    isnothing(index) && return Num(0), -1
    return states[index], order
end

"The expression `node` is a `time` derivative of, and the order; `node` itself at order zero."
function differentiated(node::BasicSymbolic, time::Num)
    Symbolics.is_derivative(node) || return node, 0
    D = Symbolics.operation(node)
    isequal(D.x, unwrap(time)) ||
        throw(ArgumentError("The derivative $node is not with respect to $time."))
    return Symbolics.arguments(node)[1], D.order
end

"""
The factors of the derivative terms that recur: the trig derivatives and powers of a
frequency are shared by the `u` and `v` of every variable with that harmonic, and a slow
derivative by every order of its variable. Building each once spares interning it again.
"""
struct DerivativePieces
    trig::Dict{Tuple{BasicSymbolic{SymReal},Bool},BasicSymbolic{SymReal}}
    powers::Dict{Tuple{BasicSymbolic{SymReal},Int},BasicSymbolic{SymReal}}
    slow::Dict{Tuple{BasicSymbolic{SymReal},Int},BasicSymbolic{SymReal}}
end

function DerivativePieces()
    return DerivativePieces(
        Dict{Tuple{BasicSymbolic{SymReal},Bool},BasicSymbolic{SymReal}}(),
        Dict{Tuple{BasicSymbolic{SymReal},Int},BasicSymbolic{SymReal}}(),
        Dict{Tuple{BasicSymbolic{SymReal},Int},BasicSymbolic{SymReal}}(),
    )
end

function _slow_piece(
    pieces::DerivativePieces, u::Num, j::Int, slow_time::Num, degree::Int
)::BasicSymbolic{SymReal}
    j < degree || return unwrap(Num(0))
    uu = unwrap(u)
    return get!(pieces.slow, (uu, j)) do
        return j == 0 ? uu : unwrap(d(u, slow_time, j))
    end
end

function _append_harmonic_derivative!(
    terms::Vector{BasicSymbolic{SymReal}},
    factors::Vector{BasicSymbolic{SymReal}},
    sign::Int,
    hvar::HarmonicVariable,
    order::Int,
    pieces::DerivativePieces;
    fast_time::Num,
    slow_time::Num,
    degree::Int,
)
    u = hvar.symbol
    if hvar.kind == ZeroHarmonic
        order < degree || return terms
        s = _slow_piece(pieces, u, order, slow_time, degree)
        if sign == 1
            push!(terms, s)
        else
            push!(
                terms,
                SymbolicUtils.Mul{SymReal}(
                    sign, SymbolicUtils.ACDict{SymReal}(s => 1); type=Real
                ),
            )
        end
        return terms
    end
    is_cosine = hvar.kind == CosineQuadrature
    ω = hvar.ω
    ωu = unwrap(ω)
    ω_plain = is_plain_atom(ωu)
    for j in 0:min(order, degree - 1)
        m = order - j
        shift = mod(m + (is_cosine ? 0 : 3), 4)
        trig_is_cos = (shift == 0 || shift == 2)
        trig_sign = (shift == 1 || shift == 2) ? -1 : 1
        coeff = sign * trig_sign * binomial(order, j)
        s = _slow_piece(pieces, u, j, slow_time, degree)
        trig_node = get!(pieces.trig, (ωu, trig_is_cos)) do
            θ = ω * fast_time
            return unwrap(trig_is_cos ? cos(θ) : sin(θ))
        end
        if m == 0
            powers = SymbolicUtils.ACDict{SymReal}(s => 1, trig_node => 1)
            push!(terms, SymbolicUtils.Mul{SymReal}(coeff, powers; type=Real))
        elseif ω_plain
            powers = SymbolicUtils.ACDict{SymReal}(s => 1, trig_node => 1, ωu => m)
            push!(terms, SymbolicUtils.Mul{SymReal}(coeff, powers; type=Real))
        else
            empty!(factors)
            coeff == 1 || push!(factors, SymbolicUtils.Const{SymReal}(coeff))
            push!(factors, s)
            pow_node = m == 1 ? ωu : get!(() -> unwrap(ω^m), pieces.powers, (ωu, m))
            push!(factors, pow_node)
            push!(factors, trig_node)
            push!(terms, mul_worker(SymReal, factors))
        end
    end
    return terms
end

### Extending Symbolics.jl's simplify and substitute ###

"Simplify the equations in HarmonicEquation."
function simplify!(eom::HarmonicEquation)
    return eom.equations = [Symbolics.simplify(eq) for eq in eom.equations]
end

"""
$(TYPEDSIGNATURES)
Extract the Fourier components of `eom` corresponding to the harmonics specified in `eom.variables`.
For each non-zero harmonic of each variable, 2 equations are generated (cos and sin Fourier coefficients).
For each zero (constant) harmonic, 1 equation is generated
`time` does not appear in the resulting equations anymore.

Underlying assumption: all time-dependences are harmonic.
"""
function fourier_transform(eom::HarmonicEquation, time::Num)
    new_eom = copy(eom)
    fourier_transform!(new_eom, time)
    return new_eom
end

function fourier_transform!(eom::HarmonicEquation, time::Num)
    avg_eqs = Vector{Equation}(undef, length(eom.variables))
    states = get_variables(QuestBase.source(eom))
    complex_variables = QuestBase.source(eom).complex_variables
    # the equations of a complex variable `a` project as `R + iI` onto `e^{-iωt}`: the real
    # part `R cos(ωt) - I sin(ωt)` for `u`, the imaginary part `R sin(ωt) + I cos(ωt)` for `v`
    for (i, hvar) in enumerate(eom.variables)
        hvar.kind == RealPart || continue
        re, im = complex_variables[hvar.natural_variable]
        R, I = (eom.equations[findfirst(isequal(x), states)] for x in (re, im))
        ω = hvar.ω
        specs = if isequal(ω, 0)
            Tuple{Num,Function}[(Num(0), cos)]
        else
            Tuple{Num,Function}[(ω, cos), (ω, sin)]
        end
        R_terms = QuestBase.fourier_terms(R, time, specs)
        I_terms = QuestBase.fourier_terms(I, time, specs)
        # the projections onto `cos(ωt)` and `sin(ωt)` are twice the averages
        combine(a, b, sign) =
            Symbolics.expand((a.lhs - a.rhs + sign * (b.lhs - b.rhs)) / 2) ~ 0
        j = imaginary_partner(eom.variables, hvar)
        avg_eqs[i], avg_eqs[j] = if isequal(ω, 0)
            only(R_terms), only(I_terms)
        else
            combine(R_terms[1], I_terms[2], -1), combine(R_terms[2], I_terms[1], 1)
        end
    end

    # Every harmonic of a given natural variable is projected out of the same equation,
    # so group them and ask for all their coefficients in one go. `fourier_terms` then
    # expands that equation once instead of once per harmonic.
    groups = Dict{Int,Vector{Int}}()
    for (i, hvar) in enumerate(eom.variables)
        hvar.kind in (RealPart, ImaginaryPart) && continue
        eq_idx = findfirst(x -> isequal(x, hvar.natural_variable), states)
        push!(get!(Vector{Int}, groups, eq_idx), i)
    end

    for (eq_idx, idxs) in groups
        specs = Tuple{Num,Function}[
            let hvar = eom.variables[i]
                if hvar.kind == CosineQuadrature
                    (hvar.ω, cos)
                elseif hvar.kind == SineQuadrature
                    (hvar.ω, sin)
                else
                    (Num(0), cos) # zero-harmonic: pick out the constants
                end
            end for i in idxs
        ]
        for (i, eq) in
            zip(idxs, QuestBase.fourier_terms(eom.equations[eq_idx], time, specs))
            avg_eqs[i] = eq
        end
    end
    eom.equations = avg_eqs
    return nothing
end

"""
$(TYPEDSIGNATURES)

Apply the harmonic ansatz, followed by the slow-flow, Fourier transform and dropping
higher-order derivatives to obtain a set of ODEs (the harmonic equations) governing the
harmonics of `diff_eom`.

The harmonics evolve in `slow_time`, the oscillating terms themselves in `fast_time`.
If no input is used, a variable T is defined for `slow_time` and `fast_time` is taken as
the independent variable of `diff_eom`.

By default, all products of order > 1 of `slow_time`-derivatives are dropped, which means
the equations are linear in the time-derivatives.

`degree` is the order of the first `slow_time` derivative that is dropped. The default
`degree=2` gives the first-order slow flow; `degree=3` keeps the second derivatives so that
stability and linear response use the Floquet exponents of the polynomial eigenvalue problem
(recommended for multi-harmonic ansätze). The steady states do not depend on `degree`.
A rotated variable whose equation is of order `n` keeps all its derivatives for
`degree = n + 1`, which is Hill's method and gives all its Floquet exponents; a smaller
`degree` gives only those near the harmonics of the ansatz.

`explicit_jacobian` fills in the symbolic Jacobian of the rearranged system, see
[`add_jacobian!`](@ref). It defaults to `false`: stability analysis evaluates the Jacobian
implicitly and never reads this field, while deriving it needs a symbolic mass-matrix
inversion that dominates the cost of this function on larger systems. Pass
`explicit_jacobian=true` to inspect the matrix, or call [`get_Jacobian`](@ref) on the result.

# Example
```julia-repl
julia> @variables t, x(t), ω0, ω, F;

# enter the simple harmonic oscillator
julia> diff_eom = DifferentialEquation( d(x,t,2) + ω0^2 * x ~ F *cos(ω*t), x);

# expand x in the harmonic ω
julia> add_harmonic!(diff_eom, x, ω);

# get equations for the harmonics evolving in the slow time T
julia> harmonic_eom = get_harmonic_equations(diff_eom)

A set of 2 harmonic equations
Variables: u1(T), v1(T)
Parameters: ω0, ω, F

Harmonic ansatz:
x(t) = u1*cos(ωt) + v1*sin(ωt)

Harmonic equations:

(ω0^2)*u1(T) + (2//1)*ω*Differential(T)(v1(T)) - (ω^2)*u1(T) ~ F

(ω0^2)*v1(T) - (ω^2)*v1(T) - (2//1)*ω*Differential(T)(u1(T)) ~ 0
```

"""
function get_harmonic_equations(
    diff_eom::DifferentialEquation;
    fast_time=nothing,
    slow_time=nothing,
    degree=2,
    explicit_jacobian=false,
)
    slow_time = isnothing(slow_time) ? (@variables T; T) : slow_time
    fast_time = isnothing(fast_time) ? get_independent_variables(diff_eom)[1] : fast_time
    # the zero harmonic of a variable that is not rotated drops the time dependence of its
    # equation, such as a drive
    for x in QuestBase.natural_variables(diff_eom)
        is_rotated(diff_eom, x) && continue
        any(QuestBase.parts(diff_eom, x)) do p
            eq = diff_eom.equations[p]
            return any(
                isequal(unwrap(fast_time)), Symbolics.get_variables(eq.lhs - eq.rhs)
            )
        end || continue
        throw(
            ArgumentError(
                "The equation of $x depends on $fast_time, but $x has no nonzero harmonic, \
                so harmonic balance keeps only its zero harmonic and drops that dependence. \
                Add a harmonic with `add_harmonic!`, or average the fast oscillation with \
                `get_krylov_equations`.",
            ),
        )
    end

    # Validate once before adding probes when no custom probe matrix can introduce new terms
    if isnothing(diff_eom.probe)
        assert_averageable(diff_eom, fast_time)
        probed, probes = add_probes(diff_eom, fast_time)
        eom = _slow_flow_ansatz(probed; fast_time, slow_time, degree, param_source=diff_eom)
    else
        probed, probes = add_probes(diff_eom, fast_time)
        eom = slow_flow_ansatz(probed; fast_time, slow_time, degree)
    end
    # perform averaging over the frequencies originally specified in dEOM
    fourier_transform!(eom, fast_time)
    # drop higher powers of the first-order derivatives of the rotated variables; those of a
    # variable that is not rotated are not small
    rotated = Num[
        hvar.symbol for hvar in eom.variables if is_rotated(diff_eom, hvar.natural_variable)
    ]
    eom = drop_powers(eom, d(rotated, slow_time), 2)
    remove_probes!(eom, probes, diff_eom)

    explicit_jacobian == true ? add_jacobian!(eom) : nothing
    return eom
end

"Whether the natural variable `var` of `diff_eom` rotates: whether it has a harmonic other than zero."
function is_rotated(diff_eom::DifferentialEquation, var::Num)
    return any(ω -> !isequal(ω, 0), diff_eom.harmonics[var])
end

"""
$(TYPEDSIGNATURES)

Throw if `diff_eom` cannot be averaged: every time dependence must be harmonic in `time`
and every equation must be polynomial in the variables and their derivatives.

The second condition is the one silently violated by terms such as `sin(x)` or `exp(x)`:
the harmonic ansatz turns them into a function of `time` which is not a finite Fourier
series, so the Fourier projection returns nothing for them and they drop out of the
harmonic equations without a trace.
"""
function assert_averageable(diff_eom::DifferentialEquation, time::Num)
    is_harmonic(diff_eom, time) ||
        error("The differential equation is not harmonic in ", time, " !")

    bad_terms = QuestBase.nonpolynomial_terms(diff_eom)
    isempty(bad_terms) || throw(
        ArgumentError(
            "The term(s) $(join(bad_terms, ", ")) are not polynomial in " *
            "$(join(get_variables(diff_eom), ", ")) and cannot be averaged. " *
            "Harmonic balance replaces each variable by a truncated Fourier series, which " *
            "stays a finite Fourier series only under sums, products and non-negative " *
            "integer powers. Expand such terms in the variables first " *
            "(e.g. sin(x) ≈ x - x^3/6) before deriving the harmonic equations.",
        ),
    )
    return nothing
end

"Rearrange `eq` to have zero on the right-hand-side."
_set_zero_rhs(eq::Equation) = eq.lhs - eq.rhs ~ 0
_set_zero_rhs(eqs::Vector{Equation}) = [_set_zero_rhs(eq) for eq in eqs]

"""
$(TYPEDSIGNATURES)

`diff_eom` with a symbolic probe added to the right-hand side of the equation of each
natural variable along each term of its harmonic ansatz in `time`,
``\\xi_c \\cos\\omega t + \\xi_s \\sin\\omega t`` for a harmonic ``\\omega`` and ``\\xi`` for a zero
harmonic. Also returns the probes, keyed by natural variable, harmonic and `HarmonicKind`.
"""
function add_probes(diff_eom::DifferentialEquation, time::Num)
    probed = copy(diff_eom)
    probes = OrderedDict{Tuple{Num,Num,HarmonicKind},Num}()
    probe(key)::Num = probes[key] = Symbolics.variable(gensym(:probe))::Num
    forcing = Dict{Num,Num}()
    for x in QuestBase.natural_variables(diff_eom)
        parts = QuestBase.parts(diff_eom, x)
        terms = zeros(Num, length(parts))
        for ω in rotations(diff_eom, x)
            c, s = cos(ω * time), sin(ω * time)
            if haskey(diff_eom.complex_variables, x)
                # a complex variable is probed as `ȧ = … + ξ e^{-iωt}` with `ξ = ξᵣ + i ξᵢ`,
                # whose real and imaginary parts enter the equations of `aᵣ` and `aᵢ`
                ξᵣ, ξᵢ = probe((x, ω, RealPart)), probe((x, ω, ImaginaryPart))
                terms .+= [ξᵣ * c + ξᵢ * s, ξᵢ * c - ξᵣ * s]
            elseif isequal(ω, 0)
                terms .+= probe((x, ω, ZeroHarmonic))
            else
                terms .+=
                    probe((x, ω, CosineQuadrature)) * c + probe((x, ω, SineQuadrature)) * s
            end
        end
        for (p, term) in zip(parts, terms)
            forcing[p] = term
        end
    end
    eq_vars = collect(keys(diff_eom.equations))
    fvec = Num[forcing[p] for p in eq_vars]
    probe_matrix = diff_eom.probe
    if !isnothing(probe_matrix)
        fvec = probe_matrix * fvec
    end
    for (p, term) in zip(eq_vars, fvec)
        eq = probed.equations[p]
        probed.equations[p] = eq.lhs ~ eq.rhs + term
    end
    return probed, probes
end

"""
$(TYPEDSIGNATURES)

Set the `probe` of `eom`, derived with the `probes` of [`add_probes`](@ref), as the
derivative ``-\\partial(\\mathrm{lhs} - \\mathrm{rhs})/\\partial\\xi`` of its equations by the
probe along the ansatz term of each harmonic variable, and the `ansatz_probe` of the ansatz
alike. Then remove the probes from the equations, the ansatz and the parameters, and
set `source` as the system `eom` was derived from.
"""
function _mul_without_factor(
    m::BasicSymbolic{SymReal}, skip::BasicSymbolic{SymReal}, @nospecialize(coeff)
)::Num
    total_c = isone(m.coeff) ? coeff : coeff * m.coeff
    n_rem = length(m.dict) - 1
    n_rem == 0 && return Num(total_c)
    if n_rem == 1
        for (base, exp) in m.dict
            isequal(base, skip) && continue
            if isone(exp) && isone(total_c)
                return Num(base)
            end
            return Num(
                SymbolicUtils.Mul{SymReal}(
                    total_c, SymbolicUtils.ACDict{SymReal}(base => exp); type=Real
                ),
            )
        end
    end
    powers = SymbolicUtils.ACDict{SymReal}()
    sizehint!(powers, n_rem)
    for (base, exp) in m.dict
        isequal(base, skip) && continue
        powers[base] = exp
    end
    return Num(SymbolicUtils.Mul{SymReal}(total_c, powers; type=Real))
end

function _inspect_mul_probes(
    m::BasicSymbolic{SymReal}, symbols::Dict{BasicSymbolic{SymReal},Num}
)
    probe_base = nothing
    probe_ξ = nothing
    for (base, exp) in m.dict
        ξ = get(symbols, base, nothing)
        if ξ !== nothing
            if probe_ξ === nothing && isone(exp)
                probe_base = base
                probe_ξ = ξ
            else
                return :fallback, nothing, nothing
            end
        elseif !SymbolicUtils.issym(base) && QuestBase.contains_variable(base, symbols)
            return :fallback, nothing, nothing
        end
    end
    probe_ξ === nothing && return :none, nothing, nothing
    return :linear, probe_base, probe_ξ
end

function _fallback_derivatives!(
    out::Dict{Num,Num},
    node::BasicSymbolic{SymReal},
    symbols::Dict{BasicSymbolic{SymReal},Num},
    unprobed::Dict{Num,Int},
)
    for v in get_variables(node)
        ξ = get(symbols, v, nothing)
        isnothing(ξ) && continue
        ∂ = substitute_all(expand_derivatives(Differential(ξ)(Num(node))), unprobed)
        out[ξ] = get(out, ξ, Num(0)) + ∂
    end
    return out
end

function _split_linear_probes(
    z::BasicSymbolic{SymReal},
    symbols::Dict{BasicSymbolic{SymReal},Num},
    unprobed::Dict{Num,Int};
    need_derivs::Bool=true,
)::Tuple{BasicSymbolic{SymReal},Union{Nothing,Dict{Num,Num}}}
    SymbolicUtils.isconst(z) && return z, nothing
    if SymbolicUtils.isadd(z)
        out = nothing
        kept = nothing
        fallback_clean = nothing
        seen = 0
        for (key, coeff) in z.dict
            ξ = get(symbols, key, nothing)
            is_clean = false
            if ξ !== nothing
                if need_derivs
                    out === nothing && (out = Dict{Num,Num}())
                    out[ξ] = get(out, ξ, Num(0)) + Num(coeff)
                end
            elseif SymbolicUtils.issym(key)
                is_clean = true
            elseif SymbolicUtils.ismul(key)
                kind, probe_base, probe_ξ = _inspect_mul_probes(key, symbols)
                if kind === :none
                    is_clean = true
                elseif kind === :linear
                    if need_derivs
                        out === nothing && (out = Dict{Num,Num}())
                        out[probe_ξ::Num] =
                            get(out, probe_ξ::Num, Num(0)) + _mul_without_factor(
                                key, probe_base::BasicSymbolic{SymReal}, coeff
                            )
                    end
                else
                    term = isone(coeff) ? key : unwrap(Num(coeff) * Num(key))
                    if need_derivs
                        out === nothing && (out = Dict{Num,Num}())
                        _fallback_derivatives!(out, term, symbols, unprobed)
                    end
                    cleaned = unwrap(substitute_all(Num(term), unprobed))
                    if !isequal(cleaned, 0)
                        fallback_clean === nothing &&
                            (fallback_clean = BasicSymbolic{SymReal}[])
                        push!(fallback_clean, cleaned)
                    end
                end
            elseif !QuestBase.contains_variable(key, symbols)
                is_clean = true
            else
                # Fallback for nonlinear or compound-call probe term
                term = isone(coeff) ? key : unwrap(Num(coeff) * Num(key))
                if need_derivs
                    out === nothing && (out = Dict{Num,Num}())
                    _fallback_derivatives!(out, term, symbols, unprobed)
                end
                cleaned = unwrap(substitute_all(Num(term), unprobed))
                if !isequal(cleaned, 0)
                    fallback_clean === nothing &&
                        (fallback_clean = BasicSymbolic{SymReal}[])
                    push!(fallback_clean, cleaned)
                end
            end

            if !is_clean && kept === nothing
                n_terms = length(z.dict)
                kh = sizehint!(UInt[], n_terms)
                ks = sizehint!(BasicSymbolic{SymReal}[], n_terms)
                vs = sizehint!(Number[], n_terms)
                idx = 0
                for (pk, pv) in z.dict
                    idx == seen && break
                    idx += 1
                    push!(kh, hash(pk)::UInt)
                    push!(ks, pk)
                    push!(vs, pv)
                end
                kept = (kh, ks, vs)
            elseif is_clean && kept !== nothing
                kh, ks, vs = kept
                push!(kh, hash(key)::UInt)
                push!(ks, key)
                push!(vs, coeff)
            end
            seen += 1
        end
        kept === nothing && return z, nothing
        kh, ks, vs = kept
        if length(kh) > 1 && !issorted(kh)
            QuestBase._sort_vecdict_arrays!(kh, ks, vs)
        end
        base_clean = if isempty(kh)
            SymbolicUtils.Const{SymReal}(z.coeff)
        else
            SymbolicUtils.Add{SymReal}(
                z.coeff, SymbolicUtils.ACDict{SymReal}(kh, ks, vs); type=Real
            )
        end
        if fallback_clean === nothing
            return base_clean, out
        end
        pushfirst!(fallback_clean, base_clean)
        return add_worker(SymReal, fallback_clean), out
    end
    ξ = get(symbols, z, nothing)
    if ξ !== nothing
        return unwrap(Num(0)), need_derivs ? Dict{Num,Num}(ξ => Num(1)) : nothing
    end
    SymbolicUtils.issym(z) && return z, nothing
    if SymbolicUtils.ismul(z)
        kind, probe_base, probe_ξ = _inspect_mul_probes(z, symbols)
        if kind === :none
            return z, nothing
        elseif kind === :linear
            ∂ = if need_derivs
                _mul_without_factor(z, probe_base::BasicSymbolic{SymReal}, 1)
            else
                nothing
            end
            return unwrap(Num(0)),
            need_derivs ? Dict{Num,Num}(probe_ξ::Num => ∂::Num) : nothing
        end
    elseif !QuestBase.contains_variable(z, symbols)
        return z, nothing
    end
    out = if need_derivs
        d_out = Dict{Num,Num}()
        _fallback_derivatives!(d_out, z, symbols, unprobed)
        d_out
    else
        nothing
    end
    return unwrap(substitute_all(Num(z), unprobed)), out
end

function remove_probes!(eom::HarmonicEquation, probes, source::DifferentialEquation)
    unprobed = Dict{Num,Int}(ξ => 0 for ξ in values(probes))
    symbols = Dict{BasicSymbolic{SymReal},Num}(unwrap(ξ) => ξ for ξ in values(probes))
    nvars = length(eom.variables)
    probe_for_var = Union{Nothing,Num}[
        get(probes, (hv.natural_variable, hv.ω, hv.kind), nothing) for hv in eom.variables
    ]

    neqs = length(eom.equations)
    new_eqs = Vector{Equation}(undef, neqs)
    probe_mat = fill(Num(0), neqs, nvars)
    for (i, eq) in enumerate(eom.equations)
        lhs_clean, ∂lhs = _split_linear_probes(unwrap(eq.lhs), symbols, unprobed)
        rhs_clean, ∂rhs = _split_linear_probes(unwrap(eq.rhs), symbols, unprobed)
        new_eqs[i] = Num(lhs_clean) ~ Num(rhs_clean)
        if ∂lhs !== nothing || ∂rhs !== nothing
            for j in 1:nvars
                ξ = @inbounds probe_for_var[j]
                ξ === nothing && continue
                dl = ∂lhs === nothing ? Num(0) : get(∂lhs, ξ, Num(0))
                dr = ∂rhs === nothing ? Num(0) : get(∂rhs, ξ, Num(0))
                if !isequal(dl, 0) || !isequal(dr, 0)
                    probe_mat[i, j] = isequal(dl, 0) ? dr : (isequal(dr, 0) ? -dl : dr - dl)
                end
            end
        end
    end
    eom.probe = probe_mat
    eom.equations = new_eqs
    if !isempty(eom.last_order)
        eom.last_order = Num[
            Num(
                first(_split_linear_probes(unwrap(f), symbols, unprobed; need_derivs=false))
            ) for f in eom.last_order
        ]
    end
    ansatz_probe = Dict{Num,Matrix{FourierComponent}}()
    sizehint!(ansatz_probe, length(eom.ansatz))
    new_ansatz = Dict{Num,Vector{FourierComponent}}()
    sizehint!(new_ansatz, length(eom.ansatz))
    for (x, series) in eom.ansatz
        ncomp = length(series)
        new_series = Vector{FourierComponent}(undef, ncomp)
        pmat = Matrix{FourierComponent}(undef, ncomp, nvars)
        for (fi, c) in enumerate(series)
            c_clean, ∂c = _split_linear_probes(unwrap(c.cosine), symbols, unprobed)
            s_clean, ∂s = _split_linear_probes(unwrap(c.sine), symbols, unprobed)
            new_series[fi] = if (∂c === nothing && ∂s === nothing)
                c
            else
                FourierComponent(c.frequency, Num(c_clean), Num(s_clean))
            end
            for j in 1:nvars
                ξ = @inbounds probe_for_var[j]
                rc = (ξ === nothing || ∂c === nothing) ? Num(0) : get(∂c, ξ, Num(0))
                rs = (ξ === nothing || ∂s === nothing) ? Num(0) : get(∂s, ξ, Num(0))
                pmat[fi, j] = FourierComponent(c.frequency, rc, rs)
            end
        end
        ansatz_probe[x] = pmat
        new_ansatz[x] = new_series
    end
    eom.ansatz_probe = ansatz_probe
    eom.ansatz = new_ansatz
    filter!(p -> !haskey(unprobed, p), eom.parameters)
    eom.source_equations = source
    return eom
end
