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
    imaginary_parts = [last(parts) for parts in values(diff_eom.complex_variables)]
    for nvar in get_variables(diff_eom) # sum over natural variables
        any(isequal(nvar), imaginary_parts) && continue
        i = findfirst(parts -> isequal(first(parts), nvar), diff_eom.complex_variables)
        for ω in rotations(diff_eom, nvar)
            if !isnothing(i) # a complex variable, (u + i v) e^{-iωt}
                append!(vars, complex_amplitude_variables(i, Num(ω), time, uv_idx))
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
The real and imaginary parts `u` and `v` of the amplitude `(u + i v) e^{-iωt}` of the complex
variable `a`, as harmonic variables numbered `index`.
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
The harmonics of the variable `x` of `diff_eom`, or its zero harmonic if it has none: a
variable that is not rotated into the frame of a harmonic is slow as it is.
"""
function rotations(diff_eom::DifferentialEquation, x::Num)
    harmonics = diff_eom.harmonics[x]
    return isempty(harmonics) ? OrderedSet{Num}([Num(0)]) : harmonics
end

"""
The terms of the harmonic ansatz of each variable of `diff_eom` in the harmonic variables
`vars`, as a sign and a harmonic variable of kind `CosineQuadrature`, `SineQuadrature` or
`ZeroHarmonic` whose carrier `cos(ωt)`, `sin(ωt)` or `1` it multiplies. A complex variable
`a = aᵣ + i aᵢ = (u + i v) e^{-iωt}` has the parts `aᵣ = u cos(ωt) + v sin(ωt)` and
`aᵢ = v cos(ωt) - u sin(ωt)`.
"""
function ansatz_contributions(
    diff_eom::DifferentialEquation, vars::Vector{HarmonicVariable}
)
    contributions = OrderedDict{Num,Vector{Tuple{Int,HarmonicVariable}}}(
        x => Tuple{Int,HarmonicVariable}[] for x in get_variables(diff_eom)
    )
    carrier(hv, kind) = isequal(hv.ω, 0) ? ZeroHarmonic : kind
    as(hv, kind) =
        HarmonicVariable(hv.symbol, hv.name, carrier(hv, kind), hv.ω, hv.natural_variable)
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

    # fast_time => slow_time for derivatives up to degree-1
    vars = get_variables(eom)
    new_vars = Num[substitute_all(var, fast_time => slow_time) for var in vars]
    replace0 = map(Pair, vars, new_vars) # zeroth degree derivative is separate since Differential^0 does not work
    replace_degrees = [
        map(Pair, d(vars, fast_time, deg), d(new_vars, slow_time, deg)) for
        deg in 1:(degree - 1)
    ]
    replace = flatten([replace0, replace_degrees...])

    # derivatives from degree on are removed
    highest = maximum(eom.equations; init=degree) do eq
        return maximum(
            QuestBase.count_derivatives, Symbolics.get_variables(eq.lhs - eq.rhs); init=0
        )
    end
    drop = [d(var, fast_time, k) => 0 for var in get_variables(eom) for k in degree:highest]

    eom.equations = substitute_all(substitute_all(eom.equations, drop), replace)
    eom.variables = substitute_all(eom.variables, replace)
    eom.ansatz = Dict(
        x => FourierComponent[substitute_all(c, replace0) for c in series] for
        (x, series) in eom.ansatz
    )
    return nothing
end

"""
    slow_flow(eom::HarmonicEquation; fast_time::Num, slow_time::Num, degree=2)

Removes all derivatives w.r.t `fast_time` (and their products) in `eom` of power `degree`.
In the remaining derivatives, `fast_time` is replaced by `slow_time`.
"""
function slow_flow(
    eom::HarmonicEquation; fast_time::Num, slow_time::Num, degree=2
)::HarmonicEquation
    new_eq = deepcopy(eom)
    slow_flow!(new_eq; fast_time=fast_time, slow_time=slow_time, degree=degree)
    return new_eq
end

"""
$(TYPEDSIGNATURES)

The harmonic ansatz of `diff_eom` followed by the slow flow. For rotated variables it equals
`slow_flow(harmonic_ansatz(diff_eom, fast_time); fast_time, slow_time, degree)`, which also
drops the derivatives of a variable that is not rotated from `degree` on.

Rather than substituting the ansatz into the equations, expanding every derivative there
and then rewriting the result, each derivative of a natural variable is written down in
closed form and substituted once. For a harmonic `u(t) f(ωt)`, Leibniz' rule gives

    dᵏ/dtᵏ [u f(ωt)] = Σⱼ binomial(k, j) u⁽ʲ⁾ ωᵏ⁻ʲ f⁽ᵏ⁻ʲ⁾(ωt),

and the slow flow turns `u⁽ʲ⁾` into the `j`-th derivative of `u(T)` in the slow time for
`j < degree` and drops it for `j ≥ degree`. A variable without harmonics is not rotated, so
it is its own slow variable and keeps all its derivatives.
"""
function slow_flow_ansatz(
    diff_eom::DifferentialEquation; fast_time::Num, slow_time::Num, degree::Int=2
)
    assert_averageable(diff_eom, fast_time)
    fast_rules, fast_vars = harmonic_variables(diff_eom, fast_time)
    # The parameters in the order `harmonic_ansatz` finds them. The order is observable, as
    # downstream solvers draw their generic parameters by position, so it is read off the
    # same substituted equations; a parameter the slow flow eliminates is kept as well.
    ansatz_eqs = substitute_all(collect(values(diff_eom.equations)), fast_rules)
    parameters = HarmonicEquation(ansatz_eqs, fast_vars, diff_eom).parameters
    vars = HarmonicVariable[
        HarmonicVariable(
            substitute_all(hvar.symbol, fast_time => slow_time),
            hvar.name,
            hvar.kind,
            hvar.ω,
            hvar.natural_variable,
        ) for hvar in fast_vars
    ]
    # expanding first leaves every derivative of a natural variable as `Dᵏ(x(t))`
    eqs = expand_derivatives.(collect(values(diff_eom.equations)))
    natural_variables = collect(keys(diff_eom.equations))

    contributions = ansatz_contributions(diff_eom, vars)
    rules = Dict{Num,Num}()
    pieces = DerivativePieces()
    for eq in eqs, side in (eq.lhs, eq.rhs), node in get_variables(side)
        haskey(rules, Num(node)) && continue
        nvar, order = derivative_of(node, natural_variables, fast_time)
        order < 0 && continue
        # a variable that is not rotated is its own slow variable, and keeps every derivative
        kept = is_rotated(diff_eom, nvar) ? degree : order + 1
        rules[Num(node)] = sum(contributions[nvar]; init=Num(0)) do (sign, hvar)
            return sign * harmonic_derivative(
                hvar, order, pieces; fast_time, slow_time, degree=kept
            )
        end
    end
    return HarmonicEquation(substitute_all(eqs, rules), vars, parameters, diff_eom)
end

"""
The natural variable among `natural_variables` that `node` is a `time` derivative of, and
the order of the derivative; order zero is the variable itself and order -1 means `node`
is neither.
"""
function derivative_of(node::BasicSymbolic, natural_variables::Vector{Num}, time::Num)
    target, order = differentiated(node, time)
    index = findfirst(nvar -> isequal(unwrap(nvar), target), natural_variables)
    isnothing(index) && return Num(0), -1
    return natural_variables[index], order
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
    trig::Dict{Tuple{Num,Int,Bool},Num}
    powers::Dict{Tuple{Num,Int},Num}
    slow::Dict{Tuple{Num,Int},Num}
end

function DerivativePieces()
    return DerivativePieces(
        Dict{Tuple{Num,Int,Bool},Num}(),
        Dict{Tuple{Num,Int},Num}(),
        Dict{Tuple{Num,Int},Num}(),
    )
end

"""
The `order`-th `fast_time` derivative of the contribution of `hvar` to its natural
variable, after the slow flow of the given `degree`.
"""
function harmonic_derivative(
    hvar::HarmonicVariable,
    order::Int,
    pieces::DerivativePieces;
    fast_time::Num,
    slow_time::Num,
    degree::Int,
)
    u = hvar.symbol
    slow(j) = get!(() -> slow_derivative(u, j; slow_time, degree), pieces.slow, (u, j))
    hvar.kind == ZeroHarmonic && return slow(order)
    is_cosine = hvar.kind == CosineQuadrature
    ω = hvar.ω
    terms = BasicSymbolic{SymReal}[
        mul_worker(
            SymReal,
            unwrap.([
                Num(binomial(order, j)),
                slow(j),
                get!(() -> ω^(order - j), pieces.powers, (ω, order - j)),
                get!(pieces.trig, (ω, order - j, is_cosine)) do
                    return trig_derivative(is_cosine ? cos : sin, order - j, ω * fast_time)
                end,
            ]),
        ) for j in 0:min(order, degree - 1)
    ]
    isempty(terms) && return Num(0)
    return Num(add_worker(SymReal, terms))
end

"""
The `j`-th `fast_time` derivative of the slow variable `u`, as the slow flow leaves it:
a `slow_time` derivative below `degree`, and zero from `degree` on.
"""
function slow_derivative(u::Num, j::Int; slow_time::Num, degree::Int)
    j < degree && return d(u, slow_time, j)
    return Num(0)
end

"The `m`-th derivative of `f(θ)` for `f` either `cos` or `sin`."
function trig_derivative(f::Union{typeof(cos),typeof(sin)}, m::Int, θ::Num)
    shift = mod(m + (f === sin ? 3 : 0), 4) # sin(θ) = cos(θ - π/2)
    shift == 0 && return cos(θ)
    shift == 1 && return -sin(θ)
    shift == 2 && return -cos(θ)
    return sin(θ)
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
    new_eom = deepcopy(eom)
    fourier_transform!(new_eom, time)
    return new_eom
end

function fourier_transform!(eom::HarmonicEquation, time::Num)
    avg_eqs = Vector{Equation}(undef, length(eom.variables))
    natural_variables = collect(keys(QuestBase.source(eom).equations))
    complex_variables = QuestBase.source(eom).complex_variables
    # the equations of a complex variable `a` project as `R + iI` onto `e^{-iωt}`: the real
    # part `R cos(ωt) - I sin(ωt)` for `u`, the imaginary part `R sin(ωt) + I cos(ωt)` for `v`
    for (i, hvar) in enumerate(eom.variables)
        hvar.kind == RealPart || continue
        re, im = complex_variables[hvar.natural_variable]
        R, I = (eom.equations[findfirst(isequal(x), natural_variables)] for x in (re, im))
        ω = hvar.ω
        specs = isequal(ω, 0) ? [(0, cos)] : [(ω, cos), (ω, sin)]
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
        eq_idx = findfirst(x -> isequal(x, hvar.natural_variable), natural_variables)
        push!(get!(groups, eq_idx, Int[]), i)
    end

    for (eq_idx, idxs) in groups
        specs = map(idxs) do i
            hvar = eom.variables[i]
            if hvar.kind == CosineQuadrature
                (hvar.ω, cos)
            elseif hvar.kind == SineQuadrature
                (hvar.ω, sin)
            else
                (0, cos) # zero-harmonic: pick out the constants
            end
        end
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
stability and linear response use the Floquet exponents of the quadratic eigenvalue problem
(recommended for multi-harmonic ansätze). The steady states do not depend on `degree`; time
evolution takes the kept derivatives as states of their own.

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
    for (x, eq) in diff_eom.equations
        is_rotated(diff_eom, x) && continue
        any(isequal(unwrap(fast_time)), Symbolics.get_variables(eq.lhs - eq.rhs)) ||
            continue
        throw(
            ArgumentError(
                "The equation of $x depends on $fast_time, but $x has no harmonics, so \
                harmonic balance keeps only its zero harmonic and drops that dependence. \
                Add a harmonic with `add_harmonic!`, or average the fast oscillation with \
                `get_krylov_equations`."
            ),
        )
    end

    # a force on each natural equation follows the derivation, to give its `forcing`
    probed, forces = add_probe_forces(diff_eom, fast_time)
    # substitute the harmonics into the differential equation and drop derivatives of
    # order `degree`, the slow flow
    eom = slow_flow_ansatz(probed; fast_time, slow_time, degree)
    # perform averaging over the frequencies originally specified in dEOM
    fourier_transform!(eom, fast_time)
    # drop higher powers of the first-order derivatives of the rotated variables; those of a
    # variable that is not rotated are not small
    rotated = Num[
        hvar.symbol for hvar in eom.variables if is_rotated(diff_eom, hvar.natural_variable)
    ]
    eom = drop_powers(eom, d(rotated, slow_time), 2)
    remove_probe_forces!(eom, forces, diff_eom)

    explicit_jacobian == true ? add_jacobian!(eom) : nothing
    return eom
end

"""
Whether the natural variable `var` of `diff_eom`, or the complex variable whose parts it
holds, rotates: whether it has a harmonic other than zero.
"""
function is_rotated(diff_eom::DifferentialEquation, var::Num)
    key = if haskey(diff_eom.complex_variables, var)
        first(diff_eom.complex_variables[var])
    else
        var
    end
    return any(ω -> !isequal(ω, 0), diff_eom.harmonics[key])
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

`diff_eom` with a symbolic force added to the right-hand side of the equation of each natural
variable along each term of its harmonic ansatz in `time`, `f cos(ωt) + g sin(ωt)` for a
harmonic `ω` and `f` for a zero harmonic. Also returns the force on each term, as tuples of
the natural variable, the harmonic, its `HarmonicKind` and the force.
"""
function add_probe_forces(diff_eom::DifferentialEquation, time::Num)
    probed = copy(diff_eom)
    forces = Tuple{Num,Num,HarmonicKind,Num}[]
    parts = reduce(
        vcat, [collect(p) for p in values(diff_eom.complex_variables)]; init=Num[]
    )
    # a complex variable is forced as `ȧ = … + ξ e^{-iωt}` with `ξ = fᵣ + i fᵢ`, whose real and
    # imaginary parts force the equations of `aᵣ` and `aᵢ`
    for (a, (re, im)) in diff_eom.complex_variables
        drives = [Num(0), Num(0)]
        for ω in rotations(diff_eom, re)
            fᵣ, fᵢ = Symbolics.variable(gensym(:force)), Symbolics.variable(gensym(:force))
            push!(forces, (a, ω, RealPart, fᵣ), (a, ω, ImaginaryPart, fᵢ))
            c, s = cos(ω * time), sin(ω * time)
            drives .+= [fᵣ * c + fᵢ * s, fᵢ * c - fᵣ * s]
        end
        for (x, drive) in zip((re, im), drives)
            eq = probed.equations[x]
            probed.equations[x] = eq.lhs ~ eq.rhs + drive
        end
    end
    for x in keys(diff_eom.harmonics)
        any(isequal(x), parts) && continue
        ωs = rotations(diff_eom, x)
        drive = Num(0)
        for ω in ωs
            terms = if isequal(ω, 0)
                ((ZeroHarmonic, Num(1)),)
            else
                ((CosineQuadrature, cos(ω * time)), (SineQuadrature, sin(ω * time)))
            end
            for (kind, term) in terms
                f = Symbolics.variable(gensym(:force))
                push!(forces, (x, ω, kind, f))
                drive += f * term
            end
        end
        eq = probed.equations[x]
        probed.equations[x] = eq.lhs ~ eq.rhs + drive
    end
    return probed, forces
end

"""
$(TYPEDSIGNATURES)

Set the `forcing` of `eom`, derived with the `forces` of [`add_probe_forces`](@ref), as the
response `-∂(lhs - rhs)/∂f` of its equations to the force along the ansatz term of each
harmonic variable, and the `ansatz_forcing` of the ansatz alike. Then remove the forces from
the equations, the ansatz and the parameters, and set
`source` as the system `eom` was derived from.
"""
function remove_probe_forces!(eom::HarmonicEquation, forces, source::DifferentialEquation)
    # the derivatives below the order of an unrotated variable, which Krylov-Bogoliubov
    # averages as variables of their own, are not forced: their columns vanish
    columns = map(eom.variables) do hv
        i = findfirst(forces) do (x, ω, kind, _)
            return isequal(x, hv.natural_variable) && isequal(ω, hv.ω) && kind == hv.kind
        end
        return isnothing(i) ? Symbolics.variable(gensym(:unforced)) : last(forces[i])
    end
    unforced = Dict(last(f) => 0 for f in forces)
    eom.forcing = [
        -substitute_all(expand_derivatives(Differential(f)(eq.lhs - eq.rhs)), unforced) for
        eq in eom.equations, f in columns
    ]
    eom.equations = substitute_all(eom.equations, unforced)
    response(y, f) = substitute_all(expand_derivatives(Differential(f)(y)), unforced)
    eom.ansatz_forcing = Dict(
        x => FourierComponent[
            FourierComponent(c.frequency, response(c.cosine, f), response(c.sine, f))
            for c in series, f in columns
        ] for (x, series) in eom.ansatz
    )
    eom.ansatz = Dict(
        x => FourierComponent[substitute_all(c, unforced) for c in series] for
        (x, series) in eom.ansatz
    )
    filter!(p -> !any(f -> isequal(last(f), p), forces), eom.parameters)
    eom.source_equations = source
    return eom
end
