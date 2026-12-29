"""
$(TYPEDEF)

Holds differential equation(s) of motion and a set of harmonics to expand each variable.
This is the primary input for `HarmonicBalance.jl`. After inputting the equations,
the harmonics ansatz needs to be specified using `add_harmonic!`.

Each variable has an equation of its own order and is real or complex. A complex variable
`@variables a(t)::Complex` is held by its real and imaginary parts `aᵣ(t)` and `aᵢ(t)`,
which carry the parts of its equation; its harmonics belong to `a`.

## Example
```julia-repl
julia> @variables t, x(t), y(t), ω0, ω, F, k;

# equivalent ways to enter the simple harmonic oscillator
julia> DifferentialEquation(d(x,t,2) + ω0^2 * x - F * cos(ω*t), x);
julia> DifferentialEquation(d(x,t,2) + ω0^2 * x ~ F * cos(ω*t), x);

# two coupled oscillators, one of them driven
julia> DifferentialEquation(
    [d(x,t,2) + ω0^2 * x - k*y, d(y,t,2) + ω0^2 * y - k*x] .~ [F * cos(ω*t), 0], [x,y]
);

# a first-order logistic equation with a modulated growth rate
julia> DifferentialEquation(d(x,t) ~ (1 + F * cos(ω*t)) * x - x^2, x);

# a driven Kerr cavity, a complex first-order equation
julia> @variables a(t)::Complex, κ;
julia> DifferentialEquation(d(a,t) ~ -im * ω0 * a - κ/2 * a - im * k * conj(a) * a * a + F, a);
```
"""
mutable struct DifferentialEquation
    """Assigns to each variable an equation of motion."""
    equations::OrderedDict{Num,Equation}
    """Assigns to each natural variable a set of harmonics."""
    harmonics::OrderedDict{Num,OrderedSet{Num}}
    """Assigns to each complex variable its real and imaginary parts."""
    complex_variables::OrderedDict{Num,Tuple{Num,Num}}
    """Linear coupling matrix mapping per-variable probes to each equation's RHS (empty when unprobed)."""
    probe::Matrix{Num}

    function DifferentialEquation(eqs)
        return new(
            eqs,
            OrderedDict{Num,OrderedSet{Num}}(var => OrderedSet{Num}() for var in keys(eqs)),
            OrderedDict{Num,Tuple{Num,Num}}(),
            zeros(Num, length(eqs), 0),
        )
    end

    function DifferentialEquation()
        return new(
            OrderedDict{Num,Equation}(),
            OrderedDict{Num,OrderedSet{Num}}(),
            OrderedDict{Num,Tuple{Num,Num}}(),
            zeros(Num, 0, 0),
        )
    end

    function DifferentialEquation(eqs::Vector{Equation}, vars::Vector{Num})
        if length(eqs) != length(vars)
            throw(ArgumentError("The number of equations and variables are not the same."))
        end
        return DifferentialEquation(OrderedDict(zip(vars, eqs)))
    end

    function DifferentialEquation(exprs::Vector{Num}, vars::Vector{Num})
        return DifferentialEquation(exprs .~ Int(0), vars)
    end

    function DifferentialEquation(eq::Equation, var::Num)
        typerhs = typeof(eq.rhs)
        typelhs = typeof(eq.lhs)
        if eq.rhs isa AbstractVector || eq.lhs isa AbstractVector
            throw(
                ArgumentError(
                    "Equations of the form $(typelhs)~$(typerhs) are not supported.
                    Commonly one forgot to broadcast the equation symbol `~`."
                ),
            )
        end
        return DifferentialEquation([eq], [var])
    end
    function DifferentialEquation(eq::Equation, vars::Vector{Num})
        typerhs = typeof(eq.rhs)
        typelhs = typeof(eq.lhs)
        return throw(
            ArgumentError(
                "The variables are of type $(typeof(vars)). Whereas you gave one equation of
                type $(typelhs)~$(typerhs). Commonly one forgot to broadcast the equation symbol `~`.",
            ),
        )
    end
    DifferentialEquation(lhs::Num, var::Num) = DifferentialEquation([lhs ~ Int(0)], [var])
end

"""
$(TYPEDSIGNATURES)

The system of the equations `eqs` of the variables `vars`, real or complex. The equation of
a real variable must be real, e.g. `g * conj(a) * a`.
"""
function DifferentialEquation(eqs::AbstractVector, vars::AbstractVector)
    length(eqs) == length(vars) ||
        throw(ArgumentError("The number of equations and variables are not the same."))
    diff_eq = DifferentialEquation()
    rules = Dict{Num,Num}()
    split = [complex_equation(eq) for eq in eqs]
    highest = maximum(Iterators.flatten(split); init=0) do e
        return maximum(count_derivatives, Symbolics.get_variables(e); init=0)
    end
    for var in vars
        var isa Complex{Num} && !isequal(var.im, 0) || continue
        natural = natural_variable(var)
        t = only(arguments(unwrap(natural)))
        name = var_name(natural)
        parts = (declare_variable(name * "ᵣ", Num(t)), declare_variable(name * "ᵢ", Num(t)))
        diff_eq.complex_variables[natural] = parts
        # `substitute` does not reach into derivatives, which therefore have rules of their own
        for (part, symbol) in zip((var.re, var.im), parts), k in 0:highest
            rules[d(part, Num(t), k)] = d(symbol, Num(t), k)
        end
    end
    for (eq, var) in zip(split, vars)
        # folding evaluates the constants the split leaves, such as `exp(0)` from `exp(-iωt)`,
        # and the parity of cosine and sine those of `exp(-iωt)`, such as `sin(-ωt)`
        real_parts = map(eq) do e
            folded = Symbolics.substitute(e, rules; fold=Val(true))
            return trig_parity(folded.lhs) ~ trig_parity(folded.rhs)
        end
        if var isa Complex{Num} && !isequal(var.im, 0)
            length(real_parts) == 2 || throw(
                ArgumentError("The equation of the complex variable $var is real: $eq.")
            )
            natural = natural_variable(var)
            for (part, e) in zip(diff_eq.complex_variables[natural], real_parts)
                diff_eq.equations[part] = e
            end
            diff_eq.harmonics[natural] = OrderedSet{Num}()
        else
            x = var isa Complex{Num} ? var.re : var
            imaginary = real_parts[2:end]
            all(e -> isequal(Num(Symbolics.expand(e.lhs - e.rhs)), Num(0)), imaginary) ||
                throw(
                    ArgumentError(
                        "The equation of the real variable $x has an imaginary part: \
                    $(only(imaginary))."
                    ),
                )
            diff_eq.equations[x] = first(real_parts)
            diff_eq.harmonics[x] = OrderedSet{Num}()
        end
    end
    diff_eq.probe = zeros(Num, length(diff_eq.equations), 0)
    return diff_eq
end

"""
$(TYPEDSIGNATURES)

Return `true` if `diff_eq` carries an explicit linear probe coupling matrix.
"""
has_probe(diff_eq::DifferentialEquation)::Bool = !isempty(diff_eq.probe)

DifferentialEquation(eq, var::Complex{Num}) = DifferentialEquation([eq], [var])

"The natural variable `a(t)` of the complex variable `a`, declared as `@variables a(t)::Complex`."
natural_variable(a::Complex{Num}) = Num(only(arguments(unwrap(a.re))))

"`expr` with cosines and sines of negative arguments, such as `sin(-ωt)`, made even and odd."
function trig_parity(x::SymbolicNode)
    return @match x begin
        BSImpl.AddMul(;) || BSImpl.Div(;) => apply_termwise(trig_parity, x)
        BSImpl.Term(; f, args) => begin
            changed = false
            mapped = Vector{SymbolicNode}(undef, length(args))
            @inbounds for i in eachindex(args)
                a = trig_parity(args[i])
                mapped[i] = a
                changed |= (a !== args[i])
            end
            rebuilt =
                changed ? SymbolicUtils.maketerm(SymbolicNode, f, mapped, nothing) : x
            if (f === cos || f === sin) && length(mapped) == 1
                arg = mapped[1]
                if iscall(arg) &&
                    operation(arg) === (*) &&
                    any(
                        a -> isconst(a) && is_negative_real(unwrap_const(a)),
                        arguments(arg),
                    )
                    return f === cos ? cos(-arg) : -sin(-arg)
                end
            end
            rebuilt
        end
        _ => x
    end
end
trig_parity(expr::Num) = Num(trig_parity(unwrap(expr)))
trig_parity(expr::Number) = expr

"The real and imaginary parts of an equation, or only its real part if it is real."
complex_equation(eq::Equation) = Equation[eq]
complex_equation(eq::AbstractVector{Equation}) = Equation[eq...]
complex_equation(eq::Num) = Equation[eq ~ 0]
complex_equation(eq::Complex{Num}) = Equation[real(eq) ~ 0, imag(eq) ~ 0]

function Base.copy(diff_eq::DifferentialEquation)
    new_eq = DifferentialEquation()
    new_eq.equations = copy(diff_eq.equations)
    new_eq.harmonics = OrderedDict{Num,OrderedSet{Num}}(
        var => copy(harmonics) for (var, harmonics) in diff_eq.harmonics
    )
    new_eq.complex_variables = copy(diff_eq.complex_variables)
    new_eq.probe = copy(diff_eq.probe)
    return new_eq
end

"show method of the type `DifferentialEquation`"
function Base.show(io::IO, diff_eq::DifferentialEquation)
    println(io, "System of ", length(keys(diff_eq.equations)), " differential equations")
    println(io, "Variables:       ", join(keys(diff_eq.equations), ", "))
    for (a, (re, im)) in diff_eq.complex_variables
        println(io, "Complex:         ", a, " = ", re, " + i ", im)
    end
    print(io, "Harmonic ansatz: ")
    for (var, harmonics) in diff_eq.harmonics
        print(io, var, " => ", join(string.(harmonics), ", "), ";   ")
    end
    println(io, "\n")
    for eq in values(diff_eq.equations)
        println(io, eq)
    end
    return nothing
end

"""
$(TYPEDSIGNATURES)

Return the dependent variables of `diff_eom`.
"""
Symbolics.get_variables(diff_eom::DifferentialEquation)::Vector{Num} =
    collect(keys(diff_eom.equations))

"""
$(TYPEDSIGNATURES)

The variables of `diff_eom` that carry harmonics: each real variable, and each complex
variable in place of its parts.

See also [`parts`](@ref).
"""
natural_variables(diff_eom::DifferentialEquation) = collect(keys(diff_eom.harmonics))

"""
$(TYPEDSIGNATURES)

The variables of `diff_eom` whose equations make up that of the natural variable `x`:
`[aᵣ, aᵢ]` for a complex variable `a`, `[x]` for a real one.
"""
function parts(diff_eom::DifferentialEquation, x::Num)
    haskey(diff_eom.complex_variables, x) && return collect(diff_eom.complex_variables[x])
    return [x]
end

"""
$(TYPEDSIGNATURES)

Check if all equations in `diff_eom` are harmonic with respect to `t`. The function takes a
differential equation system `diff_eom` and a variable `t`, and returns `true` if all equations
are harmonic with respect to `t`, otherwise it returns `false`.
"""
is_harmonic(diff_eom::DifferentialEquation, t::Num)::Bool =
    all(eq -> is_harmonic(eq, t), values(diff_eom.equations))

"""
$(TYPEDSIGNATURES)

Return the terms of `diff_eom` which are not polynomial in its variables, see
[`nonpolynomial_terms`](@ref). An empty result means every equation is a polynomial in the
variables and their derivatives, which averaging requires.
"""
function nonpolynomial_terms(diff_eom::DifferentialEquation)
    vars = get_variables(diff_eom)
    return unique(
        reduce(
            vcat,
            [nonpolynomial_terms(eq, vars) for eq in values(diff_eom.equations)];
            init=SymbolicNode[],
        ),
    )
end

"""
$(TYPEDSIGNATURES)

Return the independent variables of `diff_eom`.
"""
function get_independent_variables(diff_eom::DifferentialEquation)
    return unique(
        Num[Num(arg) for x in keys(diff_eom.equations) for arg in arguments(unwrap(x))]
    )
end

"Return the mapping of complex natural variables to their `(real, imag)` parts."
complex_variables(diff_eq::DifferentialEquation) = diff_eq.complex_variables
complex_variables(::Any) = OrderedDict{Num,Tuple{Num,Num}}()

"""
$(TYPEDSIGNATURES)

Add the harmonic `ω` to the harmonic ansatz used to expand the variable `var` in `diff_eom`.

## Example

# define the simple harmonic oscillator and specify that x(t) oscillates with frequency ω
```julia-repl
julia> @variables t, x(t), y(t), ω0, ω, F, k;
julia> diff_eq = DifferentialEquation(d(x,t,2) + ω0^2 * x ~ F * cos(ω*t), x);
julia> add_harmonic!(diff_eq, x, ω) # expand x using ω

System of 1 differential equations
Variables:       x(t)
Harmonic ansatz: x(t) => ω;

(ω0^2)*x(t) + Differential(t)(Differential(t)(x(t))) ~ F*cos(t*ω)
```
"""
function add_harmonic!(diff_eom::DifferentialEquation, var::Num, ω)
    haskey(diff_eom.harmonics, var) ||
        throw(ArgumentError("$var is not a natural variable of the system: \
            $(join(natural_variables(diff_eom), ", "))."))
    harmonics = diff_eom.harmonics[var]
    if ω isa Union{Num,Number,BasicSymbolic}
        push!(harmonics, ω)
    else
        for h in ω
            push!(harmonics, h)
        end
    end
    return nothing
end

"""
$(TYPEDSIGNATURES)

Add the harmonic `ω` to the complex variable `var` of `diff_eom`, as the term
``(u + i v) e^{-i\\omega t}`` of its harmonic ansatz.
"""
function add_harmonic!(diff_eom::DifferentialEquation, var::Complex{Num}, ω)
    natural = natural_variable(var)
    haskey(diff_eom.complex_variables, natural) ||
        throw(ArgumentError("$natural is not a complex variable of the system."))
    return add_harmonic!(diff_eom, natural, ω)
end

"""
$(TYPEDSIGNATURES)

The order of the highest derivative of `var` in the equations of `diff_eom`.
"""
function derivative_order(diff_eom::DifferentialEquation, var::Num)
    return derivative_orders(diff_eom)[var]
end

"The order of the highest derivative of each variable of `diff_eom` in its equations."
function derivative_orders(diff_eom::DifferentialEquation)
    return derivative_orders(collect(values(diff_eom.equations)), get_variables(diff_eom))
end

function scan_derivatives!(orders::OrderedDict{Num,Int}, node::SymbolicNode)
    @match node begin
        BSImpl.Const(;) || BSImpl.Sym(;) => return nothing
        BSImpl.AddMul(; dict) => for k in keys(dict)
            scan_derivatives!(orders, k)
        end
        BSImpl.Div(; num, den) => begin
            scan_derivatives!(orders, num)
            scan_derivatives!(orders, den)
        end
        BSImpl.Term(; f, args) => if f isa Differential
            total::Int = f.order
            inner::SymbolicNode = only(args)
            while true
                next_step = @match inner begin
                    BSImpl.Term(; f=inner_f, args=inner_args) =>
                        if inner_f isa Differential
                            total += inner_f.order::Int
                            inner = only(inner_args)
                            true
                        else
                            false
                        end
                    _ => false
                end
                next_step || break
            end
            x = Num(inner)
            prev = get(orders, x, -1)
            prev >= 0 && (orders[x] = max(prev, total))
        else
            for a in args
                scan_derivatives!(orders, a)
            end
        end
        _ => if iscall(node)
            for a in arguments(node)
                scan_derivatives!(orders, a)
            end
        end
    end
    return nothing
end

"The order of the highest derivative of each of `vars` in the equations `eqs`."
function derivative_orders(eqs::Vector{Equation}, vars::Vector{Num})
    orders = OrderedDict{Num,Int}(x => 0 for x in vars)
    for eq in eqs
        scan_derivatives!(orders, unwrap(eq.lhs))
        scan_derivatives!(orders, unwrap(eq.rhs))
    end
    return orders
end

"""
$(TYPEDSIGNATURES)

Return the equations of `eom`.
"""
get_equations(eom::DifferentialEquation) = collect(values(eom.equations))

"""
$(TYPEDSIGNATURES)

Checks if the differential equations in `eom` are arranged in standard form, where the highest
derivative of each variable in the system appears isolated on the left-hand side.
"""
function is_rearranged_standard(eom::DifferentialEquation)
    return isequal(getfield.(values(eom.equations), :lhs), highest_derivatives(eom))
end

"The highest derivative of each variable of `eom` in its equations."
function highest_derivatives(eom::DifferentialEquation)
    t = get_independent_variables(eom)[1]
    return Num[d(x, t, n) for (x, n) in derivative_orders(eom)]
end

"""
$(TYPEDSIGNATURES)

Rearrange the equations in `eom` such that the expressions in `new_lhs` appear isolated on the
left-hand sides. Modifies `eom` in place and returns it.
"""
function rearrange!(eom::DifferentialEquation, new_lhs::Vector{Num})
    soln = solve_linear_system(get_equations(eom), new_lhs)
    eom.equations = OrderedDict(zip(collect(keys(eom.equations)), new_lhs .~ soln))
    return eom
end

"""
$(TYPEDSIGNATURES)

Non-mutating version of [`rearrange!`](@ref).
"""
function rearrange(eom::DifferentialEquation, new_lhs::Vector{Num})
    return rearrange!(copy(eom), new_lhs)
end

"""
$(TYPEDSIGNATURES)

Rearrange `eom` to standard form, with the highest derivative of each variable in the system
isolated on the left-hand side. Modifies `eom` in place and returns it.
"""
function rearrange_standard!(eom::DifferentialEquation)
    return rearrange!(eom, highest_derivatives(eom))
end

"""
$(TYPEDSIGNATURES)

Non-mutating version of [`rearrange_standard!`](@ref).
"""
rearrange_standard(eom::DifferentialEquation) = rearrange_standard!(copy(eom))

"""
$(TYPEDSIGNATURES)

Add sideband harmonic pairs `ω + ω_lc` and `ω - ω_lc` for every existing harmonic `ω` of
each variable in `eom`.
"""
function add_pairs!(eom::DifferentialEquation, ω_lc::Num)
    for (var, harmonics) in eom.harmonics, ω in collect(harmonics)
        add_harmonic!(eom, var, ω + ω_lc)
        add_harmonic!(eom, var, ω - ω_lc)
    end
    return nothing
end

"""
    add_pairs!(eom::DifferentialEquation; ω_lc::Num, n=1)

Add a limit cycle harmonic `ω_lc` to the system. Equivalent to adding `n` pairs of harmonics
`ω +- ω_lc` for each existing `ω`.
"""
function add_pairs!(eom::DifferentialEquation; ω_lc::Num, n::Int=1)
    foreach(1:n) do _
        return add_pairs!(eom, ω_lc)
    end
    return nothing
end

"""
$(TYPEDSIGNATURES)

Transforms a higher-order differential equation system into an equivalent first-order system
by introducing additional variables. Modifies the system in place. The `time` parameter
specifies the independent variable used for differentiation (defaulting to the sole
independent variable of `diff_eom`). The harmonics are unchanged.
"""
function first_order_transform!(
    diff_eom::DifferentialEquation, time=only(get_independent_variables(diff_eom))
)
    vars = get_variables(diff_eom)
    eqs = collect(values(diff_eom.equations))
    num_orders = derivative_orders(eqs, vars)
    any(iszero, values(num_orders)) &&
        throw(ArgumentError("Each ODE state must appear with a time derivative."))
    orders = OrderedDict{SymbolicNode,Int}(unwrap(v) => ord for (v, ord) in num_orders)
    D = Differential(time)
    highest = Num[(D^ord)(state) for (state, ord) in orders]
    if !is_rearranged_for(eqs, highest)
        rearrange!(diff_eom, highest)
    end
    diff_eom.equations = lower_ode_order(diff_eom.equations, time, orders)
    return nothing
end

function is_rearranged_for(eqs::Vector{Equation}, highest::Vector{Num})
    length(eqs) == length(highest) || return false
    for (eq, h) in zip(eqs, highest)
        isequal(eq.lhs, h) || return false
    end
    highest_u = unwrap.(highest)
    for eq in eqs
        for v in get_variables(eq.rhs)
            any(h -> isequal(v, h), highest_u) && return false
        end
    end
    return true
end

function lower_ode_order(equations, independent_variable, orders)
    D = Differential(independent_variable)
    lowered = Dict(
        state =>
            [lower_varname(state, independent_variable, order) for order in 0:(count - 1)]
        for (state, count) in orders
    )
    # diff2term does not walk composite expressions. Replace derivative nodes
    # explicitly with the very same symbols used to declare the new states.
    rules = Dict(
        Num((D^order)(state)) => Num(lowered[state][order + 1]) for (state, count) in
                                                                    orders for
        order in 1:(count - 1)
    )
    diff_eqs = empty(equations)
    # Keep highest-derivative equations first, followed by the kinematic chain.
    # The Krylov construction consumes this established ordering.
    for (state, count) in orders
        variable = last(lowered[state])
        rhs = substitute_all(Num(equations[Num(state)].rhs), rules)
        diff_eqs[variable] = D(variable) ~ rhs
    end
    for (state, count) in orders, order in (count - 1):-1:1
        variable = lowered[state][order]
        diff_eqs[variable] = D(variable) ~ lowered[state][order + 1]
    end
    return diff_eqs
end
