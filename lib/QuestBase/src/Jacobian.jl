"""
$(TYPEDSIGNATURES)

Lower higher slow-time derivatives in a rearranged `HarmonicEquation` to auxiliary first-order
state variables `uˍT1`, `uˍT2`, ..., returning `(states, rates, n_lowered)`.
"""
function lower_slow_derivatives(eom::HarmonicEquation)
    time = only(get_independent_variables(eom))
    vars = get_variables(eom)
    orders = collect(values(derivative_orders(eom)))
    for i in eachindex(vars)
        orders[i] == 0 && throw(
            ArgumentError(
                "Variable $(vars[i]) has no time derivative in `eom`; cannot lower to a \
                first-order flow.",
            ),
        )
    end
    lower = Tuple{Int,Int,Num}[
        (i, k, Symbolics.variable(Symbol(var_name(vars[i]), "ˍT", k))) for
        i in eachindex(vars) for k in 1:(orders[i] - 1)
    ]
    states = Num[vars; last.(lower)]
    derivatives = Dict{Num,Num}(d(vars[i], time, k) => s for (i, k, s) in lower)
    highest = substitute_all(Num[Num(eq.lhs) for eq in eom.equations], derivatives)
    # the `k`-th derivative of `u` changes at the rate of the next, the highest by its equation
    rate(i, k) = k + 1 == orders[i] ? highest[i] : derivatives[d(vars[i], time, k + 1)]
    rates = vcat(
        Num[rate(i, 0) for i in eachindex(vars)], Num[rate(i, k) for (i, k, _) in lower]
    )
    return states, rates, length(lower)
end

"""
$(SIGNATURES)

Obtain the symbolic Jacobian matrix of `eom`, the linearised right-hand side of its
first-order flow ``d\\mathbf{s}/dT = F(\\mathbf{s})``. For harmonic equations of first order the
state ``\\mathbf{s}`` is the harmonic variables. Harmonic equations that keep higher
slow-time derivatives are lowered to first order: the state lists the variables, then the
derivatives below the order of each variable, e.g. `[u1, v1, a1, a1ˍT1]`, and the matrix is
the companion matrix of the polynomial eigenvalue problem. Its eigenvalues are then all
the eigenvalues of that problem, including the frequency-shifted copies of each Floquet
exponent that the stability analysis drops.
"""
function get_Jacobian(eom::HarmonicEquation)::Matrix{Num}
    rearr = !is_rearranged(eom) ? rearrange_standard(eom) : eom
    vars = get_variables(eom)
    states, rates, _ = lower_slow_derivatives(rearr)
    J = get_Jacobian(rates, states)
    return substitute_all(J, Dict(var => remove_brackets(var) for var in vars))
end

"""
$(SIGNATURES)

Fill in the symbolic Jacobian of `eom`, keeping the placeholder when deriving it symbolically
is too expensive.

This is opt-in, for inspecting the matrix. Stability analysis does not use it: it evaluates
the Jacobian implicitly, solving for the derivatives numerically once the parameters have
values, which agrees with this matrix at every steady state and stays cheap on systems where
this one does not.

[`get_Jacobian`](@ref) first rearranges the system so the derivatives stand alone on one
side, which is a symbolic linear solve. That solve grows combinatorially with the size of
the system: a van der Pol ansatz in three harmonics is already prohibitive.
"""
function add_jacobian!(eom::HarmonicEquation)
    for (var, order) in derivative_orders(eom)
        order > 1 && throw(
            ArgumentError(
                "The harmonic equations keep the derivative of order $order of $var, so \
                stability analysis uses the polynomial eigenvalue problem instead of a \
                Jacobian. Derive them without `explicit_jacobian=true`; `get_Jacobian` \
                gives the companion matrix for inspection.",
            ),
        )
    end
    jacobian = try
        get_Jacobian(eom)
    catch error
        error isa BareissTooLarge || rethrow()
        @debug "Symbolic Jacobian abandoned, it will be evaluated implicitly" error
        return eom.jacobian
    end
    return eom.jacobian .= jacobian
end

"Get the Jacobian of a set of equations `eqs` with respect to the variables `vars`."
function get_Jacobian(eqs::Vector{Num}, vars::Vector{Num})::Matrix{Num}
    length(eqs) == length(vars) || error("Jacobians are only defined for square systems!")
    M = Matrix{Num}(undef, length(vars), length(vars))
    for idx in CartesianIndices(M)
        M[idx] = expand_derivatives(d(eqs[idx[1]], vars[idx[2]]))
    end
    return M
end

function get_Jacobian(eqs::Vector{Equation}, vars::Vector{Num})::Matrix{Num}
    expr = Num[getfield(eq, :lhs) - getfield(eq, :rhs) for eq in eqs]
    return get_Jacobian(expr, vars)
end
