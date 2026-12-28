"""
Compile the Jacobian from `prob`, inserting `fixed_parameters`.
Returns a function that takes a vector of variables and `swept_parameters` to give the Jacobian.
The order of the vector is first the variables, then the swept parameters.
For LC variables called "hopf", the Jacobian is already compiled.
For Type stability the function is wrapped in a FunctionWrapper.

The Jacobian is evaluated implicitly, see [`get_implicit_Jacobian`](@ref), or with `backend`
if one is given, see [`get_ad_Jacobian`](@ref). Neither reads `eom.jacobian`, the Jacobian of
the system rearranged so the derivatives stand alone on one side. All three give the same
matrix at a steady state, but the rearrangement inverts the mass matrix symbolically and the
result is compiled as one expression:

| system                   | rearranged | implicit | first call | per call    |
|:-------------------------|-----------:|---------:|-----------:|------------:|
| Duffing                  |    181     |    69    | 0.02/0.13s | 0.17/1.18µs |
| two-tone Duffing         |   1632     |   340    | 0.10/0.13s | 0.60/2.38µs |
| two-tone, `η*x^2*d(x,t)` | 366698     |  1036    | 583/0.12s  | 610/5.9µs   |

Nonlinear damping over several harmonics blows the rearranged expression up by two orders of
magnitude, and LLVM then needs ten minutes on the first call. The implicit route pays a small
dense solve per call instead, which costs about a microsecond on the systems where the
rearranged Jacobian was cheap and wins outright everywhere else.
"""
function compile_jacobian(
    eom::HarmonicEquation,
    ::Type{SolT},
    swept::OrderedDict,
    fixed::OrderedDict,
    ::ImplicitJacobian,
) where {SolT}
    sym_order = free_symbols(eom, swept)
    if any(hv -> hv.kind == LimitCycleFrequency, eom.variables)
        return JacobianFunction(SolT)(eom.jacobian) # already a compiled gauge-fixed function, see LimitCycles
    end
    return get_implicit_Jacobian(eom; sym_order, rules=fixed)
end

function compile_jacobian(
    eom::HarmonicEquation,
    ::Type{SolT},
    swept::OrderedDict,
    fixed::OrderedDict,
    jac::ADJacobian,
) where {SolT}
    sym_order = free_symbols(eom, swept)
    if any(hv -> hv.kind == LimitCycleFrequency, eom.variables)
        return JacobianFunction(SolT)(eom.jacobian)
    end
    return JacobianFunction(SolT)(
        get_ad_Jacobian(eom; sym_order, rules=fixed, backend=jac.backend)
    )
end

"""
Take a matrix containing symbolic variables `variables` and keys of `fixed_parameters`.
Substitute the values according to `fixed_parameters` and build a zero-LLVM-compile
`StraightLinePrograms` evaluator taking numerical arguments in the order set in `variables`.
"""
function compile_matrix(
    mat::Matrix{Num}, variables::Vector{Num}; rules=Dict()
)::CompiledMatrix
    return build_slp_matrix(mat, variables; rules)
end

function compile_matrix_wrapped(
    mat::Matrix{Num}, variables::Vector{Num}; rules=Dict()
)::JacobianFunction(ComplexF64)
    m = build_slp_matrix(mat, variables; rules)
    return JacobianFunction(ComplexF64)(m)
end

function compute_and_compile_Jacobian(
    equations::Vector{Num},
    variables::Vector{Num},
    soltype::DataType,
    swept::AbstractDict,
    fixed::AbstractDict,
)
    return build_slp_direct_jacobian(equations, variables, swept, fixed)
end

function free_symbols(eom::HarmonicEquation, swept::OrderedDict)::Vector{Num}
    return vcat(declare_variables(eom), collect(keys(swept)))
end

"""
Code follows for an implicit treatment of the Jacobian. Usually we rearrange the linear response
equations to have time-derivatives on one side. This may be extremely costly. Implicit evaluation
means only solving the equations AFTER numerical values have been plugged in, giving a constant
time cost per run.
"""

# # TODO COMPILE THIS?
"""
$(TYPEDSIGNATURES)

Construct a function for the Jacobian of `eom` using `rules=Dict()`.

Necessary matrix inversions are only performed AFTER substituting numerical values at each call,
avoiding huge symbolic operations.

Returns a function `f(soln::OrderedDict{Num,T})::Matrix{T}`.
"""
function get_implicit_Jacobian(eom::HarmonicEquation; sym_order, rules=Dict())
    return build_slp_implicit_jacobian(eom, sym_order, rules)
end

"Compile the harmonic equations as `f([u..., u̇..., swept...])`, the residual the Jacobian blocks are the derivatives of."
function compile_residual(eom::HarmonicEquation, sym_order::Vector{Num}; rules=Dict())
    T = get_independent_variables(eom)[1]
    vars = get_variables(eom)
    n = length(vars)
    dsyms = [declare_variable("__du" * string(i)) for i in 1:n]
    subs = Dict{Num,Num}()
    for i in 1:n
        v = vars[i]
        subs[d(v, T, 1)] = dsyms[i]
        subs[v] = remove_brackets(v)
    end
    R = Num[
        substitute_all(Symbolics.expand_derivatives(eq.lhs - eq.rhs), subs) for
        eq in eom.equations
    ]
    R = substitute_all.(R, Ref(rules))
    args = Num[sym_order[1:n]..., dsyms..., sym_order[(n + 1):end]...]
    f = Symbolics.build_function(R, args; expression=Val(false), cse=true)
    return (f isa Tuple ? f[1] : f), n
end

split_real_imag(o) = vcat(real.(o), imag.(o))

"""
$(TYPEDSIGNATURES)

Construct a function for the Jacobian of `eom`, differentiating the harmonic equations with
`backend` rather than symbolically.

`backend` is an ADTypes backend such as `AutoForwardDiff()`; load the differentiation package
it names to make it available. Both this and [`get_implicit_Jacobian`](@ref) solve for the
derivatives only once the parameters have values, so they agree at every steady state.

Returns a function `f(vals::Vector)::Matrix`.
"""
function get_ad_Jacobian(eom::HarmonicEquation; sym_order, rules=Dict(), backend)
    f, n = compile_residual(eom, sym_order; rules)

    # The harmonic equations are polynomial, hence holomorphic, so a perturbation along the
    # real axis already carries the full complex derivative. Differentiating that and splitting
    # the result into real and imaginary parts keeps every backend on the real inputs they all
    # accept, while still admitting the complex solutions the Jacobian is evaluated at.
    function residual_wrt_state(a, c)
        return split_real_imag(
            f(vcat(complex.(a, c[1]), zeros(Complex{eltype(a)}, n), c[2]))
        )
    end
    function residual_wrt_deriv(b, c)
        return split_real_imag(f(vcat(c[1], complex.(b, zeros(length(b))), c[2])))
    end

    # No `prepare_jacobian`: `classify_solutions` evaluates the Jacobian under `Threads.@threads`,
    # and a preparation object holds buffers the backend writes into, so sharing one across
    # threads races and silently misclassifies the odd solution.
    function evaluate_ad_jacobian(vals::Vector)
        u = ComplexF64.(vals[1:n])
        rest = ComplexF64.(vals[(n + 1):end])
        M0 = DifferentiationInterface.jacobian(
            residual_wrt_state, backend, real.(u), Constant((imag.(u), rest))
        )
        M1 = DifferentiationInterface.jacobian(
            residual_wrt_deriv, backend, zeros(n), Constant((u, rest))
        )
        J0 = complex.(M0[1:n, :], M0[(n + 1):(2n), :])
        J1 = complex.(M1[1:n, :], M1[(n + 1):(2n), :])
        # `check=false` to match the implicit route: solution arrays are NaN-padded, and a
        # Jacobian at a padded entry has to come back NaN rather than throw.
        ldiv!(lu!(J1; check=false), J0)
        return J0 .= .-J0
    end
    return evaluate_ad_jacobian
end

# for implicit evaluation, the numerical values precede the rearrangement
# for limit cycles, the zero eigenvalue causes the rearrangement to fail -> filter it out
# THIS SETS ALL DERIVATIVES TO ZERO - assumes use for steady states
# `order=k` is the coefficient of the `k`-th slow-time derivatives, which the harmonic
# equations keep for an unrotated variable up to its order, and for a rotated one below the
# `degree` of the slow flow
function derivative_jacobian_matrix(eom::HarmonicEquation; order=0)
    vars_simp = Dict([var => remove_brackets(var) for var in get_variables(eom)])
    T = get_independent_variables(eom)[1]
    J = get_Jacobian(eom.equations, d(get_variables(eom), T, order))

    return Symbolics.expand_derivatives.(substitute_all(J, vars_simp)) # a symbolic matrix to be compiled
end
