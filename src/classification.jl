"""
$(TYPEDSIGNATURES)

Creates a solution class in `res` using the function `func` (parsed into Symbolics.jl input).
The new class is labeled with `name` and stored under `res.classes[name]`.
By default, only physical (real) solutions are classified, and `false` is returned for the rest.
To also classify complex solutions, set `physical=false`.

# Example
```julia
# solve a previously-defined problem
res = get_steady_states(problem, swept_parameters, fixed_parameters)

# classify, store in result.classes["large_amplitude"]
classify_solutions!(res, "sqrt(u1^2 + v1^2) > 1.0" , "large_amplitude")
```

"""
function classify_solutions!(
    res::Result, func::Union{String,Function}, name::String; physical=true
)
    values = classify_solutions(res, func; physical)
    return res.classes[name] = values
end

"""
$(TYPEDSIGNATURES)

Classifies solutions in `res` using the function `func`.
If `physical` is true, only physical solutions are classified.
"""
function classify_solutions(res::Result, func; physical=true)
    f = isa(func, String) ? _build_substituted(func, res) : func
    if physical
        if haskey(res.classes, "physical")
            phys = res.classes["physical"]
            if f isa _SLPComparison
                return _classify_slp_comparison_physical(res, f, phys)
            end
            f_comp = let fn = f
                soln -> _is_physical(soln) && fn(real.(soln))
            end
            vals = transform_solutions(res, f_comp)
            for i in eachindex(vals)
                vals[i] .&= phys[i]
            end
            return vals
        end
        is_phys = _is_physical_predicate(res)
        f_comp_full = let fn = f, ip = is_phys
            soln -> ip(soln) && fn(real.(soln))
        end
        return transform_solutions(res, f_comp_full)
    else
        return transform_solutions(res, f)
    end
end

"""
$(TYPEDSIGNATURES)

Returns an array of booleans classifying `branch` in the solutions in `res`
according to `class`.
"""
function get_class(res::Result, branch::Int64, class::String)
    return branch_values = getindex.(res.classes[class], branch)
end

"""
$(TYPEDSIGNATURES)

Returns an array of booleans classifying each branch in the solutions in `res`
according to `class`.
"""
function get_class(soln::Result, class::String)
    return [get_class(soln, b, class) for b in 1:length(first(soln.solutions))]
end

"""
$(TYPEDSIGNATURES)

Returns true if the solution `soln` of the Result `res` is physical: real-valued, and for
higher-order Krylov-Bogoliubov equations, not a truncation artifact (its last-order Jacobian
correction is smaller in operator norm than the lower-order Jacobian).
`im_tol` : an absolute threshold to distinguish real/complex numbers.
"""
function is_physical(soln::StateDict, res::Result)
    is_phys = _is_physical_predicate(res)
    if is_phys === _is_physical
        var_values = [getindex(soln, v) for v in res.problem.variables]
        return _is_physical(var_values)
    end
    vals = [getindex(soln, v) for v in _free_symbols(res)]
    return is_phys(vals)
end

_is_physical(soln; im_tol=IM_TOL) = all(x -> !isnan(x) && abs(imag(x)) < im_tol, soln)
function _is_physical(res::Result)
    return classify_solutions(res, _is_physical_predicate(res); physical=false)
end

@noinline Base.@nospecializeinfer function _build_last_order_jacobian(
    @nospecialize(eom::HarmonicEquation), @nospecialize(res::Result)
)::_SLPMatrix
    vars = get_variables(eom)
    subs = Dict{Num,Num}(v => remove_brackets(v) for v in vars)
    J = Symbolics.expand_derivatives.(
        substitute_all(get_Jacobian(eom.last_order, vars), subs)
    )
    return compile_matrix(J, _free_symbols(res); rules=res.fixed_parameters)
end

function _last_order_jacobian(res::Result)
    eom = source(res)
    eom isa HarmonicEquation && !isempty(eom.last_order) || return nothing
    return _build_last_order_jacobian(eom, res)
end

@noinline Base.@nospecializeinfer function _is_asymptotically_valid(
    @nospecialize(soln),
    @nospecialize(jacobian),
    @nospecialize(Dg_N),
    @nospecialize(S::Type),
)::Bool
    v = convert(Vector{S}, soln)
    J_N = real.(jacobian(v))
    D_N = real.(Dg_N(real.(soln)))
    (all(isfinite, J_N) && all(isfinite, D_N)) || return false
    J_prev = J_N - D_N
    norm_prev = opnorm(J_prev, 2)
    iszero(norm_prev) && return true
    return opnorm(D_N, 2) < norm_prev
end

function _is_physical_predicate(res::Result{D,S}) where {D,S}
    Dg_N = _last_order_jacobian(res)
    isnothing(Dg_N) && return _is_physical
    jac = res.jacobian
    return function (soln)
        _is_physical(soln) || return false
        return _is_asymptotically_valid(soln, jac, Dg_N, S)
    end
end

"""
$(TYPEDSIGNATURES)

The spectrum deciding the stability of the steady states in `res`: a
[`PolynomialSpectrum`](@ref) if the harmonic equations keep slow-time derivatives beyond the
first, a [`FirstOrderSpectrum`](@ref) of `res.jacobian` otherwise. Limit cycles take it
from their harmonic equations before gauge fixing, with the fixed variable at zero, and
problems entered as explicit equations carry no harmonic equations to take the derivative
blocks from.
"""
stability_spectrum(res::Result) = res.spectrum

_is_family_rotated(hvs, indices) = any(i -> !isequal(hvs[i].ω, 0), indices)

function _family_exponents(eom::HarmonicEquation, hvs, x, indices, slow::Int)
    eigenvalues = length(indices) * slow
    _is_family_rotated(hvs, indices) || return eigenvalues
    n = natural_order(source(eom), x)
    parts = any(i -> hvs[i].kind == RealPart, indices) ? 2 : 1
    return slow >= n ? parts * n : eigenvalues
end

@noinline Base.@nospecializeinfer function _build_polynomial_spectrum(
    @nospecialize(eom::HarmonicEquation),
    @nospecialize(jacobian),
    @nospecialize(sym_order),
    @nospecialize(rules),
    @nospecialize(hvs),
    @nospecialize(natural),
    @nospecialize(families),
    @nospecialize(own),
)
    rotated(x) = _is_family_rotated(hvs, own[x])
    exponents(x, slow::Int) = _family_exponents(eom, hvs, x, own[x], slow)
    copies(slow) = any(x -> exponents(x, slow(x)) < length(own[x]) * slow(x), families)
    # at the fixed parameters, a variable may lose its highest derivatives, e.g. a zero mass
    Js = [substitute_all(_get_J_matrix(eom; order), rules) for order in 0:slow_order(eom)]
    while length(Js) > 2 && all(iszero, last(Js))
        pop!(Js)
    end
    function slow(x)
        order = findlast(J -> any(!iszero, J[:, own[x]]), Js) - 1
        order > 0 || throw(
            ArgumentError(
                "$x has no slow-time derivative at the fixed parameters, so its equation is algebraic and has no stability spectrum.",
            ),
        )
        return order
    end
    length(Js) > 2 || copies(slow) || return FirstOrderSpectrum(jacobian)
    unrotated = findall(i -> !rotated(natural[i]), eachindex(hvs))
    total(xs) = sum(x -> exponents(x, slow(x)), xs; init=0)
    unrotated_exponents = total(filter(!rotated, families))
    rotated_exponents = total(filter(rotated, families))
    harmonics = Num[hv.ω for hv in hvs]
    reference, spacing = copy_spacing(substitute_all(harmonics, rules))
    quadratures = map(findall(hv -> hv.kind == CosineQuadrature, hvs)) do c
        q = findfirst(hvs) do hv
            return hv.kind == SineQuadrature &&
                   isequal(hv.natural_variable, hvs[c].natural_variable) &&
                   isequal(hv.ω, hvs[c].ω)
        end
        isnothing(q) && throw(
            ArgumentError("The cosine quadrature $(hvs[c].name) has no sine quadrature."),
        )
        return (c, q)
    end
    complex_pairs = [
        (i, imaginary_partner(hvs, hvs[i])) for i in findall(hv -> hv.kind == RealPart, hvs)
    ]
    return PolynomialSpectrum(
        _compile_matrix_wrapped(reduce(hcat, Js), sym_order; rules),
        length(Js) - 1,
        _compile_matrix_wrapped(reshape(harmonics, :, 1), sym_order; rules),
        reference,
        spacing,
        quadratures,
        complex_pairs,
        findall(hv -> hv.kind == ZeroHarmonic, hvs),
        unrotated,
        unrotated_exponents,
        rotated_exponents,
    )
end

"""
The spectrum of the steady states of `eom` with the first-order `jacobian`, compiled as a
function of `sym_order` with the `rules` substituted, e.g. the fixed parameters.
"""
function stability_spectrum(eom::HarmonicEquation, jacobian, sym_order, rules)
    hvs = eom.variables
    natural = [hv.natural_variable for hv in hvs]
    families = unique(natural)
    own = Dict(x => findall(isequal(x), natural) for x in families)
    # The counting rule: the `m` harmonic variables of a natural variable that keep its
    # slow-time derivatives up to `slow` give `m slow` eigenvalues. Those of a variable that
    # is not rotated are its Floquet exponents. A rotated one has the exponents of its
    # natural equation of order `n`, `n` per real part, once its harmonic equations keep
    # that order (Hill's method); the other eigenvalues are copies. The slow flow keeps less,
    # and all its eigenvalues stand for exponents.
    copies = any(x -> _family_exponents(eom, hvs, x, own[x], 1) < length(own[x]), families)
    # the eigenvalues of a first-order Jacobian without copies are the exponents
    slow_order(eom) <= 1 && !copies && return FirstOrderSpectrum(jacobian)
    return _build_polynomial_spectrum(
        eom, jacobian, sym_order, rules, hvs, natural, families, own
    )
end

"The order of the natural equation of `x`, a variable or a complex variable of `diff_eq`."
function natural_order(diff_eq::DifferentialEquation, x::Num)
    return QuestBase.derivative_order(diff_eq, first(QuestBase.parts(diff_eq, x)))
end

"The order of the highest slow-time derivative of a harmonic variable in `eom`."
function slow_order(eom::HarmonicEquation)
    return maximum(values(QuestBase.derivative_orders(eom)); init=0)
end

"""
$(TYPEDSIGNATURES)

Returns true if the solution `soln` of the Result `res` is stable.
Stable solutions are real and have all eigenvalues of their stability spectrum
Re(λ) <= 0.
`im_tol` : an absolute threshold to distinguish real/complex numbers.
`rel_tol`: Re(λ) considered <=0 if real.(λ) < rel_tol*abs(λmax)
"""
function is_stable(soln::StateDict, res::Result; kwargs...)
    return _is_stable(collect(values(soln)), stability_spectrum(res); kwargs...)
end

"""
$(TYPEDSIGNATURES)

Returns a function that checks if a solution is stable.
"""
function _is_stable(res::Result; kwargs...)
    spectrum = stability_spectrum(res)
    return _isit(soln) = _is_stable(soln, spectrum; kwargs...)
end

"""
$(TYPEDSIGNATURES)

Returns true if the solution `soln` is stable, with `spectrum` its stability spectrum.
"""
function _is_stable(soln, spectrum; rel_tol=1e-10)
    _is_physical(soln) || return false
    λs = spectrum(soln)
    isempty(λs) && return false
    scale = maximum(Iterators.map(abs, λs))
    return all(x -> real(x) < rel_tol * scale, λs)
end

"""
$(TYPEDSIGNATURES)

Returns true if the solution `soln` of the Result `res` is Hopf-unstable.
Hopf-unstable solutions are real and unstable, with exactly two eigenvalues of their
stability spectrum in the right half-plane, which are complex conjugates of each other.

`im_tol` : an absolute threshold to distinguish real/complex numbers.
"""
function is_Hopf_unstable(soln::StateDict, res::Result)
    return _is_Hopf_unstable(collect(values(soln)), stability_spectrum(res))
end

"""
$(TYPEDSIGNATURES)

Returns a function that checks if a solution is Hopf-unstable.
"""
function _is_Hopf_unstable(res::Result)
    spectrum = stability_spectrum(res)
    return _isit(soln) = _is_Hopf_unstable(soln, spectrum)
end

"""
$(TYPEDSIGNATURES)

Returns true if the solution `soln` is Hopf-unstable, with `spectrum` its stability spectrum.
The instability is judged as for the `"stable"` class, so that no solution is both.
"""
function _is_Hopf_unstable(soln, spectrum; rel_tol=1e-10)
    _is_physical(soln) || return false  # the solution is unphysical anyway
    λs = spectrum(soln)
    isempty(λs) && return false
    scale = maximum(Iterators.map(abs, λs))
    unstable = filter(x -> real(x) >= rel_tol * scale, λs)
    return length(unstable) == 2 && abs(conj(unstable[1]) - unstable[2]) < IM_TOL
end

"""
$(TYPEDSIGNATURES)

Create binary classification of the solutions, where each solution point receives an identifier based
on its permutation of stable branches (allows to distinguish between different phases, which may
have the same number of stable solutions). It works by converting each bitstring
`[is_stable(solution_1), is_stable(solution_2), ...,]` into unique labels.
"""
function classify_binaries!(res::Result)
    # Map each unique clean stability bitstring to a 1-based label in first-appearance order.
    # Avoids Int64 bit-packing overflow for >63 branches and O(N^2) unique/findall scans.
    stable_cls = res.classes["stable"]
    phys_cls = res.classes["physical"]
    label_map = Dict{BitVector,Int}()
    next_label = 0
    for idx in eachindex(res.binary_labels)
        st = stable_cls[idx]
        ph = phys_cls[idx]
        key = BitVector(undef, count(ph))
        k = 0
        @inbounds for b in eachindex(ph)
            if ph[b]
                k += 1
                key[k] = st[b]
            end
        end
        lbl = get(label_map, key, 0)
        if lbl == 0
            next_label += 1
            label_map[key] = next_label
            lbl = next_label
        end
        res.binary_labels[idx] = lbl
    end
    return res.binary_labels
end

"""
$(TYPEDSIGNATURES)

Removes unphysical solutions from the bitstrings in `res`.
"""
function clean_bitstrings(res::Result)
    return [
        [el for el in bit_string[phys_string]] for
        (bit_string, phys_string) in zip(res.classes["stable"], res.classes["physical"])
    ] #remove unphysical solutions from strings
end; #remove unphysical solutions from strings

"""
$(TYPEDSIGNATURES)

Converts a bit array to an integer.
"""
function bitarr_to_int(arr)
    return sum(arr .* (2 .^ collect((length(arr) - 1):-1:0)))
end

"""
$(TYPEDSIGNATURES)

Removes all solution branches from `res` where NONE of the solution falls into `class`.
Typically used to filter out unphysical solutions to prevent huge file sizes.
"""
function filter_result!(res::Result, class::String)
    bools = [any(getindex.(res.classes[class], i)) for i in 1:branch_count(res)]
    res.solutions = [s[bools] for s in res.solutions]
    for c in keys(res.classes)
        res.classes[c] = [s[bools] for s in res.classes[c]]
    end
end

@inline function _classify_eigenvalues(
    λs, rel_tol::Float64, im_tol::Float64
)::Tuple{Bool,Bool}
    isempty(λs) && return (false, false)
    scale = maximum(abs, λs)
    thresh = rel_tol * scale
    all_stable = true
    n_unstab = 0
    u1 = zero(eltype(λs))
    u2 = zero(eltype(λs))
    for λ in λs
        if !(real(λ) < thresh)
            all_stable = false
        end
        if real(λ) >= thresh
            n_unstab += 1
            if n_unstab == 1
                u1 = λ
            elseif n_unstab == 2
                u2 = λ
            end
        end
    end
    return (all_stable, n_unstab == 2 && abs(conj(u1) - u2) < im_tol)
end

function _classify_stability_2x2_real_chunk!(
    stable_cls::Array{BitVector,D},
    hopf_cls::Array{BitVector,D},
    solutions::Array{Vector{Vector{S}},D},
    phys_cls::Array{BitVector,D},
    jac::_SLPImplicitJacobian,
    pars::Vector{Vector{P}},
    n_vars::Int,
    n_pars::Int,
    n_branches::Int,
    rel_tol::Float64,
    im_tol::Float64,
    lo::Int,
    hi::Int,
) where {D,S,P<:Real}
    cart = CartesianIndices(solutions)
    ws = _ImplicitJacobianWorkspace(Float64, jac)
    _vals = Vector{Float64}(undef, n_vars + n_pars)
    J_out = ws.J0
    for lin in lo:hi
        idx = cart[lin]
        @inbounds for i in 1:n_pars
            _vals[n_vars + i] = Float64(pars[i][idx[i]])
        end
        sols_idx = solutions[lin]
        ph_idx = phys_cls[lin]
        st_idx = stable_cls[lin]
        hp_idx = hopf_cls[lin]
        for b in 1:n_branches
            if !ph_idx[b]
                st_idx[b] = false
                hp_idx[b] = false
                continue
            end
            sol_b = sols_idx[b]
            @inbounds for j in 1:n_vars
                _vals[j] = Float64(real(sol_b[j]))
            end
            _eval_implicit_jacobian!(J_out, ws, jac, _vals)
            @inbounds λ1, λ2 = _eigvals_2x2_real(
                J_out[1, 1], J_out[1, 2], J_out[2, 1], J_out[2, 2]
            )
            scale = max(abs(λ1), abs(λ2))
            thresh = rel_tol * scale
            r1 = real(λ1)
            r2 = real(λ2)
            st_idx[b] = (r1 < thresh) & (r2 < thresh)
            hp_idx[b] = (r1 >= thresh) & (r2 >= thresh) & (abs(conj(λ1) - λ2) < im_tol)
        end
    end
    return nothing
end

function _classify_stability_real_chunk!(
    stable_cls::Array{BitVector,D},
    hopf_cls::Array{BitVector,D},
    solutions::Array{Vector{Vector{S}},D},
    phys_cls::Array{BitVector,D},
    jac::_SLPImplicitJacobian,
    pars::Vector{Vector{P}},
    n_vars::Int,
    n_pars::Int,
    n_branches::Int,
    rel_tol::Float64,
    im_tol::Float64,
    lo::Int,
    hi::Int,
) where {D,S,P<:Real}
    cart = CartesianIndices(solutions)
    ws = _ImplicitJacobianWorkspace(Float64, jac)
    _vals = Vector{Float64}(undef, n_vars + n_pars)
    J_out = ws.J0
    for lin in lo:hi
        idx = cart[lin]
        @inbounds for i in 1:n_pars
            _vals[n_vars + i] = Float64(pars[i][idx[i]])
        end
        sols_idx = solutions[lin]
        ph_idx = phys_cls[lin]
        st_idx = stable_cls[lin]
        hp_idx = hopf_cls[lin]
        for b in 1:n_branches
            if !ph_idx[b]
                st_idx[b] = false
                hp_idx[b] = false
                continue
            end
            sol_b = sols_idx[b]
            @inbounds for j in 1:n_vars
                _vals[j] = Float64(real(sol_b[j]))
            end
            _eval_implicit_jacobian!(J_out, ws, jac, _vals)
            st, hp = _classify_eigenvalues(eigvals!(J_out), rel_tol, im_tol)
            st_idx[b] = st
            hp_idx[b] = hp
        end
    end
    return nothing
end

function _classify_stability_chunk!(
    stable_cls::Array{BitVector,D},
    hopf_cls::Array{BitVector,D},
    solutions::Array{Vector{Vector{S}},D},
    phys_cls::Array{BitVector,D},
    spectrum::Spec,
    pars::Vector{Vector{P}},
    n_vars::Int,
    n_pars::Int,
    n_branches::Int,
    rel_tol::Float64,
    im_tol::Float64,
    lo::Int,
    hi::Int,
) where {D,S,P,Spec}
    if spectrum isa FirstOrderSpectrum{_SLPImplicitJacobian} &&
        !spectrum.jacobian.is_complex &&
        P <: Real
        jac = spectrum.jacobian
        if jac.n == 2
            return _classify_stability_2x2_real_chunk!(
                stable_cls,
                hopf_cls,
                solutions,
                phys_cls,
                jac,
                pars,
                n_vars,
                n_pars,
                n_branches,
                rel_tol,
                im_tol,
                lo,
                hi,
            )
        else
            return _classify_stability_real_chunk!(
                stable_cls,
                hopf_cls,
                solutions,
                phys_cls,
                jac,
                pars,
                n_vars,
                n_pars,
                n_branches,
                rel_tol,
                im_tol,
                lo,
                hi,
            )
        end
    end
    cart = CartesianIndices(solutions)
    ws = _spectrum_workspace(spectrum)
    _vals = Vector{ComplexF64}(undef, n_vars + n_pars)
    for lin in lo:hi
        idx = cart[lin]
        @inbounds for i in 1:n_pars
            _vals[n_vars + i] = pars[i][idx[i]]
        end
        sols_idx = solutions[lin]
        ph_idx = phys_cls[lin]
        st_idx = stable_cls[lin]
        hp_idx = hopf_cls[lin]
        for b in 1:n_branches
            if !ph_idx[b]
                st_idx[b] = false
                hp_idx[b] = false
                continue
            end
            sol_b = sols_idx[b]
            @inbounds for j in 1:n_vars
                _vals[j] = real(sol_b[j])
            end
            st, hp = _classify_eigenvalues(
                _eval_spectrum(ws, spectrum, _vals), rel_tol, im_tol
            )
            st_idx[b] = st
            hp_idx[b] = hp
        end
    end
    return nothing
end

function _classify_stability_and_hopf!(
    result::Result{D,S}; rel_tol::Float64=1e-10
) where {D,S}
    spectrum = stability_spectrum(result)
    phys_cls = result.classes["physical"]
    stable_cls = _similar(BitVector, result)
    hopf_cls = _similar(BitVector, result)
    pars = collect(values(result.swept_parameters))
    n_vars = length(get_variables(result))
    n_pars = length(pars)
    n_branches = branch_count(result)
    sols = result.solutions
    im_tol::Float64 = IM_TOL

    _run_chunks!(length(sols)) do lo, hi
        return _classify_stability_chunk!(
            stable_cls,
            hopf_cls,
            sols,
            phys_cls,
            spectrum,
            pars,
            n_vars,
            n_pars,
            n_branches,
            rel_tol,
            im_tol,
            lo,
            hi,
        )
    end
    result.classes["stable"] = stable_cls
    result.classes["Hopf"] = hopf_cls
    return nothing
end

"""
$(TYPEDSIGNATURES)

Classifies solutions in `result` using default classes: "physical", "stable, "Hopf".
"""
function _classify_default!(result)
    classify_solutions!(result, _is_physical_predicate(result), "physical"; physical=false)
    _filter_hb_physical!(result)
    _classify_stability_and_hopf!(result)
    order_branches!(result, ["physical", "stable"]) # shuffle the branches to have relevant ones first
    classify_binaries!(result) # assign binaries to solutions depending on which branches are stable
    return nothing
end
