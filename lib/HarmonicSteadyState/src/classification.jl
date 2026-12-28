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

struct Unmasked end

@inline is_masked_out(::Unmasked, ::Int, ::Int) = false
@inline function is_masked_out(mask::Array{BitVector}, lin::Int, slot::Int)
    return !@inbounds(mask[lin][slot])
end

struct AllSlots end

@inline slot_count(::AllSlots, sols_idx) = length(sols_idx)
@inline slot_count(branches, ::Any) = length(branches)
@inline resolve_slot(::AllSlots, ::PhysicalPointSolutions, k::Int) = k
@inline resolve_slot(::AllSlots, ::Any, k::Int) = k
@inline function resolve_slot(branches, sols_idx::PhysicalPointSolutions, k::Int)
    return branch_slot(sols_idx, branches[k])
end
@inline resolve_slot(branches, ::Any, k::Int) = branches[k]

"""
$(TYPEDSIGNATURES)

Classifies solutions in `res` using the function `func`.
If `physical` is true, only physical solutions are classified.
"""
function classify_solutions(res::Result, func; physical=true)
    f = isa(func, String) ? build_substituted(func, res) : func
    if physical
        if haskey(res.classes, "physical")
            phys = res.classes["physical"]
            if f isa CompiledComparison
                return classify_slp_comparison_physical(res, f, phys)
            end
            f_comp = let fn = f
                soln -> is_physical_solution(soln) && fn(real.(soln))
            end
            vals = transform_solutions(res, f_comp)
            for i in eachindex(vals)
                vals[i] .&= phys[i]
            end
            return vals
        end
        is_phys = physical_solution_predicate(res)
        f_comp_full = let fn = f, ip = is_phys
            soln -> ip(soln) && fn(real.(soln))
        end
        return transform_solutions(res, f_comp_full)
    else
        return transform_solutions(res, f)
    end
end

function classify_physical_function_chunk!(
    out::Array{BitVector,D},
    sols::Array{PhysicalPointSolutions,D},
    f::F,
    pars::Vector{Vector{P}},
    n_vars::Int,
    n_pars::Int,
    phys_mask::M,
    lo::Int,
    hi::Int,
) where {D,F,P,M}
    cart = CartesianIndices(sols)
    vals = Vector{Float64}(undef, n_vars + n_pars)
    for lin in lo:hi
        idx = cart[lin]
        @inbounds for i in 1:n_pars
            vals[n_vars + i] = Float64(real(pars[i][idx[i]]))
        end
        ps = sols[lin]
        out_i = out[lin]
        for s in 1:length(ps)
            if is_masked_out(phys_mask, lin, s)
                out_i[s] = false
                continue
            end
            col = ps[s]
            @inbounds for j in 1:n_vars
                vals[j] = col[j]
            end
            out_i[s] = Bool(f(vals))
        end
    end
    return nothing
end

function classify_physical_solutions!(
    out::Array{BitVector,D},
    sols::Array{PhysicalPointSolutions,D},
    f::F,
    pars::Vector{Vector{P}},
    n_vars::Int,
    n_pars::Int,
    phys_mask::M,
) where {D,F,P,M}
    if f isa CompiledComparison
        run_chunks!(length(sols)) do lo, hi
            if f.is_complex
                transform_slp_chunk!(
                    ComplexF64,
                    out,
                    sols,
                    f,
                    pars,
                    n_vars,
                    n_pars,
                    AllSlots(),
                    true,
                    phys_mask,
                    lo,
                    hi,
                )
            else
                transform_slp_chunk!(
                    Float64,
                    out,
                    sols,
                    f,
                    pars,
                    n_vars,
                    n_pars,
                    AllSlots(),
                    true,
                    phys_mask,
                    lo,
                    hi,
                )
            end
        end
        return out
    end
    run_chunks!(length(sols)) do lo, hi
        ev = real_scalar_evaluator(f)
        return classify_physical_function_chunk!(
            out, sols, ev, pars, n_vars, n_pars, phys_mask, lo, hi
        )
    end
    return out
end

function classify_solutions(
    res::Result{D,Float64,P,F,Sp,Pr,Array{PhysicalPointSolutions,D}}, func; physical=true
) where {D,P,F,Sp,Pr}
    f = isa(func, String) ? build_substituted(func, res) : func
    sols = res.solutions
    pars = collect(values(res.swept_parameters))
    n_vars = length(get_variables(res))
    n_pars = length(pars)
    out = similar_slot_array(BitVector, res)
    if physical && haskey(res.classes, "physical")
        return classify_physical_solutions!(
            out, sols, f, pars, n_vars, n_pars, res.classes["physical"]
        )
    end
    return classify_physical_solutions!(out, sols, f, pars, n_vars, n_pars, Unmasked())
end

"""
$(TYPEDSIGNATURES)

Returns an array of booleans classifying `branch` in the solutions in `res`
according to `class`.
"""
function get_class(res::Result, branch::Int64, class::String)
    return getindex.(res.classes[class], branch)
end

function get_class(
    res::Result{D,Float64,P,F,Sp,Pr,Array{PhysicalPointSolutions,D}},
    branch::Int64,
    class::String,
) where {D,P,F,Sp,Pr}
    cls = res.classes[class]
    sols = res.solutions
    out = Array{Bool,D}(undef, size(sols))
    @inbounds for i in eachindex(sols)
        slot = branch_slot(sols[i], branch)
        out[i] = slot == 0 ? false : cls[i][slot]
    end
    return out
end

"""
$(TYPEDSIGNATURES)

Returns an array of booleans classifying each branch in the solutions in `res`
according to `class`.
"""
function get_class(soln::Result, class::String)
    return [get_class(soln, b, class) for b in 1:branch_count(soln)]
end

"""
$(TYPEDSIGNATURES)

Returns true if the solution `soln` of the Result `res` is physical: real-valued, and for
higher-order Krylov-Bogoliubov equations, not a truncation artifact (its last-order Jacobian
correction is smaller in operator norm than the lower-order Jacobian).
`im_tol` : an absolute threshold to distinguish real/complex numbers.
"""
function is_physical(soln::StateDict, res::Result; im_tol::Float64=res.im_tol)
    is_phys = physical_solution_predicate(res; im_tol)
    if is_phys === is_physical_solution
        var_values = [getindex(soln, v) for v in res.problem.variables]
        return is_physical_solution(var_values; im_tol)
    end
    vals = [getindex(soln, v) for v in free_symbols(res)]
    return is_phys(vals)
end

function is_physical_solution(soln; im_tol::Float64=DEFAULT_IM_TOL)
    return all(x -> !isnan(x) && abs(imag(x)) < im_tol, soln)
end

@noinline Base.@nospecializeinfer function build_last_order_jacobian(
    @nospecialize(eom::HarmonicEquation), @nospecialize(res::Result)
)::CompiledMatrix
    vars = get_variables(eom)
    subs = Dict{Num,Num}(v => remove_brackets(v) for v in vars)
    J = Symbolics.expand_derivatives.(
        substitute_all(get_Jacobian(eom.last_order, vars), subs)
    )
    return compile_matrix(J, free_symbols(res); rules=res.fixed_parameters)
end

function has_last_order(res::Result)::Bool
    eom = source(res)
    return eom isa HarmonicEquation && !isempty(eom.last_order)
end

@noinline Base.@nospecializeinfer function is_asymptotically_valid(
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

function physical_solution_predicate(
    res::Result{D,S}; im_tol::Float64=res.im_tol
) where {D,S}
    if !has_last_order(res)
        return if im_tol == DEFAULT_IM_TOL
            is_physical_solution
        else
            soln -> is_physical_solution(soln; im_tol)
        end
    end
    Dg_N = build_last_order_jacobian(source(res)::HarmonicEquation, res)
    jac = res.jacobian
    return function (soln)
        is_physical_solution(soln; im_tol) || return false
        return is_asymptotically_valid(soln, jac, Dg_N, S)
    end
end

"""
$(TYPEDSIGNATURES)

Returns true if the solution `soln` of the Result `res` is stable.
Stable solutions are real and have all eigenvalues of their stability spectrum
Re(λ) <= 0.
`im_tol` : an absolute threshold to distinguish real/complex numbers.
`rel_tol`: Re(λ) considered <=0 if real.(λ) < rel_tol*abs(λmax)
"""
function is_stable(soln::StateDict, res::Result; im_tol::Float64=res.im_tol, kwargs...)
    return is_stable_solution(
        collect(values(soln)), stability_spectrum(res); im_tol, kwargs...
    )
end

"""
$(TYPEDSIGNATURES)

Returns true if the solution `soln` is stable, with `spectrum` its stability spectrum.
"""
function is_stable_solution(soln, spectrum; rel_tol=1e-10, im_tol::Float64=DEFAULT_IM_TOL)
    is_physical_solution(soln; im_tol) || return false
    return first(classify_eigenvalues(spectrum(soln), Float64(rel_tol), im_tol))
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

function filter_result!(
    res::Result{D,Float64,P,F,Sp,Pr,Array{PhysicalPointSolutions,D}}, class::String
) where {D,P,F,Sp,Pr}
    cls = res.classes[class]
    # Keep every branch ID that satisfies `class` at least once across the sweep (matching AllSolutions).
    keep_branches = Set{Int}()
    @inbounds for i in eachindex(res.solutions)
        ps = res.solutions[i]
        ci = cls[i]
        for s in 1:length(ps)
            ci[s] && push!(keep_branches, branch_id_at_slot(ps, s))
        end
    end
    new_sols = similar(res.solutions)
    keep_masks = Array{BitVector,D}(undef, size(res.solutions))
    @inbounds for i in eachindex(res.solutions)
        ps = res.solutions[i]
        n = length(ps)
        km = BitVector(undef, n)
        for s in 1:n
            km[s] = branch_id_at_slot(ps, s) in keep_branches
        end
        keep_masks[i] = km
        keep = findall(km)
        new_data = ps.data[:, keep]
        new_bids = if isempty(ps.branch_ids) && length(keep) == n
            Int[]
        else
            Int[branch_id_at_slot(ps, s) for s in keep]
        end
        new_orbits = isempty(ps.orbit_sizes) ? Int[] : ps.orbit_sizes[keep]
        new_sols[i] = PhysicalPointSolutions(new_data, new_bids, new_orbits)
    end
    res.solutions = new_sols
    for c in keys(res.classes)
        old_c = res.classes[c]
        res.classes[c] = [old_c[i][keep_masks[i]] for i in CartesianIndices(old_c)]
    end
    return nothing
end

@inline function classify_eigenvalues(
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

@inline function classify_real_jacobian_point!(
    J_out::Matrix{Float64},
    ws::CompiledImplicitJacobianWorkspace{Float64},
    jac::CompiledImplicitJacobian,
    vals::Vector{Float64},
    rel_tol::Float64,
    im_tol::Float64,
    ::Val{IS2X2},
)::Tuple{Bool,Bool} where {IS2X2}
    evaluate_implicit_jacobian!(J_out, ws, jac, vals)
    if IS2X2
        @inbounds λ1, λ2 = eigenvalues_2x2_real(
            J_out[1, 1], J_out[1, 2], J_out[2, 1], J_out[2, 2]
        )
        thresh = rel_tol * max(abs(λ1), abs(λ2))
        r1, r2 = real(λ1), real(λ2)
        return (
            (r1 < thresh) & (r2 < thresh),
            (r1 >= thresh) & (r2 >= thresh) & (abs(conj(λ1) - λ2) < im_tol),
        )
    end
    return classify_eigenvalues(eigvals!(J_out), rel_tol, im_tol)
end

function classify_stability_real_chunk!(
    stable_cls::Array{BitVector,D},
    hopf_cls::Array{BitVector,D},
    solutions::Store,
    phys_cls::Array{BitVector,D},
    jac::CompiledImplicitJacobian,
    pars::Vector{Vector{P}},
    n_vars::Int,
    n_pars::Int,
    rel_tol::Float64,
    im_tol::Float64,
    lo::Int,
    hi::Int,
    is2x2::Val{IS2X2},
) where {D,Store<:AbstractArray,P<:Real,IS2X2}
    cart = CartesianIndices(solutions)
    ws = CompiledImplicitJacobianWorkspace(Float64, jac)
    vals = Vector{Float64}(undef, n_vars + n_pars)
    J_out = ws.J0
    for lin in lo:hi
        idx = cart[lin]
        @inbounds for i in 1:n_pars
            vals[n_vars + i] = Float64(pars[i][idx[i]])
        end
        sols_idx = solutions[lin]
        ph_idx = phys_cls[lin]
        st_idx = stable_cls[lin]
        hp_idx = hopf_cls[lin]
        for b in 1:length(sols_idx)
            if !ph_idx[b]
                st_idx[b] = false
                hp_idx[b] = false
                continue
            end
            sol_b = sols_idx[b]
            @inbounds for j in 1:n_vars
                vals[j] = Float64(real(sol_b[j]))
            end
            st, hp = classify_real_jacobian_point!(
                J_out, ws, jac, vals, rel_tol, im_tol, is2x2
            )
            st_idx[b] = st
            hp_idx[b] = hp
        end
    end
    return nothing
end

function classify_stability_chunk!(
    stable_cls::Array{BitVector,D},
    hopf_cls::Array{BitVector,D},
    solutions::Store,
    phys_cls::Array{BitVector,D},
    spectrum::Spec,
    pars::Vector{Vector{P}},
    n_vars::Int,
    n_pars::Int,
    rel_tol::Float64,
    im_tol::Float64,
    lo::Int,
    hi::Int,
) where {D,Store<:AbstractArray,P,Spec}
    if spectrum isa FirstOrderSpectrum{CompiledImplicitJacobian} &&
        !spectrum.jacobian.is_complex &&
        P <: Real
        jac = spectrum.jacobian
        return classify_stability_real_chunk!(
            stable_cls,
            hopf_cls,
            solutions,
            phys_cls,
            jac,
            pars,
            n_vars,
            n_pars,
            rel_tol,
            im_tol,
            lo,
            hi,
            jac.n == 2 ? Val(true) : Val(false),
        )
    end
    cart = CartesianIndices(solutions)
    ws = spectrum_workspace(spectrum)
    vals = Vector{ComplexF64}(undef, n_vars + n_pars)
    for lin in lo:hi
        idx = cart[lin]
        @inbounds for i in 1:n_pars
            vals[n_vars + i] = pars[i][idx[i]]
        end
        sols_idx = solutions[lin]
        ph_idx = phys_cls[lin]
        st_idx = stable_cls[lin]
        hp_idx = hopf_cls[lin]
        for b in 1:length(sols_idx)
            if !ph_idx[b]
                st_idx[b] = false
                hp_idx[b] = false
                continue
            end
            sol_b = sols_idx[b]
            @inbounds for j in 1:n_vars
                vals[j] = real(sol_b[j])
            end
            st, hp = classify_eigenvalues(
                evaluate_spectrum(ws, spectrum, vals), rel_tol, im_tol
            )
            st_idx[b] = st
            hp_idx[b] = hp
        end
    end
    return nothing
end

function classify_stability_2d_parallel!(
    stable_cls::Array{BitVector,D},
    hopf_cls::Array{BitVector,D},
    solutions::Store,
    phys_cls::Array{BitVector,D},
    spectrum::Spec,
    pars::Vector{Vector{P}},
    n_vars::Int,
    n_pars::Int,
    rel_tol::Float64,
    im_tol::Float64,
) where {D,Store<:AbstractArray,P,Spec}
    items = Tuple{Int,Int}[]
    for lin in eachindex(solutions)
        ph = phys_cls[lin]
        fill!(stable_cls[lin], false)
        fill!(hopf_cls[lin], false)
        for b in 1:length(ph)
            ph[b] && push!(items, (lin, b))
        end
    end
    n_items = length(items)
    n_items == 0 && return nothing
    st_out = Vector{Bool}(undef, n_items)
    hp_out = Vector{Bool}(undef, n_items)
    cart = CartesianIndices(solutions)
    use_real_jac =
        spectrum isa FirstOrderSpectrum{CompiledImplicitJacobian} &&
        !spectrum.jacobian.is_complex &&
        P <: Real
    run_chunks!(n_items; single_thread_blas=true) do lo, hi
        if use_real_jac
            jac = spectrum.jacobian
            ws = CompiledImplicitJacobianWorkspace(Float64, jac)
            vals = Vector{Float64}(undef, n_vars + n_pars)
            is2 = jac.n == 2 ? Val(true) : Val(false)
            for k in lo:hi
                lin, b = items[k]
                idx = cart[lin]
                @inbounds for i in 1:n_pars
                    vals[n_vars + i] = Float64(pars[i][idx[i]])
                end
                sol_b = solutions[lin][b]
                @inbounds for j in 1:n_vars
                    vals[j] = Float64(real(sol_b[j]))
                end
                st_out[k], hp_out[k] = classify_real_jacobian_point!(
                    ws.J0, ws, jac, vals, rel_tol, im_tol, is2
                )
            end
        else
            ws = spectrum_workspace(spectrum)
            vals = Vector{ComplexF64}(undef, n_vars + n_pars)
            for k in lo:hi
                lin, b = items[k]
                idx = cart[lin]
                @inbounds for i in 1:n_pars
                    vals[n_vars + i] = pars[i][idx[i]]
                end
                sol_b = solutions[lin][b]
                @inbounds for j in 1:n_vars
                    vals[j] = real(sol_b[j])
                end
                st_out[k], hp_out[k] = classify_eigenvalues(
                    evaluate_spectrum(ws, spectrum, vals), rel_tol, im_tol
                )
            end
        end
    end
    @inbounds for k in 1:n_items
        lin, b = items[k]
        stable_cls[lin][b] = st_out[k]
        hopf_cls[lin][b] = hp_out[k]
    end
    return nothing
end

function classify_stability_and_hopf!(
    result::Result{D,S}; rel_tol::Float64=1e-10, im_tol::Float64=result.im_tol
) where {D,S}
    spectrum = stability_spectrum(result)
    phys_cls = result.classes["physical"]
    stable_cls = similar_slot_array(BitVector, result)
    hopf_cls = similar_slot_array(BitVector, result)
    pars = collect(values(result.swept_parameters))
    n_vars = length(get_variables(result))
    n_pars = length(pars)
    sols = result.solutions

    if length(sols) < Threads.nthreads() && Threads.nthreads() > 1
        classify_stability_2d_parallel!(
            stable_cls,
            hopf_cls,
            sols,
            phys_cls,
            spectrum,
            pars,
            n_vars,
            n_pars,
            rel_tol,
            im_tol,
        )
    else
        run_chunks!(length(sols)) do lo, hi
            return classify_stability_chunk!(
                stable_cls,
                hopf_cls,
                sols,
                phys_cls,
                spectrum,
                pars,
                n_vars,
                n_pars,
                rel_tol,
                im_tol,
                lo,
                hi,
            )
        end
    end
    result.classes["stable"] = stable_cls
    result.classes["Hopf"] = hopf_cls
    return nothing
end

"""
$(TYPEDSIGNATURES)

Classify solutions in `result` according to `method` ([`DefaultClassification`](@ref) or
[`NoClassification`](@ref)).
"""
classify_solutions!(::Result, ::NoClassification) = nothing
function classify_solutions!(
    result::Result, method::DefaultClassification=DefaultClassification()
)
    im_tol = method.im_tol
    result.im_tol = im_tol
    is_phys_store = result.solutions isa Array{PhysicalPointSolutions}
    if is_phys_store && !has_last_order(result)
        result.classes["physical"] = [trues(length(ps)) for ps in result.solutions]
    else
        classify_solutions!(
            result, physical_solution_predicate(result; im_tol), "physical"; physical=false
        )
    end
    filter_harmonic_balance_physical!(result)
    classify_stability_and_hopf!(result; im_tol)
    is_phys_store || order_branches!(result, ["physical", "stable"])
    classify_binaries!(result)
    return nothing
end
