function _wirtinger_transform(
    ::HomotopyContinuationProblem, ::QuadratureCoordinates
)::WirtingerTransform
    return WirtingerTransform(Tuple{Int,Int}[])
end

function _wirtinger_transform(
    problem::HomotopyContinuationProblem, ::AbstractCoordinates
)::WirtingerTransform
    eom = source(problem)
    eom isa HarmonicEquation || return WirtingerTransform(Tuple{Int,Int}[])
    hvars = eom.variables
    length(hvars) == HC.nvariables(problem.system) ||
        return WirtingerTransform(Tuple{Int,Int}[])
    pairs = Tuple{Int,Int}[]
    for (i, hv) in enumerate(hvars)
        partner_kind = if hv.kind == CosineQuadrature
            SineQuadrature
        elseif hv.kind == RealPart
            ImaginaryPart
        else
            continue
        end
        j = findfirst(
            hv2 ->
                hv2.kind == partner_kind &&
                isequal(hv2.natural_variable, hv.natural_variable) &&
                isequal(hv2.ω, hv.ω),
            hvars,
        )
        isnothing(j) || push!(pairs, (i, j))
    end
    return WirtingerTransform(pairs)
end

function _total_monomials(
    exprs::AbstractVector{HC.Expression}, vars::Vector{HC.Expression}
)::Int
    total = 0
    for f in exprs
        total += length(HC.coefficients(f, vars))
    end
    return total
end

_accept_wirtinger(::WirtingerCoordinates, _, _, _, _) = true
function _accept_wirtinger(::AutoCoordinates, exprs_zw, vars_zw, exprs_uv, vars_uv)
    return _total_monomials(exprs_zw, vars_zw) <= _total_monomials(exprs_uv, vars_uv)
end
_accept_wirtinger(::QuadratureCoordinates, _, _, _, _) = false

function _apply_wirtinger(
    fixed_sys::HC.System, wt::WirtingerTransform, coords::AbstractCoordinates
)::Tuple{HC.System,Bool}
    isempty(wt.pairs) && return fixed_sys, false
    vars_uv = collect(HC.variables(fixed_sys))
    exprs_uv = HC.expressions(fixed_sys)
    length(exprs_uv) == length(vars_uv) || return fixed_sys, false

    vars_zw = copy(vars_uv)
    subs_dict = Dict{HC.Expression,HC.Expression}()
    sizehint!(subs_dict, 2 * length(wt.pairs))
    paired = falses(length(vars_uv))
    for (k, (i, j)) in enumerate(wt.pairs)
        zk = HC.variable(Symbol(:__hss_z_, k))
        wk = HC.variable(Symbol(:__hss_w_, k))
        vars_zw[i] = zk
        vars_zw[j] = wk
        subs_dict[vars_uv[i]] = (zk + wk) / 2
        subs_dict[vars_uv[j]] = (zk - wk) / (2im)
        paired[i] = true
        paired[j] = true
    end

    subbed = HC.subs(exprs_uv, subs_dict)
    exprs_zw = Vector{HC.Expression}(undef, length(subbed))
    for (i, j) in wt.pairs
        ei, ej = subbed[i], subbed[j]
        exprs_zw[i] = HC.expand(ei + im * ej)
        exprs_zw[j] = HC.expand(ei - im * ej)
    end
    for k in eachindex(subbed)
        paired[k] || (exprs_zw[k] = HC.expand(subbed[k]))
    end

    if !_accept_wirtinger(coords, exprs_zw, vars_zw, exprs_uv, vars_uv)
        return fixed_sys, false
    end
    return HC.System(exprs_zw; variables=vars_zw), true
end

function _from_wirtinger!(
    sols::Vector{Vector{ComplexF64}}, wt::WirtingerTransform
)::Vector{Vector{ComplexF64}}
    for s in sols
        @inbounds for (i, j) in wt.pairs
            zk, wk = s[i], s[j]
            s[i] = (zk + wk) / 2
            s[j] = (zk - wk) / (2im)
        end
    end
    return sols
end

function _polish_solutions!(
    sols::Vector{Vector{ComplexF64}}, cache::HC.NewtonCache, p::AbstractVector{<:Number}
)::Vector{Vector{ComplexF64}}
    for s in sols
        nr = HC.newton(cache, s, p; atol=1e-14, rtol=1e-14, max_iters=5)
        if HC.is_success(nr)
            sol = HC.solution(nr)
            all(isfinite, sol) && copyto!(s, sol)
        end
    end
    return sols
end
