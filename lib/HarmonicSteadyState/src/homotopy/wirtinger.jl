struct WirtingerCache
    transform::WirtingerTransform
    system_zw::HC.System
    used_wirtinger::Bool
    u1_charges::Vector{Vector{Rational{Int}}}
end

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
    pars = collect(HC.parameters(fixed_sys))
    sys_zw = if isempty(pars)
        HC.System(exprs_zw; variables=vars_zw)
    else
        HC.System(exprs_zw; variables=vars_zw, parameters=pars)
    end
    return sys_zw, true
end

"""
Compute the exact rational nullspace of an integer matrix `A` (size `m x n`) via
exact `Rational{Int}` Gauss-Jordan elimination (zero external dependencies).
"""
function _rational_nullspace(A::Matrix{Int})::Vector{Vector{Rational{Int}}}
    m, n = size(A)
    n == 0 && return Vector{Rational{Int}}[]
    M = Rational{BigInt}[Rational{BigInt}(A[i, j]) for i in 1:m, j in 1:n]
    pivot_cols = Int[]
    row = 1
    for col in 1:n
        row > m && break
        piv = 0
        for r in row:m
            if !iszero(M[r, col])
                piv = r
                break
            end
        end
        piv == 0 && continue
        if piv != row
            for c in col:n
                M[row, c], M[piv, c] = M[piv, c], M[row, c]
            end
        end
        inv_p = inv(M[row, col])
        for c in col:n
            M[row, c] *= inv_p
        end
        for r in 1:m
            r == row && continue
            f = M[r, col]
            iszero(f) && continue
            for c in col:n
                M[r, c] -= f * M[row, c]
            end
        end
        push!(pivot_cols, col)
        row += 1
    end
    is_piv = falses(n)
    for c in pivot_cols
        is_piv[c] = true
    end
    basis = Vector{Rational{Int}}[]
    for free_c in 1:n
        is_piv[free_c] && continue
        v_big = zeros(Rational{BigInt}, n)
        v_big[free_c] = Rational{BigInt}(1)
        for (r, pc) in enumerate(pivot_cols)
            v_big[pc] = -M[r, free_c]
        end
        # Clear denominator and divide out common gcd so primitive charge vectors fit in Rational{Int}
        den = one(BigInt)
        for x in v_big
            den = lcm(den, denominator(x))
        end
        nums = BigInt[numerator(x * den) for x in v_big]
        g = reduce(gcd, nums; init=zero(BigInt))
        if g > 1
            for i in eachindex(nums)
                nums[i] = div(nums[i], g)
            end
        end
        v = Rational{Int}[Rational{Int}(n, 1) for n in nums]
        push!(basis, v)
    end
    return basis
end

"""
Generalized U(1) charge nullspace check in partial Wirtinger coordinates.
Checks for ANY nonzero rational vector `q` with `q[w_k] = -q[z_k]` on Wirtinger pairs
and `q[s] = 0` on unpaired real scalars such that every equation is homogeneous under
`z_k -> exp(i * q_k * θ) z_k`, `w_k -> exp(-i * q_k * θ) w_k`.
Catches single-harmonic `(1,)`, multi-harmonic `[1ω, 3ω]` `(1, 3)`, and partial
autonomous subsystems `(1, 0)`.
"""
function _detect_u1_charges(
    sys_zw::HC.System, wt::WirtingerTransform
)::Vector{Vector{Rational{Int}}}
    npairs = length(wt.pairs)
    npairs == 0 && return Vector{Rational{Int}}[]
    vars = collect(HC.variables(sys_zw))
    exprs = HC.expressions(sys_zw)
    supports, _ = SLP.support_coefficients(exprs, vars)
    rows = Vector{Int}[]
    for exps in supports
        size(exps, 2) <= 1 && continue
        # Reference effective pair charges for monomial 1
        ref = Vector{Int}(undef, npairs)
        @inbounds for (k, (idx_z, iw)) in enumerate(wt.pairs)
            ref[k] = Int(exps[idx_z, 1]) - Int(exps[iw, 1])
        end
        for col in 2:size(exps, 2)
            diff_row = Vector{Int}(undef, npairs)
            nz = false
            @inbounds for (k, (idx_z, iw)) in enumerate(wt.pairs)
                d = (Int(exps[idx_z, col]) - Int(exps[iw, col])) - ref[k]
                diff_row[k] = d
                nz |= (d != 0)
            end
            nz && push!(rows, diff_row)
        end
    end
    isempty(rows) &&
        return [Rational{Int}[i == k ? 1 // 1 : 0 // 1 for i in 1:npairs] for k in 1:npairs]
    A = Matrix{Int}(undef, length(rows), npairs)
    @inbounds for (r, rv) in enumerate(rows), c in 1:npairs
        A[r, c] = rv[c]
    end
    return _rational_nullspace(A)
end

function _build_wirtinger_cache(
    problem::HomotopyContinuationProblem,
    coords::AbstractCoordinates,
    p_sample::AbstractVector{<:Number},
)::WirtingerCache
    wt = _wirtinger_transform(problem, coords)
    # Always fix parameters first so downstream analyzers see numeric coefficients
    # even when there are no Wirtinger quadrature pairs (e.g., gauge-fixed limit cycles).
    fixed_uv = HC.fix_parameters(problem.system, p_sample)
    if isempty(wt.pairs)
        return WirtingerCache(wt, fixed_uv, false, Vector{Rational{Int}}[])
    end
    fixed_zw, used = _apply_wirtinger(fixed_uv, wt, coords)
    charges = used ? _detect_u1_charges(fixed_zw, wt) : Vector{Rational{Int}}[]
    return WirtingerCache(wt, fixed_zw, used, charges)
end

function _from_wirtinger_point!(s::AbstractVector{ComplexF64}, wt::WirtingerTransform)
    @inbounds for (i, j) in wt.pairs
        zk, wk = s[i], s[j]
        s[i] = (zk + wk) / 2
        s[j] = (zk - wk) / (2im)
    end
    return s
end

function _from_wirtinger!(
    sols::Vector{Vector{ComplexF64}}, wt::WirtingerTransform
)::Vector{Vector{ComplexF64}}
    for s in sols
        _from_wirtinger_point!(s, wt)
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
