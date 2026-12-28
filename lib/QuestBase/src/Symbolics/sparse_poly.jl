# --------------------------------------------------------------------------
# Sparse multivariate polynomials over Z[x_1, ..., x_m] in descending deglex
# --------------------------------------------------------------------------

"""
A sparse multivariate polynomial over `Z[x_1, ..., x_m]` with terms stored in strictly
descending degree-lexicographic (`deglex`) order.

Exponents are packed column-major into a flat `Vector{UInt16}` of length `nvars * nterms`
paired with total degrees `degs` and nonzero integer coefficients `coeffs`.
"""
struct SparsePoly{C<:Integer}
    nvars::Int
    exps::Vector{UInt16}
    degs::Vector{UInt32}
    coeffs::Vector{C}
end

Base.length(p::SparsePoly) = length(p.coeffs)
Base.iszero(p::SparsePoly) = isempty(p.coeffs)
leading_coefficient(p::SparsePoly) = p.coeffs[1]
function is_poly_one(p::SparsePoly)
    return length(p.coeffs) == 1 && iszero(p.degs[1]) && isone(p.coeffs[1])
end

const _EMPTY_EXPS = UInt16[]
const _EMPTY_DEGS = UInt32[]
const _EMPTY_INT128 = Int128[]
const _EMPTY_BIGINT = BigInt[]

@inline _empty_coeffs(::Type{Int128}) = _EMPTY_INT128
@inline _empty_coeffs(::Type{BigInt}) = _EMPTY_BIGINT
@inline _empty_coeffs(::Type{C}) where {C<:Integer} = C[]

function poly_zero(::Type{C}, nvars::Int) where {C<:Integer}
    return SparsePoly{C}(nvars, _EMPTY_EXPS, _EMPTY_DEGS, _empty_coeffs(C))
end

"Reusable scratch buffers for `poly_mul` and `poly_divexact` across a Bareiss solve."
mutable struct PolyWorkspace{C<:Integer}
    slots::Vector{Int32}
    hashes::Vector{UInt32}
    acc_exps::Vector{UInt16}
    acc_degs::Vector{UInt32}
    acc_coeffs::Vector{C}
    tmp::Vector{UInt16}
    order::Vector{Int}
    e_q::Vector{UInt16}
    buf_exps_a::Vector{UInt16}
    buf_degs_a::Vector{UInt32}
    buf_coeffs_a::Vector{C}
    buf_exps_b::Vector{UInt16}
    buf_degs_b::Vector{UInt32}
    buf_coeffs_b::Vector{C}
end

function PolyWorkspace{C}(nvars::Int) where {C<:Integer}
    return PolyWorkspace{C}(
        Int32[],
        UInt32[],
        UInt16[],
        UInt32[],
        C[],
        Vector{UInt16}(undef, nvars),
        Int[],
        UInt16[],
        UInt16[],
        UInt32[],
        C[],
        UInt16[],
        UInt32[],
        C[],
    )
end

function poly_const(::Type{C}, nvars::Int, c::C) where {C<:Integer}
    iszero(c) && return poly_zero(C, nvars)
    return SparsePoly{C}(nvars, zeros(UInt16, nvars), UInt32[0], C[c])
end

function poly_var(::Type{C}, nvars::Int, idx::Int) where {C<:Integer}
    exps = zeros(UInt16, nvars)
    exps[idx] = 0x0001
    return SparsePoly{C}(nvars, exps, UInt32[1], C[one(C)])
end

@inline _iadd(a::Int128, b::Int128) = Base.checked_add(a, b)
@inline _isub(a::Int128, b::Int128) = Base.checked_sub(a, b)
@inline _imul(a::Int128, b::Int128) = Base.checked_mul(a, b)
@inline _ineg(a::Int128) = Base.checked_neg(a)
@inline _iadd(a::BigInt, b::BigInt) = a + b
@inline _isub(a::BigInt, b::BigInt) = a - b
@inline _imul(a::BigInt, b::BigInt) = a * b
@inline _ineg(a::BigInt) = -a

function _ilcm(a::C, b::C) where {C<:Integer}
    (iszero(a) || iszero(b)) && return zero(C)
    g = gcd(a, b)
    return abs(_imul(div(a, g), b))
end

function _ipow(base::C, k::Int) where {C<:Integer}
    k == 0 && return one(C)
    k == 1 && return base
    res = one(C)
    b = base
    e = k
    while e > 0
        isodd(e) && (res = _imul(res, b))
        e >>= 1
        e > 0 && (b = _imul(b, b))
    end
    return res
end

@inline function _cmp_monomial(
    e1::Vector{UInt16},
    off1::Int,
    d1::UInt32,
    e2::Vector{UInt16},
    off2::Int,
    d2::UInt32,
    m::Int,
)
    d1 != d2 && return d1 > d2 ? 1 : -1
    @inbounds for k in 1:m
        v1 = e1[off1 + k]
        v2 = e2[off2 + k]
        v1 != v2 && return v1 > v2 ? 1 : -1
    end
    return 0
end

@inline function _eq_monomial(
    e1::Vector{UInt16}, off1::Int, e2::Vector{UInt16}, off2::Int, m::Int
)
    @inbounds for k in 1:m
        e1[off1 + k] == e2[off2 + k] || return false
    end
    return true
end

function poly_neg(p::SparsePoly{C}) where {C<:Integer}
    iszero(p) && return p
    cs = Vector{C}(undef, length(p.coeffs))
    @inbounds for i in eachindex(cs, p.coeffs)
        cs[i] = _ineg(p.coeffs[i])
    end
    return SparsePoly{C}(p.nvars, p.exps, p.degs, cs)
end

function poly_scale(p::SparsePoly{C}, s::C) where {C<:Integer}
    iszero(s) && return poly_zero(C, p.nvars)
    isone(s) && return p
    iszero(p) && return p
    cs = Vector{C}(undef, length(p.coeffs))
    @inbounds for i in eachindex(cs, p.coeffs)
        cs[i] = _imul(p.coeffs[i], s)
    end
    return SparsePoly{C}(p.nvars, p.exps, p.degs, cs)
end

function poly_div_scalar(p::SparsePoly{C}, s::C) where {C<:Integer}
    isone(s) && return p
    iszero(p) && return p
    cs = Vector{C}(undef, length(p.coeffs))
    @inbounds for i in eachindex(cs, p.coeffs)
        cs[i] = div(p.coeffs[i], s)
    end
    return SparsePoly{C}(p.nvars, p.exps, p.degs, cs)
end

function poly_content(p::SparsePoly{C}) where {C<:Integer}
    g = zero(C)
    @inbounds for c in p.coeffs
        g = gcd(g, c)
        isone(g) && return g
    end
    return abs(g)
end

function _poly_merge(a::SparsePoly{C}, b::SparsePoly{C}, subtract::Bool) where {C<:Integer}
    iszero(b) && return a
    if iszero(a)
        return subtract ? poly_neg(b) : b
    end
    m = a.nvars
    la, lb = length(a), length(b)
    cap = la + lb
    exps = Vector{UInt16}(undef, m * cap)
    degs = Vector{UInt32}(undef, cap)
    coeffs = Vector{C}(undef, cap)
    ia, ib, out = 1, 1, 0
    @inbounds while ia <= la && ib <= lb
        offa = (ia - 1) * m
        offb = (ib - 1) * m
        cmp = _cmp_monomial(a.exps, offa, a.degs[ia], b.exps, offb, b.degs[ib], m)
        if cmp > 0
            out += 1
            offo = (out - 1) * m
            for k in 1:m
                exps[offo + k] = a.exps[offa + k]
            end
            degs[out] = a.degs[ia]
            coeffs[out] = a.coeffs[ia]
            ia += 1
        elseif cmp < 0
            out += 1
            offo = (out - 1) * m
            for k in 1:m
                exps[offo + k] = b.exps[offb + k]
            end
            degs[out] = b.degs[ib]
            coeffs[out] = subtract ? _ineg(b.coeffs[ib]) : b.coeffs[ib]
            ib += 1
        else
            c = if subtract
                _isub(a.coeffs[ia], b.coeffs[ib])
            else
                _iadd(a.coeffs[ia], b.coeffs[ib])
            end
            if !iszero(c)
                out += 1
                offo = (out - 1) * m
                for k in 1:m
                    exps[offo + k] = a.exps[offa + k]
                end
                degs[out] = a.degs[ia]
                coeffs[out] = c
            end
            ia += 1
            ib += 1
        end
    end
    @inbounds while ia <= la
        out += 1
        offa = (ia - 1) * m
        offo = (out - 1) * m
        for k in 1:m
            exps[offo + k] = a.exps[offa + k]
        end
        degs[out] = a.degs[ia]
        coeffs[out] = a.coeffs[ia]
        ia += 1
    end
    @inbounds while ib <= lb
        out += 1
        offb = (ib - 1) * m
        offo = (out - 1) * m
        for k in 1:m
            exps[offo + k] = b.exps[offb + k]
        end
        degs[out] = b.degs[ib]
        coeffs[out] = subtract ? _ineg(b.coeffs[ib]) : b.coeffs[ib]
        ib += 1
    end
    resize!(exps, m * out)
    resize!(degs, out)
    resize!(coeffs, out)
    return SparsePoly{C}(m, exps, degs, coeffs)
end

poly_add(a::SparsePoly{C}, b::SparsePoly{C}) where {C<:Integer} = _poly_merge(a, b, false)
poly_sub(a::SparsePoly{C}, b::SparsePoly{C}) where {C<:Integer} = _poly_merge(a, b, true)

function _poly_mul_monomial(a::SparsePoly{C}, b::SparsePoly{C}, ib::Int) where {C<:Integer}
    m = a.nvars
    la = length(a)
    cb = b.coeffs[ib]
    db = b.degs[ib]
    offb = (ib - 1) * m
    exps = Vector{UInt16}(undef, m * la)
    degs = Vector{UInt32}(undef, la)
    coeffs = Vector{C}(undef, la)
    @inbounds for ia in 1:la
        offa = (ia - 1) * m
        for k in 1:m
            exps[offa + k] = a.exps[offa + k] + b.exps[offb + k]
        end
        degs[ia] = a.degs[ia] + db
        coeffs[ia] = _imul(a.coeffs[ia], cb)
    end
    return SparsePoly{C}(m, exps, degs, coeffs)
end

function poly_mul(
    a::SparsePoly{C}, b::SparsePoly{C}, ws::PolyWorkspace{C}=PolyWorkspace{C}(a.nvars)
) where {C<:Integer}
    (iszero(a) || iszero(b)) && return poly_zero(C, a.nvars)
    la, lb = length(a), length(b)
    lb == 1 && return _poly_mul_monomial(a, b, 1)
    la == 1 && return _poly_mul_monomial(b, a, 1)

    m = a.nvars
    acc_exps = empty!(ws.acc_exps)
    acc_degs = empty!(ws.acc_degs)
    acc_coeffs = empty!(ws.acc_coeffs)
    tmp = ws.tmp
    length(tmp) < m && resize!(tmp, m)
    n_unique = 0

    if la * lb <= 8
        @inbounds for ia in 1:la
            ca = a.coeffs[ia]
            da = a.degs[ia]
            offa = (ia - 1) * m
            for ib in 1:lb
                c_prod = _imul(ca, b.coeffs[ib])
                d_prod = da + b.degs[ib]
                offb = (ib - 1) * m
                for k in 1:m
                    tmp[k] = a.exps[offa + k] + b.exps[offb + k]
                end
                found = 0
                for idx in 1:n_unique
                    if acc_degs[idx] == d_prod &&
                        _eq_monomial(acc_exps, (idx - 1) * m, tmp, 0, m)
                        found = idx
                        break
                    end
                end
                if found == 0
                    n_unique += 1
                    for k in 1:m
                        push!(acc_exps, tmp[k])
                    end
                    push!(acc_degs, d_prod)
                    push!(acc_coeffs, c_prod)
                else
                    acc_coeffs[found] = _iadd(acc_coeffs[found], c_prod)
                end
            end
        end
    else
        # Open-addressed hash accumulator keyed by monomial exponents, reusing `ws` buffers.
        init_est = min(la * lb, max(16, 4 * (la + lb)))
        cap = nextpow(2, max(16, 2 * init_est))
        slots = ws.slots
        hashes = ws.hashes
        if length(slots) < cap
            resize!(slots, cap)
            resize!(hashes, cap)
        end
        @inbounds for s in 1:cap
            slots[s] = Int32(0)
        end
        mask = UInt32(cap - 1)

        @inbounds for ia in 1:la
            ca = a.coeffs[ia]
            da = a.degs[ia]
            offa = (ia - 1) * m
            for ib in 1:lb
                c_prod = _imul(ca, b.coeffs[ib])
                d_prod = da + b.degs[ib]
                offb = (ib - 1) * m
                h = 0x811c9dc5
                for k in 1:m
                    ek = a.exps[offa + k] + b.exps[offb + k]
                    tmp[k] = ek
                    h = xor(h, UInt32(ek)) * 0x01000193
                end

                pos = Int(h & mask) + 1
                while true
                    idx = Int(slots[pos])
                    if idx == 0
                        # Insert new monomial
                        n_unique += 1
                        for k in 1:m
                            push!(acc_exps, tmp[k])
                        end
                        push!(acc_degs, d_prod)
                        push!(acc_coeffs, c_prod)
                        slots[pos] = Int32(n_unique)
                        hashes[pos] = h
                        if 2 * n_unique >= cap
                            # Rehash
                            old_cap = cap
                            cap *= 2
                            mask = UInt32(cap - 1)
                            new_slots = zeros(Int32, cap)
                            new_hashes = Vector{UInt32}(undef, cap)
                            for s in 1:old_cap
                                old_idx = slots[s]
                                old_idx == Int32(0) && continue
                                oh = hashes[s]
                                np = Int(oh & mask) + 1
                                while new_slots[np] != Int32(0)
                                    np = (np & (cap - 1)) + 1
                                end
                                new_slots[np] = old_idx
                                new_hashes[np] = oh
                            end
                            slots = new_slots
                            hashes = new_hashes
                            ws.slots = slots
                            ws.hashes = hashes
                        end
                        break
                    elseif hashes[pos] == h &&
                        acc_degs[idx] == d_prod &&
                        _eq_monomial(acc_exps, (idx - 1) * m, tmp, 0, m)
                        acc_coeffs[idx] = _iadd(acc_coeffs[idx], c_prod)
                        break
                    end
                    pos = (pos & (cap - 1)) + 1
                end
            end
        end
    end

    # Collect nonzero terms and sort in descending deglex order
    order = empty!(ws.order)
    @inbounds for idx in 1:n_unique
        iszero(acc_coeffs[idx]) || push!(order, idx)
    end
    isempty(order) && return poly_zero(C, m)

    sort!(
        order;
        lt=(i, j) ->
            _cmp_monomial(
                acc_exps, (i - 1) * m, acc_degs[i], acc_exps, (j - 1) * m, acc_degs[j], m
            ) > 0,
    )

    nout = length(order)
    out_exps = Vector{UInt16}(undef, m * nout)
    out_degs = Vector{UInt32}(undef, nout)
    out_coeffs = Vector{C}(undef, nout)
    @inbounds for (oi, idx) in enumerate(order)
        off_src = (idx - 1) * m
        off_dst = (oi - 1) * m
        for k in 1:m
            out_exps[off_dst + k] = acc_exps[off_src + k]
        end
        out_degs[oi] = acc_degs[idx]
        out_coeffs[oi] = acc_coeffs[idx]
    end
    return SparsePoly{C}(m, out_exps, out_degs, out_coeffs)
end

function poly_pow(
    p::SparsePoly{C}, k::Int, ws::PolyWorkspace{C}=PolyWorkspace{C}(p.nvars)
) where {C<:Integer}
    k == 0 && return poly_const(C, p.nvars, one(C))
    k == 1 && return p
    res = poly_const(C, p.nvars, one(C))
    base = p
    e = k
    while e > 0
        isodd(e) && (res = poly_mul(res, base, ws))
        e >>= 1
        e > 0 && (base = poly_mul(base, base, ws))
    end
    return res
end

"""
Compute `rem - c_q * x^{e_q} * den` in a single `O(rem_len + length(den))` merge pass into
the preallocated destination buffers `(dst_exps, dst_degs, dst_coeffs)`, skipping both
leading terms (which cancel identically during exact multivariate division). Returns the
number of surviving terms written to `dst_*`.
"""
function _sub_scaled_shifted_into!(
    dst_exps::Vector{UInt16},
    dst_degs::Vector{UInt32},
    dst_coeffs::Vector{C},
    tmp::Vector{UInt16},
    rem_exps::Vector{UInt16},
    rem_degs::Vector{UInt32},
    rem_coeffs::Vector{C},
    lr::Int,
    den::SparsePoly{C},
    c_q::C,
    e_q::Vector{UInt16},
    d_q::UInt32,
) where {C<:Integer}
    m = den.nvars
    ld = length(den)
    cap = (lr - 1) + (ld - 1)
    length(dst_exps) < m * cap && resize!(dst_exps, m * cap)
    length(dst_degs) < cap && resize!(dst_degs, cap)
    length(dst_coeffs) < cap && resize!(dst_coeffs, cap)

    ir, id, out = 2, 2, 0
    have_shifted = false
    d_shifted = UInt32(0)

    @inbounds while ir <= lr && id <= ld
        if !have_shifted
            offd = (id - 1) * m
            for k in 1:m
                tmp[k] = den.exps[offd + k] + e_q[k]
            end
            d_shifted = den.degs[id] + d_q
            have_shifted = true
        end
        offr = (ir - 1) * m
        cmp = _cmp_monomial(rem_exps, offr, rem_degs[ir], tmp, 0, d_shifted, m)
        if cmp > 0
            out += 1
            offo = (out - 1) * m
            for k in 1:m
                dst_exps[offo + k] = rem_exps[offr + k]
            end
            dst_degs[out] = rem_degs[ir]
            dst_coeffs[out] = rem_coeffs[ir]
            ir += 1
        elseif cmp < 0
            out += 1
            offo = (out - 1) * m
            for k in 1:m
                dst_exps[offo + k] = tmp[k]
            end
            dst_degs[out] = d_shifted
            dst_coeffs[out] = _ineg(_imul(c_q, den.coeffs[id]))
            id += 1
            have_shifted = false
        else
            c = _isub(rem_coeffs[ir], _imul(c_q, den.coeffs[id]))
            if !iszero(c)
                out += 1
                offo = (out - 1) * m
                for k in 1:m
                    dst_exps[offo + k] = rem_exps[offr + k]
                end
                dst_degs[out] = rem_degs[ir]
                dst_coeffs[out] = c
            end
            ir += 1
            id += 1
            have_shifted = false
        end
    end
    @inbounds while ir <= lr
        out += 1
        offr = (ir - 1) * m
        offo = (out - 1) * m
        for k in 1:m
            dst_exps[offo + k] = rem_exps[offr + k]
        end
        dst_degs[out] = rem_degs[ir]
        dst_coeffs[out] = rem_coeffs[ir]
        ir += 1
    end
    @inbounds while id <= ld
        out += 1
        offd = (id - 1) * m
        offo = (out - 1) * m
        for k in 1:m
            dst_exps[offo + k] = den.exps[offd + k] + e_q[k]
        end
        dst_degs[out] = den.degs[id] + d_q
        dst_coeffs[out] = _ineg(_imul(c_q, den.coeffs[id]))
        id += 1
    end
    return out
end

"Exact division `num / den` in `Z[x_1, ..., x_m]`, guaranteed exact by Sylvester's identity."
function poly_divexact(
    num::SparsePoly{C}, den::SparsePoly{C}, ws::PolyWorkspace{C}=PolyWorkspace{C}(num.nvars)
) where {C<:Integer}
    iszero(num) && return num
    is_poly_one(den) && return num
    m = num.nvars
    if length(den) == 1
        cd = den.coeffs[1]
        dd = den.degs[1]
        ln = length(num)
        exps = Vector{UInt16}(undef, m * ln)
        degs = Vector{UInt32}(undef, ln)
        coeffs = Vector{C}(undef, ln)
        @inbounds for i in 1:ln
            off = (i - 1) * m
            for k in 1:m
                exps[off + k] = num.exps[off + k] - den.exps[k]
            end
            degs[i] = num.degs[i] - dd
            coeffs[i] = div(num.coeffs[i], cd)
        end
        return SparsePoly{C}(m, exps, degs, coeffs)
    end

    ln = length(num)
    ld = length(den)
    q_est = max(4, div(ln, ld) + 2)
    q_exps = sizehint!(UInt16[], m * q_est)
    q_degs = sizehint!(UInt32[], q_est)
    q_coeffs = sizehint!(C[], q_est)
    e_q = ws.e_q
    tmp = ws.tmp
    length(e_q) < m && resize!(e_q, m)
    length(tmp) < m && resize!(tmp, m)
    c_den = den.coeffs[1]
    d_den = den.degs[1]

    buf_exps_a = ws.buf_exps_a
    buf_degs_a = ws.buf_degs_a
    buf_coeffs_a = ws.buf_coeffs_a
    buf_exps_b = ws.buf_exps_b
    buf_degs_b = ws.buf_degs_b
    buf_coeffs_b = ws.buf_coeffs_b

    # First step reads directly from `num` into buffer A.
    @inbounds begin
        c_q = div(num.coeffs[1], c_den)
        d_q = num.degs[1] - d_den
        for k in 1:m
            ek = num.exps[k] - den.exps[k]
            e_q[k] = ek
            push!(q_exps, ek)
        end
        push!(q_degs, d_q)
        push!(q_coeffs, c_q)
    end
    rem_len = _sub_scaled_shifted_into!(
        buf_exps_a,
        buf_degs_a,
        buf_coeffs_a,
        tmp,
        num.exps,
        num.degs,
        num.coeffs,
        ln,
        den,
        c_q,
        e_q,
        d_q,
    )
    src_exps, src_degs, src_coeffs = buf_exps_a, buf_degs_a, buf_coeffs_a
    dst_exps, dst_degs, dst_coeffs = buf_exps_b, buf_degs_b, buf_coeffs_b

    @inbounds while rem_len > 0
        c_q = div(src_coeffs[1], c_den)
        d_q = src_degs[1] - d_den
        for k in 1:m
            ek = src_exps[k] - den.exps[k]
            e_q[k] = ek
            push!(q_exps, ek)
        end
        push!(q_degs, d_q)
        push!(q_coeffs, c_q)
        rem_len = _sub_scaled_shifted_into!(
            dst_exps,
            dst_degs,
            dst_coeffs,
            tmp,
            src_exps,
            src_degs,
            src_coeffs,
            rem_len,
            den,
            c_q,
            e_q,
            d_q,
        )
        src_exps, dst_exps = dst_exps, src_exps
        src_degs, dst_degs = dst_degs, src_degs
        src_coeffs, dst_coeffs = dst_coeffs, src_coeffs
    end
    return SparsePoly{C}(m, q_exps, q_degs, q_coeffs)
end
