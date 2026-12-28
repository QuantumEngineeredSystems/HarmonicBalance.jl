# --------------------------------------------------------------------------
# Sparse multivariate polynomials over Z[x_1, ..., x_m] in descending deglex
# --------------------------------------------------------------------------

"""
A sparse multivariate polynomial over `Z[x_1, ..., x_m]` with terms stored in strictly
descending degree-lexicographic (`deglex`) order.

Exponents are packed column-major into a flat `Vector{UInt16}` of length
`num_variables * nterms` paired with total degrees `degrees` and nonzero integer
coefficients `coefficients`.
"""
struct SparsePolynomial{C<:Integer}
    num_variables::Int
    exponents::Vector{UInt16}
    degrees::Vector{UInt32}
    coefficients::Vector{C}
end

Base.length(p::SparsePolynomial) = length(p.coefficients)
Base.iszero(p::SparsePolynomial) = isempty(p.coefficients)
leading_coefficient(p::SparsePolynomial) = p.coefficients[1]
function is_poly_one(p::SparsePolynomial)
    return length(p.coefficients) == 1 && iszero(p.degrees[1]) && isone(p.coefficients[1])
end

const EMPTY_EXPONENTS = UInt16[]
const EMPTY_DEGREES = UInt32[]
const EMPTY_INT128_COEFFICIENTS = Int128[]
const EMPTY_BIGINT_COEFFICIENTS = BigInt[]

@inline empty_coefficients(::Type{Int128}) = EMPTY_INT128_COEFFICIENTS
@inline empty_coefficients(::Type{BigInt}) = EMPTY_BIGINT_COEFFICIENTS
@inline empty_coefficients(::Type{C}) where {C<:Integer} = C[]

function poly_zero(::Type{C}, num_variables::Int) where {C<:Integer}
    return SparsePolynomial{C}(
        num_variables, EMPTY_EXPONENTS, EMPTY_DEGREES, empty_coefficients(C)
    )
end

"Reusable scratch buffers for `poly_mul` and `poly_div_exact` across a Bareiss solve."
mutable struct PolynomialWorkspace{C<:Integer}
    slots::Vector{Int32}
    hashes::Vector{UInt32}
    acc_exponents::Vector{UInt16}
    acc_degrees::Vector{UInt32}
    acc_coefficients::Vector{C}
    tmp::Vector{UInt16}
    order::Vector{Int}
    quotient_exponents::Vector{UInt16}
    buf_exponents_a::Vector{UInt16}
    buf_degrees_a::Vector{UInt32}
    buf_coefficients_a::Vector{C}
    buf_exponents_b::Vector{UInt16}
    buf_degrees_b::Vector{UInt32}
    buf_coefficients_b::Vector{C}
end

function PolynomialWorkspace{C}(num_variables::Int) where {C<:Integer}
    return PolynomialWorkspace{C}(
        Int32[],
        UInt32[],
        UInt16[],
        UInt32[],
        C[],
        Vector{UInt16}(undef, num_variables),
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

function poly_const(::Type{C}, num_variables::Int, c::C) where {C<:Integer}
    iszero(c) && return poly_zero(C, num_variables)
    return SparsePolynomial{C}(num_variables, zeros(UInt16, num_variables), UInt32[0], C[c])
end

function poly_var(::Type{C}, num_variables::Int, idx::Int) where {C<:Integer}
    exponents = zeros(UInt16, num_variables)
    exponents[idx] = 0x0001
    return SparsePolynomial{C}(num_variables, exponents, UInt32[1], C[one(C)])
end

@inline checked_ring_add(a::Int128, b::Int128) = Base.checked_add(a, b)
@inline checked_ring_sub(a::Int128, b::Int128) = Base.checked_sub(a, b)
@inline checked_ring_mul(a::Int128, b::Int128) = Base.checked_mul(a, b)
@inline checked_ring_neg(a::Int128) = Base.checked_neg(a)
@inline checked_ring_add(a::BigInt, b::BigInt) = a + b
@inline checked_ring_sub(a::BigInt, b::BigInt) = a - b
@inline checked_ring_mul(a::BigInt, b::BigInt) = a * b
@inline checked_ring_neg(a::BigInt) = -a

function checked_ring_lcm(a::C, b::C) where {C<:Integer}
    (iszero(a) || iszero(b)) && return zero(C)
    g = gcd(a, b)
    return abs(checked_ring_mul(div(a, g), b))
end

function checked_ring_pow(base::C, k::Int) where {C<:Integer}
    k == 0 && return one(C)
    k == 1 && return base
    res = one(C)
    b = base
    e = k
    while e > 0
        isodd(e) && (res = checked_ring_mul(res, b))
        e >>= 1
        e > 0 && (b = checked_ring_mul(b, b))
    end
    return res
end

@inline function compare_monomials(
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

@inline function monomials_equal(
    e1::Vector{UInt16}, off1::Int, e2::Vector{UInt16}, off2::Int, m::Int
)
    @inbounds for k in 1:m
        e1[off1 + k] == e2[off2 + k] || return false
    end
    return true
end

function poly_neg(p::SparsePolynomial{C}) where {C<:Integer}
    iszero(p) && return p
    cs = Vector{C}(undef, length(p.coefficients))
    @inbounds for i in eachindex(cs, p.coefficients)
        cs[i] = checked_ring_neg(p.coefficients[i])
    end
    return SparsePolynomial{C}(p.num_variables, p.exponents, p.degrees, cs)
end

function poly_scale(p::SparsePolynomial{C}, s::C) where {C<:Integer}
    iszero(s) && return poly_zero(C, p.num_variables)
    isone(s) && return p
    iszero(p) && return p
    cs = Vector{C}(undef, length(p.coefficients))
    @inbounds for i in eachindex(cs, p.coefficients)
        cs[i] = checked_ring_mul(p.coefficients[i], s)
    end
    return SparsePolynomial{C}(p.num_variables, p.exponents, p.degrees, cs)
end

function poly_div_scalar(p::SparsePolynomial{C}, s::C) where {C<:Integer}
    isone(s) && return p
    iszero(p) && return p
    cs = Vector{C}(undef, length(p.coefficients))
    @inbounds for i in eachindex(cs, p.coefficients)
        cs[i] = div(p.coefficients[i], s)
    end
    return SparsePolynomial{C}(p.num_variables, p.exponents, p.degrees, cs)
end

function poly_content(p::SparsePolynomial{C}) where {C<:Integer}
    g = zero(C)
    @inbounds for c in p.coefficients
        g = gcd(g, c)
        isone(g) && return g
    end
    return abs(g)
end

function merge_polynomials(
    a::SparsePolynomial{C}, b::SparsePolynomial{C}, subtract::Bool
) where {C<:Integer}
    iszero(b) && return a
    if iszero(a)
        return subtract ? poly_neg(b) : b
    end
    m = a.num_variables
    la, lb = length(a), length(b)
    cap = la + lb
    exponents = Vector{UInt16}(undef, m * cap)
    degrees = Vector{UInt32}(undef, cap)
    coefficients = Vector{C}(undef, cap)
    ia, ib, out = 1, 1, 0
    @inbounds while ia <= la && ib <= lb
        offa = (ia - 1) * m
        offb = (ib - 1) * m
        cmp = compare_monomials(
            a.exponents, offa, a.degrees[ia], b.exponents, offb, b.degrees[ib], m
        )
        if cmp > 0
            out += 1
            offo = (out - 1) * m
            for k in 1:m
                exponents[offo + k] = a.exponents[offa + k]
            end
            degrees[out] = a.degrees[ia]
            coefficients[out] = a.coefficients[ia]
            ia += 1
        elseif cmp < 0
            out += 1
            offo = (out - 1) * m
            for k in 1:m
                exponents[offo + k] = b.exponents[offb + k]
            end
            degrees[out] = b.degrees[ib]
            coefficients[out] =
                subtract ? checked_ring_neg(b.coefficients[ib]) : b.coefficients[ib]
            ib += 1
        else
            c = if subtract
                checked_ring_sub(a.coefficients[ia], b.coefficients[ib])
            else
                checked_ring_add(a.coefficients[ia], b.coefficients[ib])
            end
            if !iszero(c)
                out += 1
                offo = (out - 1) * m
                for k in 1:m
                    exponents[offo + k] = a.exponents[offa + k]
                end
                degrees[out] = a.degrees[ia]
                coefficients[out] = c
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
            exponents[offo + k] = a.exponents[offa + k]
        end
        degrees[out] = a.degrees[ia]
        coefficients[out] = a.coefficients[ia]
        ia += 1
    end
    @inbounds while ib <= lb
        out += 1
        offb = (ib - 1) * m
        offo = (out - 1) * m
        for k in 1:m
            exponents[offo + k] = b.exponents[offb + k]
        end
        degrees[out] = b.degrees[ib]
        coefficients[out] =
            subtract ? checked_ring_neg(b.coefficients[ib]) : b.coefficients[ib]
        ib += 1
    end
    resize!(exponents, m * out)
    resize!(degrees, out)
    resize!(coefficients, out)
    return SparsePolynomial{C}(m, exponents, degrees, coefficients)
end

function poly_add(a::SparsePolynomial{C}, b::SparsePolynomial{C}) where {C<:Integer}
    return merge_polynomials(a, b, false)
end
function poly_sub(a::SparsePolynomial{C}, b::SparsePolynomial{C}) where {C<:Integer}
    return merge_polynomials(a, b, true)
end

function multiply_by_monomial(
    a::SparsePolynomial{C}, b::SparsePolynomial{C}, ib::Int
) where {C<:Integer}
    m = a.num_variables
    la = length(a)
    cb = b.coefficients[ib]
    db = b.degrees[ib]
    offb = (ib - 1) * m
    exponents = Vector{UInt16}(undef, m * la)
    degrees = Vector{UInt32}(undef, la)
    coefficients = Vector{C}(undef, la)
    @inbounds for ia in 1:la
        offa = (ia - 1) * m
        for k in 1:m
            exponents[offa + k] = a.exponents[offa + k] + b.exponents[offb + k]
        end
        degrees[ia] = a.degrees[ia] + db
        coefficients[ia] = checked_ring_mul(a.coefficients[ia], cb)
    end
    return SparsePolynomial{C}(m, exponents, degrees, coefficients)
end

function poly_mul(
    a::SparsePolynomial{C},
    b::SparsePolynomial{C},
    ws::PolynomialWorkspace{C}=PolynomialWorkspace{C}(a.num_variables),
) where {C<:Integer}
    (iszero(a) || iszero(b)) && return poly_zero(C, a.num_variables)
    la, lb = length(a), length(b)
    lb == 1 && return multiply_by_monomial(a, b, 1)
    la == 1 && return multiply_by_monomial(b, a, 1)

    m = a.num_variables
    acc_exponents = empty!(ws.acc_exponents)
    acc_degrees = empty!(ws.acc_degrees)
    acc_coefficients = empty!(ws.acc_coefficients)
    tmp = ws.tmp
    length(tmp) < m && resize!(tmp, m)
    n_unique = 0

    if la * lb <= 8
        @inbounds for ia in 1:la
            ca = a.coefficients[ia]
            da = a.degrees[ia]
            offa = (ia - 1) * m
            for ib in 1:lb
                c_prod = checked_ring_mul(ca, b.coefficients[ib])
                d_prod = da + b.degrees[ib]
                offb = (ib - 1) * m
                for k in 1:m
                    tmp[k] = a.exponents[offa + k] + b.exponents[offb + k]
                end
                found = 0
                for idx in 1:n_unique
                    if acc_degrees[idx] == d_prod &&
                        monomials_equal(acc_exponents, (idx - 1) * m, tmp, 0, m)
                        found = idx
                        break
                    end
                end
                if found == 0
                    n_unique += 1
                    for k in 1:m
                        push!(acc_exponents, tmp[k])
                    end
                    push!(acc_degrees, d_prod)
                    push!(acc_coefficients, c_prod)
                else
                    acc_coefficients[found] = checked_ring_add(
                        acc_coefficients[found], c_prod
                    )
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
            ca = a.coefficients[ia]
            da = a.degrees[ia]
            offa = (ia - 1) * m
            for ib in 1:lb
                c_prod = checked_ring_mul(ca, b.coefficients[ib])
                d_prod = da + b.degrees[ib]
                offb = (ib - 1) * m
                h = 0x811c9dc5
                for k in 1:m
                    ek = a.exponents[offa + k] + b.exponents[offb + k]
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
                            push!(acc_exponents, tmp[k])
                        end
                        push!(acc_degrees, d_prod)
                        push!(acc_coefficients, c_prod)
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
                        acc_degrees[idx] == d_prod &&
                        monomials_equal(acc_exponents, (idx - 1) * m, tmp, 0, m)
                        acc_coefficients[idx] = checked_ring_add(
                            acc_coefficients[idx], c_prod
                        )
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
        iszero(acc_coefficients[idx]) || push!(order, idx)
    end
    isempty(order) && return poly_zero(C, m)

    sort!(
        order;
        lt=(i, j) ->
            compare_monomials(
                acc_exponents,
                (i - 1) * m,
                acc_degrees[i],
                acc_exponents,
                (j - 1) * m,
                acc_degrees[j],
                m,
            ) > 0,
    )

    nout = length(order)
    out_exponents = Vector{UInt16}(undef, m * nout)
    out_degrees = Vector{UInt32}(undef, nout)
    out_coefficients = Vector{C}(undef, nout)
    @inbounds for (oi, idx) in enumerate(order)
        off_src = (idx - 1) * m
        off_dst = (oi - 1) * m
        for k in 1:m
            out_exponents[off_dst + k] = acc_exponents[off_src + k]
        end
        out_degrees[oi] = acc_degrees[idx]
        out_coefficients[oi] = acc_coefficients[idx]
    end
    return SparsePolynomial{C}(m, out_exponents, out_degrees, out_coefficients)
end

function poly_pow(
    p::SparsePolynomial{C},
    k::Int,
    ws::PolynomialWorkspace{C}=PolynomialWorkspace{C}(p.num_variables),
) where {C<:Integer}
    k == 0 && return poly_const(C, p.num_variables, one(C))
    k == 1 && return p
    res = poly_const(C, p.num_variables, one(C))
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
the preallocated destination buffers `(dst_exponents, dst_degrees, dst_coefficients)`,
skipping both leading terms (which cancel identically during exact multivariate division).
Returns the number of surviving terms written to `dst_*`.
"""
function subtract_scaled_shifted!(
    dst_exponents::Vector{UInt16},
    dst_degrees::Vector{UInt32},
    dst_coefficients::Vector{C},
    tmp::Vector{UInt16},
    rem_exponents::Vector{UInt16},
    rem_degrees::Vector{UInt32},
    rem_coefficients::Vector{C},
    lr::Int,
    den::SparsePolynomial{C},
    c_q::C,
    e_q::Vector{UInt16},
    d_q::UInt32,
) where {C<:Integer}
    m = den.num_variables
    ld = length(den)
    cap = (lr - 1) + (ld - 1)
    length(dst_exponents) < m * cap && resize!(dst_exponents, m * cap)
    length(dst_degrees) < cap && resize!(dst_degrees, cap)
    length(dst_coefficients) < cap && resize!(dst_coefficients, cap)

    ir, id, out = 2, 2, 0
    have_shifted = false
    d_shifted = UInt32(0)

    @inbounds while ir <= lr && id <= ld
        if !have_shifted
            offd = (id - 1) * m
            for k in 1:m
                tmp[k] = den.exponents[offd + k] + e_q[k]
            end
            d_shifted = den.degrees[id] + d_q
            have_shifted = true
        end
        offr = (ir - 1) * m
        cmp = compare_monomials(rem_exponents, offr, rem_degrees[ir], tmp, 0, d_shifted, m)
        if cmp > 0
            out += 1
            offo = (out - 1) * m
            for k in 1:m
                dst_exponents[offo + k] = rem_exponents[offr + k]
            end
            dst_degrees[out] = rem_degrees[ir]
            dst_coefficients[out] = rem_coefficients[ir]
            ir += 1
        elseif cmp < 0
            out += 1
            offo = (out - 1) * m
            for k in 1:m
                dst_exponents[offo + k] = tmp[k]
            end
            dst_degrees[out] = d_shifted
            dst_coefficients[out] = checked_ring_neg(
                checked_ring_mul(c_q, den.coefficients[id])
            )
            id += 1
            have_shifted = false
        else
            c = checked_ring_sub(
                rem_coefficients[ir], checked_ring_mul(c_q, den.coefficients[id])
            )
            if !iszero(c)
                out += 1
                offo = (out - 1) * m
                for k in 1:m
                    dst_exponents[offo + k] = rem_exponents[offr + k]
                end
                dst_degrees[out] = rem_degrees[ir]
                dst_coefficients[out] = c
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
            dst_exponents[offo + k] = rem_exponents[offr + k]
        end
        dst_degrees[out] = rem_degrees[ir]
        dst_coefficients[out] = rem_coefficients[ir]
        ir += 1
    end
    @inbounds while id <= ld
        out += 1
        offd = (id - 1) * m
        offo = (out - 1) * m
        for k in 1:m
            dst_exponents[offo + k] = den.exponents[offd + k] + e_q[k]
        end
        dst_degrees[out] = den.degrees[id] + d_q
        dst_coefficients[out] = checked_ring_neg(
            checked_ring_mul(c_q, den.coefficients[id])
        )
        id += 1
    end
    return out
end

"Exact division `num / den` in `Z[x_1, ..., x_m]`, guaranteed exact by Sylvester's identity."
function poly_div_exact(
    num::SparsePolynomial{C},
    den::SparsePolynomial{C},
    ws::PolynomialWorkspace{C}=PolynomialWorkspace{C}(num.num_variables),
) where {C<:Integer}
    iszero(num) && return num
    is_poly_one(den) && return num
    m = num.num_variables
    if length(den) == 1
        cd = den.coefficients[1]
        dd = den.degrees[1]
        ln = length(num)
        exponents = Vector{UInt16}(undef, m * ln)
        degrees = Vector{UInt32}(undef, ln)
        coefficients = Vector{C}(undef, ln)
        @inbounds for i in 1:ln
            off = (i - 1) * m
            for k in 1:m
                exponents[off + k] = num.exponents[off + k] - den.exponents[k]
            end
            degrees[i] = num.degrees[i] - dd
            coefficients[i] = div(num.coefficients[i], cd)
        end
        return SparsePolynomial{C}(m, exponents, degrees, coefficients)
    end

    ln = length(num)
    ld = length(den)
    q_est = max(4, div(ln, ld) + 2)
    q_exponents = sizehint!(UInt16[], m * q_est)
    q_degrees = sizehint!(UInt32[], q_est)
    q_coefficients = sizehint!(C[], q_est)
    e_q = ws.quotient_exponents
    tmp = ws.tmp
    length(e_q) < m && resize!(e_q, m)
    length(tmp) < m && resize!(tmp, m)
    c_den = den.coefficients[1]
    d_den = den.degrees[1]

    buf_exponents_a = ws.buf_exponents_a
    buf_degrees_a = ws.buf_degrees_a
    buf_coefficients_a = ws.buf_coefficients_a
    buf_exponents_b = ws.buf_exponents_b
    buf_degrees_b = ws.buf_degrees_b
    buf_coefficients_b = ws.buf_coefficients_b

    # First step reads directly from `num` into buffer A.
    @inbounds begin
        c_q = div(num.coefficients[1], c_den)
        d_q = num.degrees[1] - d_den
        for k in 1:m
            ek = num.exponents[k] - den.exponents[k]
            e_q[k] = ek
            push!(q_exponents, ek)
        end
        push!(q_degrees, d_q)
        push!(q_coefficients, c_q)
    end
    rem_len = subtract_scaled_shifted!(
        buf_exponents_a,
        buf_degrees_a,
        buf_coefficients_a,
        tmp,
        num.exponents,
        num.degrees,
        num.coefficients,
        ln,
        den,
        c_q,
        e_q,
        d_q,
    )
    src_exponents, src_degrees, src_coefficients = buf_exponents_a,
    buf_degrees_a,
    buf_coefficients_a
    dst_exponents, dst_degrees, dst_coefficients = buf_exponents_b,
    buf_degrees_b,
    buf_coefficients_b

    @inbounds while rem_len > 0
        c_q = div(src_coefficients[1], c_den)
        d_q = src_degrees[1] - d_den
        for k in 1:m
            ek = src_exponents[k] - den.exponents[k]
            e_q[k] = ek
            push!(q_exponents, ek)
        end
        push!(q_degrees, d_q)
        push!(q_coefficients, c_q)
        rem_len = subtract_scaled_shifted!(
            dst_exponents,
            dst_degrees,
            dst_coefficients,
            tmp,
            src_exponents,
            src_degrees,
            src_coefficients,
            rem_len,
            den,
            c_q,
            e_q,
            d_q,
        )
        src_exponents, dst_exponents = dst_exponents, src_exponents
        src_degrees, dst_degrees = dst_degrees, src_degrees
        src_coefficients, dst_coefficients = dst_coefficients, src_coefficients
    end
    return SparsePolynomial{C}(m, q_exponents, q_degrees, q_coefficients)
end
