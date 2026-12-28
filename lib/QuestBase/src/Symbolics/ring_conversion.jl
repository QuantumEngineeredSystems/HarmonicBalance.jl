"""
The symbolic atoms of a linear system, the generators of the polynomial ring it is solved in.

Every subexpression that is not a sum, a product, a non-negative integer power or an exact
rational constant becomes an atom: symbols, `cos(ωt)`, `exp(x)`, `1/x`, but also floating
point, irrational and complex constants. Keeping inexact constants symbolic leaves the ring
exact; they are put back when the solution is read out.
"""
struct RingAtoms
    index::Dict{SymbolicNode,Int}
    atoms::Vector{SymbolicNode}
end
RingAtoms() = RingAtoms(Dict{SymbolicNode,Int}(), SymbolicNode[])

"Is the node `exponent` a non-negative integer constant the polynomial ring can raise to?"
function is_ring_exponent(exponent::SymbolicNode)
    return isconst(exponent) && _is_nonneg_int(unwrap_const(exponent))
end

"Is `x` a constant the ring represents, rather than an atom?"
is_ring_constant(x::SymbolicNode) = isconst(x) && _is_ring_coeff_val(unwrap_const(x))

@inline function _record_atom!(atoms::RingAtoms, x::SymbolicNode)
    get!(atoms.index, x) do
        push!(atoms.atoms, x)
        return length(atoms.atoms)
    end
    return atoms
end

"Record the atoms of `x` in `atoms`, in order of first appearance."
function collect_atoms!(atoms::RingAtoms, x::SymbolicNode)
    is_ring_constant(x) && return atoms
    @match x begin
        BSImpl.AddMul(; coeff, dict, variant) => if variant === AddMulVariant.ADD
            if !_iszero_val(coeff) && !_is_ring_coeff_val(coeff)
                _record_atom!(atoms, _constant_node(coeff))
            end
            for (k, v) in dict
                collect_atoms!(atoms, k)
                if !_is_ring_coeff_val(v)
                    _record_atom!(atoms, _constant_node(v))
                end
            end
        else
            if !_isone_val(coeff) && !_is_ring_coeff_val(coeff)
                _record_atom!(atoms, _constant_node(coeff))
            end
            for (k, v) in dict
                if _is_nonneg_int(v)
                    collect_atoms!(atoms, k)
                else
                    _record_atom!(atoms, k^_constant_node(v))
                end
            end
        end
        BSImpl.Term(; f, args) && if f === (^) && is_ring_exponent(args[2])
        end => collect_atoms!(atoms, args[1])
        _ => _record_atom!(atoms, x)
    end
    return atoms
end
collect_atoms!(atoms::RingAtoms, x::Num) = collect_atoms!(atoms, unwrap(x))

"The non-negative integer constant `x` as an exponent of the polynomial ring."
ring_exponent(x::SymbolicNode) = with_exact(Int, x)

# --------------------------------------------------------------------------
# Symbolic <-> SparsePoly{C} conversion
# --------------------------------------------------------------------------

@inline function _exact_num_den_val(
    ::Type{C}, @nospecialize(v)
)::Tuple{C,C} where {C<:Integer}
    v isa Int && return (C(v), one(C))
    v isa Rational{Int} && return (C(numerator(v)), C(denominator(v)))
    v isa BigInt && return (C(v), one(C))
    v isa Rational{BigInt} && return (C(numerator(v)), C(denominator(v)))
    v isa Bool && return (C(v), one(C))
    return throw(ArgumentError("Expected an exact rational constant."))
end

function _exact_num_den(::Type{C}, x::SymbolicNode)::Tuple{C,C} where {C<:Integer}
    return _exact_num_den_val(C, unwrap_const(x))
end

function _frac_add(
    p1::SparsePoly{C}, d1::C, p2::SparsePoly{C}, d2::C
)::Tuple{SparsePoly{C},C} where {C<:Integer}
    iszero(p1) && return (p2, d2)
    iszero(p2) && return (p1, d1)
    if d1 == d2
        return (poly_add(p1, p2), d1)
    end
    g = gcd(d1, d2)
    s1 = div(d2, g)
    s2 = div(d1, g)
    return (poly_add(poly_scale(p1, s1), poly_scale(p2, s2)), _imul(div(d1, g), d2))
end

function _frac_mul(
    p1::SparsePoly{C}, d1::C, p2::SparsePoly{C}, d2::C, ws::PolyWorkspace{C}
)::Tuple{SparsePoly{C},C} where {C<:Integer}
    (iszero(p1) || iszero(p2)) && return (poly_zero(C, p1.nvars), one(C))
    p = poly_mul(p1, p2, ws)
    d = _imul(d1, d2)
    if !isone(d)
        g = gcd(poly_content(p), d)
        if !isone(g)
            p = poly_div_scalar(p, g)
            d = div(d, g)
        end
    end
    return (p, d)
end

function _frac_scale_exact(
    p::SparsePoly{C}, d::C, vn::C, vd::C
)::Tuple{SparsePoly{C},C} where {C<:Integer}
    iszero(p) && return (p, one(C))
    iszero(vn) && return (poly_zero(C, p.nvars), one(C))
    p2 = isone(vn) ? p : poly_scale(p, vn)
    d2 = _imul(d, vd)
    if !isone(d2)
        g = gcd(poly_content(p2), d2)
        if !isone(g)
            p2 = poly_div_scalar(p2, g)
            d2 = div(d2, g)
        end
    end
    return (p2, d2)
end

"`x` as `(numerator_poly, positive_int_denominator)` over `Z[atoms]`."
function to_ring_frac(
    ::Type{C},
    atoms::RingAtoms,
    x::SymbolicNode,
    ws::PolyWorkspace{C}=PolyWorkspace{C}(length(atoms.atoms)),
)::Tuple{SparsePoly{C},C} where {C<:Integer}
    m = length(atoms.atoms)
    if is_ring_constant(x)
        n, d = _exact_num_den(C, x)
        return (poly_const(C, m, n), d)
    end
    return @match x begin
        BSImpl.AddMul(; coeff, dict, variant) => if variant === AddMulVariant.ADD
            p, d = if _iszero_val(coeff)
                (poly_zero(C, m), one(C))
            elseif _is_ring_coeff_val(coeff)
                cn, cd = _exact_num_den_val(C, coeff)
                (poly_const(C, m, cn), cd)
            else
                (poly_var(C, m, atoms.index[_constant_node(coeff)]), one(C))
            end
            for (k, v) in dict
                pk, dk = to_ring_frac(C, atoms, k, ws)
                if !_isone_val(v)
                    if _is_ring_coeff_val(v)
                        vn, vd = _exact_num_den_val(C, v)
                        pk, dk = _frac_scale_exact(pk, dk, vn, vd)
                    else
                        pv = poly_var(C, m, atoms.index[_constant_node(v)])
                        pk, dk = _frac_mul(pk, dk, pv, one(C), ws)
                    end
                end
                p, d = _frac_add(p, d, pk, dk)
            end
            (p, d)
        else
            has_init = false
            p = poly_zero(C, m)
            d = one(C)
            if !_isone_val(coeff)
                has_init = true
                if _is_ring_coeff_val(coeff)
                    cn, cd = _exact_num_den_val(C, coeff)
                    p = poly_const(C, m, cn)
                    d = cd
                else
                    p = poly_var(C, m, atoms.index[_constant_node(coeff)])
                end
            end
            for (k, v) in dict
                pk, dk = if _isone_val(v)
                    to_ring_frac(C, atoms, k, ws)
                elseif _is_nonneg_int(v)
                    pa, da = to_ring_frac(C, atoms, k, ws)
                    e = _repetitions(v)
                    (poly_pow(pa, e, ws), _ipow(da, e))
                else
                    (poly_var(C, m, atoms.index[k ^ _constant_node(v)]), one(C))
                end
                if !has_init
                    p, d = pk, dk
                    has_init = true
                else
                    p, d = _frac_mul(p, d, pk, dk, ws)
                end
            end
            has_init ? (p, d) : (poly_const(C, m, one(C)), one(C))
        end
        BSImpl.Term(; f, args) && if f === (^) && is_ring_exponent(args[2])
        end => begin
            pa, da = to_ring_frac(C, atoms, args[1], ws)
            k = ring_exponent(args[2])
            (poly_pow(pa, k, ws), _ipow(da, k))
        end
        _ => (poly_var(C, m, atoms.index[x]), one(C))
    end
end
function to_ring_frac(
    ::Type{C},
    atoms::RingAtoms,
    x::Num,
    ws::PolyWorkspace{C}=PolyWorkspace{C}(length(atoms.atoms)),
) where {C<:Integer}
    return to_ring_frac(C, atoms, unwrap(x), ws)
end

@inline function _narrow_int(value::Int128)
    typemin(Int) <= value <= typemax(Int) && return Int(value)
    return BigInt(value)
end
@inline function _narrow_int(value::BigInt)
    typemin(Int) <= value <= typemax(Int) && return Int(value)
    return value
end

"The integer `value` as a symbolic constant in the narrowest machine type that holds it."
symbolic_integer(value::Union{Int128,BigInt}) = _constant_node(_narrow_int(value))

function _atom_hash_order(atom_vec::Vector{SymbolicNode})
    m = length(atom_vec)
    atom_hashes = Vector{UInt}(undef, m)
    atom_order = Vector{Int}(undef, m)
    @inbounds for k in 1:m
        atom_hashes[k] = hash(atom_vec[k])::UInt
        atom_order[k] = k
    end
    # Insertion sort on m (small number of ring atoms)
    @inbounds for i in 2:m
        idx = atom_order[i]
        hi = atom_hashes[idx]
        j = i - 1
        while j >= 1 && atom_hashes[atom_order[j]] > hi
            atom_order[j + 1] = atom_order[j]
            j -= 1
        end
        atom_order[j + 1] = idx
    end
    return atom_hashes, atom_order
end

function _build_plain_monomial(
    exps::Vector{UInt16},
    off::Int,
    m::Int,
    atom_vec::Vector{SymbolicNode},
    atom_hashes::Vector{UInt},
    atom_order::Vector{Int},
    coeff::Number=1,
)::SymbolicNode
    nnz = 0
    k1 = 0
    e1 = UInt16(0)
    @inbounds for k in 1:m
        e = exps[off + k]
        if e != 0
            nnz += 1
            if nnz == 1
                k1 = k
                e1 = e
            end
        end
    end
    if nnz == 1 && coeff === 1
        @inbounds a = atom_vec[k1]
        return e1 == 1 ? a : a^Int(e1)
    end
    kh = Vector{UInt}(undef, nnz)
    ks = Vector{SymbolicNode}(undef, nnz)
    vs = Vector{Number}(undef, nnz)
    pos = 0
    @inbounds for idx in 1:m
        k = atom_order[idx]
        e = exps[off + k]
        if e != 0
            pos += 1
            kh[pos] = atom_hashes[k]
            ks[pos] = atom_vec[k]
            vs[pos] = Int(e)
        end
    end
    return SymbolicUtils.Mul{NUM_VARTYPE}(
        coeff, SymbolicUtils.ACDict{NUM_VARTYPE}(kh, ks, vs); type=Real
    )
end

function _from_ring_fallback(polynomial::SparsePoly{C}, atoms::RingAtoms) where {C<:Integer}
    nterms = length(polynomial)
    m = polynomial.nvars
    addends = Vector{SymbolicNode}(undef, nterms)
    factors = SymbolicNode[]
    @inbounds for i in 1:nterms
        empty!(factors)
        c = polynomial.coeffs[i]
        off = (i - 1) * m
        has_vars = !iszero(polynomial.degs[i])
        if !has_vars || !isone(c)
            push!(factors, symbolic_integer(c))
        end
        if has_vars
            for k in 1:m
                e = polynomial.exps[off + k]
                if e == 1
                    push!(factors, atoms.atoms[k])
                elseif e > 1
                    push!(factors, atoms.atoms[k]^Int(e))
                end
            end
        end
        addends[i] =
            length(factors) == 1 ? factors[1] : mul_worker(NUM_VARTYPE, copy(factors))
    end
    return Num(nterms == 1 ? addends[1] : add_worker(NUM_VARTYPE, addends))
end

function _from_ring_plain(
    polynomial::SparsePoly{C},
    atoms::RingAtoms,
    atom_hashes::Vector{UInt},
    atom_order::Vector{Int},
)::Num where {C<:Integer}
    nterms = length(polynomial)
    nterms == 0 && return Num(SYMBOLIC_ZERO)
    m = polynomial.nvars
    atom_vec = atoms.atoms
    if nterms == 1
        @inbounds c = polynomial.coeffs[1]
        @inbounds if iszero(polynomial.degs[1])
            return Num(symbolic_integer(c))
        end
        coeff = isone(c) ? 1 : _narrow_int(c)
        return Num(
            _build_plain_monomial(
                polynomial.exps, 0, m, atom_vec, atom_hashes, atom_order, coeff
            ),
        )
    end

    # Constant term (degree 0), if present, is always last in descending deglex order.
    @inbounds has_const = iszero(polynomial.degs[nterms])
    n_nonconst = has_const ? nterms - 1 : nterms
    @inbounds const_coeff = has_const ? _narrow_int(polynomial.coeffs[nterms]) : 0

    kh = Vector{UInt}(undef, n_nonconst)
    ks = Vector{SymbolicNode}(undef, n_nonconst)
    vs = Vector{Number}(undef, n_nonconst)
    @inbounds for i in 1:n_nonconst
        mon = _build_plain_monomial(
            polynomial.exps, (i - 1) * m, m, atom_vec, atom_hashes, atom_order
        )
        ks[i] = mon
        kh[i] = hash(mon)::UInt
        vs[i] = _narrow_int(polynomial.coeffs[i])
    end
    ad = build_sorted_acdict!(kh, ks, vs)
    return Num(SymbolicUtils.Add{NUM_VARTYPE}(const_coeff, ad; type=Real))
end

function _readout_block!(
    solution::Vector{Num},
    numerators::AbstractVector{SparsePoly{C}},
    det::SparsePoly{C},
    atoms::RingAtoms,
) where {C<:Integer}
    plain_atoms = all(is_plain_atom, atoms.atoms)
    atom_hashes, atom_order = if plain_atoms
        _atom_hash_order(atoms.atoms)
    else
        (UInt[], Int[])
    end
    flip_sign = leading_coefficient(det) < 0
    if flip_sign
        det = poly_neg(det)
    end
    det_c = poly_content(det)
    det_is_one = is_poly_one(det)
    has_det_sym = false
    det_sym = Num(SYMBOLIC_ONE)

    @inline function _read(p::SparsePoly{C})
        return if plain_atoms
            _from_ring_plain(p, atoms, atom_hashes, atom_order)
        else
            _from_ring_fallback(p, atoms)
        end
    end

    @inbounds for row in eachindex(solution, numerators)
        num = numerators[row]
        if iszero(num)
            solution[row] = Num(SYMBOLIC_ZERO)
            continue
        end
        flip_sign && (num = poly_neg(num))
        g = isone(det_c) ? one(C) : gcd(poly_content(num), det_c)
        if isone(g)
            if det_is_one
                solution[row] = _read(num)
            else
                if !has_det_sym
                    det_sym = _read(det)
                    has_det_sym = true
                end
                solution[row] = _read(num) / det_sym
            end
        else
            num_r = poly_div_scalar(num, g)
            den_r = poly_div_scalar(det, g)
            solution[row] = if is_poly_one(den_r)
                _read(num_r)
            else
                _read(num_r) / _read(den_r)
            end
        end
    end
    return solution
end
