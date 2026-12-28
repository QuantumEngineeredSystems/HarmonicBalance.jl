"""
Raised when Bareiss elimination is abandoned because its intermediate polynomials grew past
what is workable.

Elimination over the polynomial ring is exact, so a size limit is the only way the solve gives
up. A dense system in many symbolic atoms, such as the harmonic equations of a van der Pol
oscillator expanded in three harmonics, grows combinatorially even though nothing has gone
wrong. Symbolic LU is no refuge on exactly these systems, since it grows nested fractions
instead. This propagates to the caller, letting one that has a cheaper route
(`add_jacobian!` evaluates the Jacobian implicitly) take it.
"""
struct BareissTooLarge <: Exception
    message::String
end

function Base.showerror(io::IO, error::BareissTooLarge)
    return print(io, error.message)
end

"""
Largest number of monomials an intermediate Bareiss entry may reach before the solve gives
up with a [`BareissTooLarge`](@ref).

The systems this solve handles well stay far below the budget: 10 monomials for a Duffing
oscillator, 28 for a parametron, 344 for a van der Pol with two harmonics.
"""
const BAREISS_TERM_BUDGET = 2_000

"""
Ceiling on the monomial count a single polynomial product may be predicted to reach.

The size checks on finished entries are not enough on their own: one multiplication of two
wide polynomials can exhaust memory before its result can be measured. The number of terms
in a product is at most the product of the factors' term counts, so that bound is checked
before multiplying. It is deliberately far looser than [`BAREISS_TERM_BUDGET`](@ref),
because the bound is pessimistic and systems that solve fine reach it: a van der Pol with
two harmonics multiplies 344-term entries, predicting over a hundred thousand terms for a
result that is much smaller.
"""
const BAREISS_PRODUCT_BUDGET = 4_000_000

function solve_linear_blocks(
    coefficients::AbstractMatrix{SymbolicNode},
    right_hand_sides::AbstractMatrix{SymbolicNode},
)::Matrix{Num}
    rows, columns = size(coefficients)
    nrhs = size(right_hand_sides, 2)
    rows == columns == size(right_hand_sides, 1) ||
        throw(DimensionMismatch("fraction-free linear solve requires a square system"))

    solution = Matrix{Num}(undef, rows, nrhs)
    for (block_rows, block_columns) in system_blocks(coefficients)
        active_cols = Int[]
        for col in 1:nrhs
            if col == 1 || any(
                r -> !is_structural_zero(@inbounds(right_hand_sides[r, col])), block_rows
            )
                push!(active_cols, col)
            else
                for c in block_columns
                    @inbounds solution[c, col] = Num(SYMBOLIC_ZERO)
                end
            end
        end
        if length(block_rows) == 1
            r = @inbounds block_rows[1]
            c = @inbounds block_columns[1]
            a = @inbounds coefficients[r, c]
            if isequal(a, SYMBOLIC_ONE)
                for col in active_cols
                    @inbounds solution[c, col] = Num(right_hand_sides[r, col])
                end
                continue
            elseif isequal(a, SYMBOLIC_NEG_ONE)
                for col in active_cols
                    @inbounds solution[c, col] = Num(negate_node(right_hand_sides[r, col]))
                end
                continue
            elseif issym(a) || (isconst(a) && !is_structural_zero(a))
                remaining = Int[]
                for col in active_cols
                    rhs = @inbounds right_hand_sides[r, col]
                    if isequal(rhs, SYMBOLIC_ZERO)
                        @inbounds solution[c, col] = Num(SYMBOLIC_ZERO)
                    else
                        push!(remaining, col)
                    end
                end
                isempty(remaining) && continue
                active_cols = remaining
            end
        end
        block_sol = bareiss_solve_matrix(
            coefficients[block_rows, block_columns],
            right_hand_sides[block_rows, active_cols],
        )
        for (j, col) in enumerate(active_cols), (i, c) in enumerate(block_columns)
            @inbounds solution[c, col] = block_sol[i, j]
        end
    end
    return solution
end

"""
    fraction_free_linear_solve(equations, variables)

Solve a square symbolic linear system using pivoted Bareiss-Jordan elimination.

The coefficients are read into a sparse multivariate polynomial ring over ``ℤ`` after
clearing row denominators (see [`AtomTable`](@ref)). Bareiss elimination then performs only
exact polynomial divisions and produces one determinant denominator per solution, instead of
the nested fractions produced by symbolic LU. Every division is exact, since the ring is an
integral domain, so the solve succeeds on any nonsingular system and only gives up on size
(see [`BareissTooLarge`](@ref)).

The system is first split into independent subsystems (see [`system_blocks`](@ref)) and each
is eliminated on its own: for a harmonic ansatz that is `n` separate `2 × 2` solves instead
of one `2n × 2n`.
"""
function fraction_free_linear_solve(equations, variables)
    coefficients, right_hand_side = extract_linear_system(equations, variables)
    rows, columns = size(coefficients)
    rows == columns == length(right_hand_side) ||
        throw(DimensionMismatch("fraction-free linear solve requires a square system"))

    solution = Vector{Num}(undef, rows)
    for (block_rows, block_columns) in system_blocks(coefficients)
        if length(block_rows) == 1
            r = @inbounds block_rows[1]
            c = @inbounds block_columns[1]
            a = @inbounds coefficients[r, c]
            rhs = @inbounds right_hand_side[r]
            if isequal(a, SYMBOLIC_ONE)
                @inbounds solution[c] = Num(rhs)
                continue
            elseif isequal(a, SYMBOLIC_NEG_ONE)
                @inbounds solution[c] = Num(negate_node(rhs))
                continue
            elseif isequal(rhs, SYMBOLIC_ZERO) &&
                (issym(a) || (isconst(a) && !is_structural_zero(a)))
                @inbounds solution[c] = Num(SYMBOLIC_ZERO)
                continue
            end
        end
        solution[block_columns] = bareiss_solve(
            coefficients[block_rows, block_columns], right_hand_side[block_rows]
        )
    end
    return solution
end

const SYMBOLIC_NEG_ONE = Const{NUM_VARTYPE}(-1)

@noinline function fallback_linear_expansion(equations, variables)
    coefficients, offsets, islinear = Symbolics.linear_expansion(equations, variables)
    islinear || throw(ArgumentError("the equation system is not linear in the variables"))
    rows, columns = size(coefficients)
    A = Matrix{SymbolicNode}(undef, rows, columns)
    b = Vector{SymbolicNode}(undef, length(offsets))
    @inbounds for j in 1:columns, i in 1:rows
        A[i, j] = unwrap(coefficients[i, j])
    end
    @inbounds for i in eachindex(offsets)
        b[i] = unwrap(-offsets[i])
    end
    return A, b
end

@inline function multiply_nodes(a::SymbolicNode, b::SymbolicNode)::SymbolicNode
    isequal(a, SYMBOLIC_ONE) && return b
    isequal(b, SYMBOLIC_ONE) && return a
    (isequal(a, SYMBOLIC_ZERO) || isequal(b, SYMBOLIC_ZERO)) && return SYMBOLIC_ZERO
    return a * b
end

@inline function scale_node_by_number(
    scale::SymbolicNode, @nospecialize(weight)
)::SymbolicNode
    is_one_value(weight) && return scale
    is_zero_value(weight) && return SYMBOLIC_ZERO
    isequal(scale, SYMBOLIC_ONE) && return constant_node(weight)
    isequal(scale, SYMBOLIC_NEG_ONE) && return negated_constant_node(weight)
    return scale * constant_node(weight)
end

@inline function negate_node(x::SymbolicNode)::SymbolicNode
    isequal(x, SYMBOLIC_ZERO) && return SYMBOLIC_ZERO
    isequal(x, SYMBOLIC_ONE) && return SYMBOLIC_NEG_ONE
    isequal(x, SYMBOLIC_NEG_ONE) && return SYMBOLIC_ONE
    return -x
end

@inline function push_row_term!(
    row_single::Vector{SymbolicNode},
    row_multi::Vector{Vector{SymbolicNode}},
    row_counts::Vector{Int},
    col::Int,
    term::SymbolicNode,
)
    isequal(term, SYMBOLIC_ZERO) && return nothing
    @inbounds c = row_counts[col]
    if c == 0
        @inbounds row_single[col] = term
        @inbounds row_counts[col] = 1
    elseif c == 1
        @inbounds bucket = row_multi[col]
        empty!(bucket)
        @inbounds push!(bucket, row_single[col], term)
        @inbounds row_counts[col] = 2
    else
        @inbounds push!(row_multi[col], term)
        @inbounds row_counts[col] = c + 1
    end
    return nothing
end

function extract_linear_terms!(
    row_single::Vector{SymbolicNode},
    row_multi::Vector{Vector{SymbolicNode}},
    row_counts::Vector{Int},
    node::SymbolicNode,
    scale::SymbolicNode,
    var_index::Dict{SymbolicNode,Int},
    rhs_col::Int,
)::Bool
    col = get(var_index, node, 0)
    if col != 0
        push_row_term!(row_single, row_multi, row_counts, col, scale)
        return true
    end
    return @match node begin
        BSImpl.Const(;) || BSImpl.Sym(;) => begin
            push_row_term!(
                row_single,
                row_multi,
                row_counts,
                rhs_col,
                multiply_nodes(negate_node(scale), node),
            )
            true
        end
        BSImpl.AddMul(; coeff, dict, variant) => if variant === AddMulVariant.ADD
            if !is_zero_value(coeff)
                push_row_term!(
                    row_single,
                    row_multi,
                    row_counts,
                    rhs_col,
                    scale_node_by_number(negate_node(scale), coeff),
                )
            end
            for (summand, weight) in dict
                sub_scale = scale_node_by_number(scale, weight)
                extract_linear_terms!(
                    row_single,
                    row_multi,
                    row_counts,
                    summand,
                    sub_scale,
                    var_index,
                    rhs_col,
                ) || return false
            end
            true
        else
            has_var = false
            var_base = SYMBOLIC_ZERO
            var_exp_is_one = false
            for (base, exponent) in dict
                contains_variable(base, var_index) || continue
                has_var && return false
                has_var = true
                var_base = base
                var_exp_is_one = is_one_value(exponent)
            end
            if !has_var
                push_row_term!(
                    row_single,
                    row_multi,
                    row_counts,
                    rhs_col,
                    multiply_nodes(negate_node(scale), node),
                )
                return true
            end
            var_exp_is_one || return false
            n_other = length(dict) - 1
            scaled = scale_node_by_number(scale, coeff)
            other_scale = if n_other == 0
                scaled
            elseif n_other == 1
                ofac = SYMBOLIC_ONE
                for (base, exponent) in dict
                    base === var_base && continue
                    ofac = is_one_value(exponent) ? base : base^constant_node(exponent)
                    break
                end
                multiply_nodes(scaled, ofac)
            else
                factors = SymbolicNode[]
                sizehint!(factors, n_other + 1)
                isequal(scaled, SYMBOLIC_ONE) || push!(factors, scaled)
                for (base, exponent) in dict
                    base === var_base && continue
                    push!(
                        factors,
                        if is_one_value(exponent)
                            base
                        else
                            base^constant_node(exponent)
                        end,
                    )
                end
                length(factors) == 1 ? factors[1] : mul_worker(NUM_VARTYPE, factors)
            end
            extract_linear_terms!(
                row_single,
                row_multi,
                row_counts,
                var_base,
                other_scale,
                var_index,
                rhs_col,
            )
        end
        BSImpl.Div(; num, den) => begin
            contains_variable(den, var_index) && return false
            if !contains_variable(num, var_index)
                push_row_term!(
                    row_single,
                    row_multi,
                    row_counts,
                    rhs_col,
                    multiply_nodes(negate_node(scale), node),
                )
                return true
            end
            extract_linear_terms!(
                row_single, row_multi, row_counts, num, scale / den, var_index, rhs_col
            )
        end
        BSImpl.Term(;) => begin
            contains_variable(node, var_index) && return false
            push_row_term!(
                row_single,
                row_multi,
                row_counts,
                rhs_col,
                multiply_nodes(negate_node(scale), node),
            )
            true
        end
        _ => false
    end
end

function extract_linear_system(equations, variables)
    rows = length(equations)
    columns = length(variables)
    var_index = Dict{SymbolicNode,Int}()
    sizehint!(var_index, columns)
    for (col, v) in enumerate(variables)
        u = unwrap(v)
        u isa SymbolicNode || return fallback_linear_expansion(equations, variables)
        var_index[u] = col
    end
    length(var_index) == columns || return fallback_linear_expansion(equations, variables)

    rhs_col = columns + 1
    A = Matrix{SymbolicNode}(undef, rows, columns)
    b = Vector{SymbolicNode}(undef, rows)
    row_single = Vector{SymbolicNode}(undef, rhs_col)
    row_multi = [SymbolicNode[] for _ in 1:rhs_col]
    row_counts = zeros(Int, rhs_col)

    @inbounds for row in 1:rows
        fill!(row_counts, 0)
        eq = equations[row]
        ok = if eq isa Equation
            lhs = unwrap(eq.lhs)
            rhs = unwrap(eq.rhs)
            lhs isa SymbolicNode &&
                rhs isa SymbolicNode &&
                extract_linear_terms!(
                    row_single,
                    row_multi,
                    row_counts,
                    lhs,
                    SYMBOLIC_ONE,
                    var_index,
                    rhs_col,
                ) &&
                extract_linear_terms!(
                    row_single,
                    row_multi,
                    row_counts,
                    rhs,
                    SYMBOLIC_NEG_ONE,
                    var_index,
                    rhs_col,
                )
        else
            u = unwrap(eq)
            u isa SymbolicNode && extract_linear_terms!(
                row_single,
                row_multi,
                row_counts,
                u,
                SYMBOLIC_ONE,
                var_index,
                rhs_col,
            )
        end
        ok || return fallback_linear_expansion(equations, variables)
        for col in 1:columns
            c = row_counts[col]
            A[row, col] = if c == 0
                SYMBOLIC_ZERO
            elseif c == 1
                row_single[col]
            else
                add_worker(NUM_VARTYPE, copy(row_multi[col]))
            end
        end
        rc = row_counts[rhs_col]
        b[row] = if rc == 0
            SYMBOLIC_ZERO
        elseif rc == 1
            row_single[rhs_col]
        else
            add_worker(NUM_VARTYPE, copy(row_multi[rhs_col]))
        end
    end
    return A, b
end

function simplify_linear_solution!(
    solution::AbstractArray{Num}, denominator_cache::Dict{SymbolicNode,SymbolicNode}
)
    @inbounds for i in eachindex(solution)
        s = unwrap(solution[i])::SymbolicNode
        solution[i] = @match s begin
            BSImpl.Div(; num, den) => begin
                num2 = collapse_pythagorean(num)
                den2 = get!(denominator_cache, den) do
                    d1 = collapse_pythagorean(den)
                    return trig_complexity(d1) >= 2 ? unwrap(trig_reduce(Num(d1))) : d1
                end
                if isequal(den2, SYMBOLIC_ONE)
                    Num(num2)
                elseif num2 === num && den2 === den
                    Num(s)
                else
                    Num(num2 / den2)
                end
            end
            _ => Num(collapse_pythagorean(s))
        end
    end
    return solution
end

"""
    solve_linear_system(equations, variables)

Solve the linear system `equations` for `variables`, the kernel behind every `rearrange!`.

The solve is [`fraction_free_linear_solve`](@ref). SymbolicUtils 4 leaves
`cos(x)^2 + sin(x)^2` standing, and these solutions carry the coefficient determinant in
their denominator, so the Pythagorean identity is collapsed in both numerator and
denominator. Without it the expressions grow every time a system is rearranged.
"""
function solve_linear_system(equations, variables)
    solution = fraction_free_linear_solve(equations, variables)
    return simplify_linear_solution!(solution, Dict{SymbolicNode,SymbolicNode}())
end

"""
Solve `A * x = b` together with `A * X = extra_rhs` using a single linear extraction,
block decomposition, Bareiss elimination, and shared denominator simplification cache.
"""
function solve_linear_system(equations, variables, extra_rhs::AbstractMatrix{Num})
    coefficients, right_hand_side = extract_linear_system(equations, variables)
    rows = length(right_hand_side)
    size(extra_rhs, 1) == rows ||
        throw(DimensionMismatch("extra_rhs has $(size(extra_rhs, 1)) rows, expected $rows"))
    extra_cols = size(extra_rhs, 2)
    rhs_matrix = Matrix{SymbolicNode}(undef, rows, 1 + extra_cols)
    @inbounds for r in 1:rows
        rhs_matrix[r, 1] = right_hand_side[r]
    end
    @inbounds for col in 1:extra_cols, r in 1:rows
        rhs_matrix[r, 1 + col] = unwrap(extra_rhs[r, col])
    end
    combined = solve_linear_blocks(coefficients, rhs_matrix)
    simplify_linear_solution!(combined, Dict{SymbolicNode,SymbolicNode}())
    return combined[:, 1], combined[:, 2:(1 + extra_cols)]
end

"Is `entry` zero on its face, so the row and column it joins are unrelated?"
is_structural_zero(entry::Num) = is_structural_zero(unwrap(entry))
is_structural_zero(entry::SymbolicNode) = isequal(entry, SYMBOLIC_ZERO)

"""
Split a system into the independent subsystems its sparsity pattern allows.

The coefficient matrix of an `n`-harmonic ansatz is `n` uncoupled `2×2` blocks. Solving it
whole is worse than wasteful: a Bareiss entry carries the determinant of everything
eliminated so far, so the solution comes out over the determinant of the full matrix rather
than the one block determinant that survives.

Blocks are the connected components of the bipartite graph joining row `r` to column `c`
where the coefficient is not [`is_structural_zero`](@ref). Returns `(rows, columns)` index
pairs. A system with one component, or with an unbalanced one (structurally singular, left
to the elimination to reject), is returned whole as a single block.
"""
function system_blocks(coefficients::AbstractMatrix)
    n = size(coefficients, 1)
    n <= 1 && return [(collect(1:n), collect(1:n))]
    parent = collect(1:(2n))
    for column in 1:n, row in 1:n
        is_structural_zero(coefficients[row, column]) && continue
        row_root = union_find_root!(parent, row)
        column_root = union_find_root!(parent, n + column)
        row_root == column_root || (parent[row_root] = column_root)
    end

    block_of_root = Dict{Int,Int}()
    block_rows = Vector{Int}[]
    for row in 1:n
        block = get!(block_of_root, union_find_root!(parent, row)) do
            push!(block_rows, Int[])
            return length(block_rows)
        end
        push!(block_rows[block], row)
    end
    length(block_rows) > 1 || return [(collect(1:n), collect(1:n))]

    block_columns = [Int[] for _ in block_rows]
    for column in 1:n
        block = get(block_of_root, union_find_root!(parent, n + column), 0)
        iszero(block) && return [(collect(1:n), collect(1:n))]
        push!(block_columns[block], column)
    end
    for i in eachindex(block_rows, block_columns)
        length(block_rows[i]) == length(block_columns[i]) ||
            return [(collect(1:n), collect(1:n))]
    end

    return collect(zip(block_rows, block_columns))
end

"Root of `index` in the union-find forest `parent`, compressing the path on the way."
function union_find_root!(parent::Vector{Int}, index::Int)
    root = index
    while parent[root] != root
        root = parent[root]
    end
    while parent[index] != root
        parent[index], index = root, parent[index]
    end
    return root
end

@noinline function bareiss_solve_bigint(
    atoms::AtomTable, coefficients::AbstractMatrix, right_hand_side::AbstractVector
)::Vector{Num}
    return Base.invokelatest(
        bareiss_solve_typed, BigInt, atoms, coefficients, right_hand_side
    )::Vector{Num}
end

@noinline function bareiss_solve_matrix_bigint(
    atoms::AtomTable, coefficients::AbstractMatrix, right_hand_sides::AbstractMatrix
)::Matrix{Num}
    return Base.invokelatest(
        bareiss_solve_matrix_typed, BigInt, atoms, coefficients, right_hand_sides
    )::Matrix{Num}
end

"Solve one block `coefficients * x = right_hand_side` by Bareiss-Jordan elimination."
function bareiss_solve(coefficients::AbstractMatrix, right_hand_side::AbstractVector)
    atoms = AtomTable()
    foreach(entry -> collect_atoms!(atoms, entry), coefficients)
    foreach(entry -> collect_atoms!(atoms, entry), right_hand_side)
    try
        return bareiss_solve_typed(Int128, atoms, coefficients, right_hand_side)
    catch e
        e isa OverflowError || rethrow()
        return bareiss_solve_bigint(atoms, coefficients, right_hand_side)
    end
end

"Solve one block `coefficients * X = right_hand_sides` by Bareiss-Jordan elimination."
function bareiss_solve_matrix(
    coefficients::AbstractMatrix, right_hand_sides::AbstractMatrix
)
    atoms = AtomTable()
    foreach(entry -> collect_atoms!(atoms, entry), coefficients)
    foreach(entry -> collect_atoms!(atoms, entry), right_hand_sides)
    try
        return bareiss_solve_matrix_typed(Int128, atoms, coefficients, right_hand_sides)
    catch e
        e isa OverflowError || rethrow()
        return bareiss_solve_matrix_bigint(atoms, coefficients, right_hand_sides)
    end
end

function bareiss_solve_typed(
    ::Type{C},
    atoms::AtomTable,
    coefficients::AbstractMatrix,
    right_hand_side::AbstractVector,
) where {C<:Integer}
    sol = bareiss_solve_matrix_typed(C, atoms, coefficients, reshape(right_hand_side, :, 1))
    return vec(sol)
end

function bareiss_solve_matrix_typed(
    ::Type{C},
    atoms::AtomTable,
    coefficients::AbstractMatrix,
    right_hand_sides::AbstractMatrix,
) where {C<:Integer}
    n = size(coefficients, 1)
    nrhs = size(right_hand_sides, 2)
    ncols = n + nrhs
    ws = PolynomialWorkspace{C}(length(atoms.atoms))
    augmented = Matrix{SparsePolynomial{C}}(undef, n, ncols)
    row_dens = Vector{C}(undef, ncols)
    for row in 1:n
        L = one(C)
        for column in 1:n
            p, d = to_ring_fraction(C, atoms, coefficients[row, column], ws)
            augmented[row, column] = p
            row_dens[column] = d
            L = checked_ring_lcm(L, d)
        end
        for col in 1:nrhs
            p, d = to_ring_fraction(C, atoms, right_hand_sides[row, col], ws)
            augmented[row, n + col] = p
            row_dens[n + col] = d
            L = checked_ring_lcm(L, d)
        end
        if !isone(L)
            for column in 1:ncols
                s = div(L, row_dens[column])
                isone(s) || (augmented[row, column] = poly_scale(augmented[row, column], s))
            end
        end
    end

    solution = Matrix{Num}(undef, n, nrhs)
    if n == 1
        den = augmented[1, 1]
        iszero(den) && throw(LinearAlgebra.SingularException(1))
        return readout_block!(solution, @view(augmented[:, 2:ncols]), den, atoms)
    elseif n == 2
        a11, a12 = augmented[1, 1], augmented[1, 2]
        a21, a22 = augmented[2, 1], augmented[2, 2]
        det = poly_sub(
            bareiss_product(a11, a22, 1, 2, ws), bareiss_product(a12, a21, 1, 2, ws)
        )
        iszero(det) && throw(LinearAlgebra.SingularException(2))
        numerators = Matrix{SparsePolynomial{C}}(undef, 2, nrhs)
        for col in 1:nrhs
            b1, b2 = augmented[1, 2 + col], augmented[2, 2 + col]
            numerators[1, col] = poly_sub(
                bareiss_product(b1, a22, 1, 2, ws), bareiss_product(a12, b2, 1, 2, ws)
            )
            numerators[2, col] = poly_sub(
                bareiss_product(a11, b2, 1, 2, ws), bareiss_product(b1, a21, 1, 2, ws)
            )
        end
        return readout_block!(solution, numerators, det, atoms)
    end

    det = bareiss_jordan!(augmented, ws)
    return readout_block!(solution, @view(augmented[:, (n + 1):ncols]), det, atoms)
end

"""
Bring the augmented matrix `[A | B]` to diagonal form in place by fraction-free
Gauss-Jordan elimination, returning the common determinant `det(A)`.

Columns `1:pivot_index` are never read after step `pivot_index`, so only columns
`(pivot_index + 1):ncols` are updated. At completion columns `(n + 1):ncols` hold
`det(A) * X` and the final pivot is `det(A)`. Each step divides by the previous pivot,
which Sylvester's identity guarantees to be exact, so the entries stay polynomials.
"""
function bareiss_jordan!(
    augmented::Matrix{SparsePolynomial{C}},
    ws::PolynomialWorkspace{C}=PolynomialWorkspace{C}(augmented[1, 1].num_variables),
) where {C<:Integer}
    n = size(augmented, 1)
    ncols = size(augmented, 2)
    m = augmented[1, 1].num_variables
    previous_pivot = poly_const(C, m, one(C))
    for pivot_index in 1:n
        pivot_row = bareiss_pivot_row(augmented, pivot_index)
        iszero(augmented[pivot_row, pivot_index]) &&
            throw(LinearAlgebra.SingularException(pivot_index))
        if pivot_row != pivot_index
            for column in pivot_index:ncols
                augmented[pivot_index, column], augmented[pivot_row, column] = augmented[
                    pivot_row, column
                ],
                augmented[pivot_index, column]
            end
        end

        pivot = augmented[pivot_index, pivot_index]
        for row in 1:n
            row == pivot_index && continue
            factor = augmented[row, pivot_index]
            factor_is_zero = iszero(factor)
            for column in (pivot_index + 1):ncols
                lhs = bareiss_product(pivot, augmented[row, column], pivot_index, n, ws)
                numerator = if factor_is_zero
                    lhs
                else
                    poly_sub(
                        lhs,
                        bareiss_product(
                            factor, augmented[pivot_index, column], pivot_index, n, ws
                        ),
                    )
                end
                entry = poly_div_exact(numerator, previous_pivot, ws)
                length(entry) > BAREISS_TERM_BUDGET && throw(
                    BareissTooLarge(
                        "Bareiss entry reached $(length(entry)) terms at pivot " *
                        "$(pivot_index) of $(n), over the $(BAREISS_TERM_BUDGET) term budget",
                    ),
                )
                augmented[row, column] = entry
            end
        end
        previous_pivot = pivot
    end
    return previous_pivot
end

"""
Row at or below `pivot_index` whose entry in column `pivot_index` has the fewest terms, so the
products that follow stay small. Every candidate is zero when the matrix is singular, and
the row returned then holds a zero.
"""
function bareiss_pivot_row(
    augmented::Matrix{SparsePolynomial{C}}, pivot_index::Int
) where {C<:Integer}
    best_row = pivot_index
    best_size = typemax(Int)
    for row in pivot_index:size(augmented, 1)
        candidate = augmented[row, pivot_index]
        iszero(candidate) && continue
        if length(candidate) < best_size
            best_row = row
            best_size = length(candidate)
        end
    end
    return best_row
end

"Multiply two Bareiss entries, refusing products predicted to be unmanageably wide."
function bareiss_product(
    left::SparsePolynomial{C},
    right::SparsePolynomial{C},
    pivot_index::Int,
    n::Int,
    ws::PolynomialWorkspace{C}=PolynomialWorkspace{C}(left.num_variables),
) where {C<:Integer}
    predicted = length(left) * length(right)
    predicted > BAREISS_PRODUCT_BUDGET && throw(
        BareissTooLarge(
            "Bareiss product predicted at $(predicted) terms at pivot $(pivot_index) of " *
            "$(n), over the $(BAREISS_PRODUCT_BUDGET) term product budget",
        ),
    )
    return poly_mul(left, right, ws)
end
