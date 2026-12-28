_sort_solutions(solutions::Solutions(T), ::NoSorting, ::Bool) where {T} = solutions
function _sort_solutions(
    solutions::Array{PhysicalPointSolutions,D}, ::NoSorting, ::Bool
) where {D}
    return solutions
end
function _sort_solutions(
    solutions::Solutions(T), method::AbstractSorting, show_progress::Bool
) where {T}
    l = ndims(solutions)
    l == 1 && return sort_1D(solutions; show_progress)
    l == 2 && return sort_2D(solutions, method; show_progress)
    return error("do not know how to solve solution which are not 1D or 2D")
end

function _sort_solutions(
    solutions::Array{PhysicalPointSolutions,D}, method::AbstractSorting, show_progress::Bool
) where {D}
    D == 1 && return _sort_physical_1D(solutions; show_progress)
    D == 2 && return _sort_physical_2D(solutions, method; show_progress)
    return error("do not know how to sort physical solutions with dimension $D")
end

"""
    $(TYPEDSIGNATURES)

Sort `solutions` into continuous branches using `method` ([`NearestSorting()`](@ref),
[`HilbertSorting()`](@ref), or [`NoSorting()`](@ref)).
"""
function sort_solutions(
    solutions::Solutions(T),
    method::AbstractSorting=NearestSorting();
    show_progress::Bool=true,
) where {T}
    return _sort_solutions(solutions, method, show_progress)
end

function sort_solutions(
    solutions::Array{PhysicalPointSolutions,D},
    method::AbstractSorting=NearestSorting();
    show_progress::Bool=true,
) where {D}
    return _sort_solutions(solutions, method, show_progress)
end

_sort_solutions!(res::Result, ::NoSorting, ::Bool) = res.solutions
function _sort_solutions!(res::Result, method::AbstractSorting, show_progress::Bool)
    return res.solutions .= _sort_solutions(res.solutions, method, show_progress)
end

"""
    $(TYPEDSIGNATURES)

Sort the solutions in `res` in-place according to `method` ([`NearestSorting()`](@ref),
[`HilbertSorting()`](@ref), or [`NoSorting()`](@ref)).
"""
function sort_solutions!(
    res::Result, method::AbstractSorting=NearestSorting(); show_progress::Bool=true
)
    return _sort_solutions!(res, method, show_progress)
end

#####
# SOLUTION SORTING
###

"Removes specified rows and columns from the matrix `M`."
function remove_rows_columns(M::Matrix, rows::Vector{Int}, cols::Vector{Int})
    a, b = size(M)
    return M[[!in(i, rows) for i in 1:a], [!in(j, cols) for j in 1:b]]
end

remove_rows_columns(M, row::Int, col::Int) = remove_rows_columns(M, [row], [col])
function remove_rows_columns(M, pairs::Vector{CartesianIndex{2}})
    return remove_rows_columns(M, getindex.(pairs, 1), getindex.(pairs, 2))
end
remove_rows_columns(M, pair::CartesianIndex{2}) = remove_rows_columns(M, pair[1], pair[2])

"Checks if the array contains any element more than once."
is_repetitive(array) = length(unique(array)) !== length(array)

"Given two sets of solutions, returns a matrix of Euclidean distances between them."
function get_distance_matrix(
    ref::Vector{SteadyState(T)}, to_sort::Vector{SteadyState(T)}
) where {T}
    n = length(to_sort)
    length(ref) != n && error("trying to align two solutions of unequal length!")
    distances = Matrix{Float64}(undef, n, n)
    @inbounds for k in 1:n
        tk = to_sort[k]
        for j in 1:n
            distances[j, k] = sqrt(_sq_dist(ref[j], tk))
        end
    end
    return distances
end

"Match each solution from to_sort to a closest partner from refs"
function get_distance_matrix(refs::Solutions(T), to_sort::Vector{SteadyState(T)}) where {T}
    distances = map(ref -> get_distance_matrix(ref, to_sort), refs)
    lowest_distances = similar(distances[1])
    for idx in CartesianIndices(lowest_distances)
        lowest_distances[idx] = minimum(x[idx] for x in distances)
    end
    return lowest_distances
end

"Matches each solution from `to_sort` to the closest solution in `reference`."
function align_pair(reference, to_sort::Vector{SteadyState(T)}) where {T}
    distances = get_distance_matrix(reference, to_sort)
    n = length(to_sort)
    sorted_cartesians = CartesianIndices(distances)[sortperm(vec(distances))]

    matched = falses(n)
    matched_ref = falses(n)

    sorted = Vector{CartesianIndex}(undef, n)

    for idx in sorted_cartesians
        j, k = idx[1], idx[2]
        if !matched[k] && !matched_ref[j]
            matched[k] = true
            matched_ref[j] = true
            sorted[j] = idx
        end
    end

    return sorted
end

function _sq_dist(a::AbstractVector, b::AbstractVector)
    s = 0.0
    @inbounds for idx in eachindex(a, b)
        d = a[idx] - b[idx]
        s += abs2(d)
    end
    return isnan(s) ? Inf : s
end

function _fill_sq_distances!(
    dist_buf::Matrix{Float64}, ref::Vector{SteadyState(T)}, to_sort::Vector{SteadyState(T)}
) where {T}
    n = length(to_sort)
    length(ref) != n && error("trying to align two solutions of unequal length!")
    @inbounds for k in 1:n
        tk = to_sort[k]
        for j in 1:n
            dist_buf[j, k] = _sq_dist(ref[j], tk)
        end
    end
    return dist_buf
end

function _min_sq_distances!(
    dist_buf::Matrix{Float64}, ref::Vector{SteadyState(T)}, to_sort::Vector{SteadyState(T)}
) where {T}
    n = length(to_sort)
    length(ref) != n && error("trying to align two solutions of unequal length!")
    @inbounds for k in 1:n
        tk = to_sort[k]
        for j in 1:n
            d = _sq_dist(ref[j], tk)
            if d < dist_buf[j, k]
                dist_buf[j, k] = d
            end
        end
    end
    return dist_buf
end

function _align_from_distances!(
    order::Vector{Int},
    dist_buf::Matrix{Float64},
    best_col::Vector{Int},
    best_val::Vector{Float64},
    matched::BitVector,
    matched_ref::BitVector,
)
    n = length(order)
    fill!(matched, false)
    fill!(matched_ref, false)
    # Initial row minima in one pass
    @inbounds for j in 1:n
        bv = Inf
        bc = 1
        for k in 1:n
            v = dist_buf[j, k]
            if v < bv
                bv = v
                bc = k
            end
        end
        best_val[j] = bv
        best_col[j] = bc
    end

    # Exact global-minimum greedy matching in O(n^2) without sorting n^2 entries:
    # the global minimum unmatched entry (j*, k*) is always the minimum of best_val.
    @inbounds for _ in 1:n
        min_v = Inf
        min_j = 0
        for j in 1:n
            if !matched_ref[j]
                v = best_val[j]
                if v < min_v || min_j == 0
                    min_v = v
                    min_j = j
                end
            end
        end
        k_star = best_col[min_j]
        # Handle all-Inf remaining entries cleanly
        if matched[k_star]
            for k in 1:n
                if !matched[k]
                    k_star = k
                    break
                end
            end
        end
        matched_ref[min_j] = true
        matched[k_star] = true
        order[min_j] = k_star

        # Recompute row minimum only for unmatched rows that pointed to k_star
        for j in 1:n
            if !matched_ref[j] && best_col[j] == k_star
                bv = Inf
                bc = 0
                for k in 1:n
                    if !matched[k]
                        v = dist_buf[j, k]
                        if v < bv || bc == 0
                            bv = v
                            bc = k
                        end
                    end
                end
                best_val[j] = bv
                best_col[j] = bc
            end
        end
    end
    return order
end

const _KDTREE_SORT_THRESHOLD = 64

function _pack_real_point!(buf::Vector{Float64}, v::AbstractVector{<:Complex})
    @inbounds for i in eachindex(v)
        buf[2i - 1] = Float64(real(v[i]))
        buf[2i] = Float64(imag(v[i]))
    end
    return buf
end

function _pack_real_point!(buf::Vector{Float64}, v::AbstractVector{<:Real})
    @inbounds for i in eachindex(v)
        buf[i] = Float64(v[i])
    end
    return buf
end

function _pack_real_matrix(sols::Vector{SteadyState(T)}, idxs::Vector{Int}) where {T}
    nvars = length(sols[idxs[1]])
    dim = T <: Complex ? 2 * nvars : nvars
    M = Matrix{Float64}(undef, dim, length(idxs))
    @inbounds for (col, b) in enumerate(idxs)
        v = sols[b]
        if T <: Complex
            for i in 1:nvars
                M[2i - 1, col] = Float64(real(v[i]))
                M[2i, col] = Float64(imag(v[i]))
            end
        else
            for i in 1:nvars
                M[i, col] = Float64(v[i])
            end
        end
    end
    return M
end

@noinline Base.@nospecializeinfer function _align_kdtree!(
    order::Vector{Int},
    @nospecialize(refs),
    @nospecialize(to_sort),
    best_col::Vector{Int},
    best_val::Vector{Float64},
    row_perm::Vector{Int},
    matched::BitVector,
    matched_ref::BitVector,
)::Vector{Int}
    n = length(to_sort)
    fin_to = Int[k for k in 1:n if all(isfinite, to_sort[k])]
    if isempty(fin_to)
        @inbounds for j in 1:n
            order[j] = j
        end
        return order
    end

    T_mat = _pack_real_matrix(to_sort, fin_to)
    tree = KDTree(T_mat)
    q_buf = Vector{Float64}(undef, size(T_mat, 1))

    fill!(best_val, Inf)
    fill!(best_col, 0)
    for ref in refs
        for j in 1:n
            rj = ref[j]
            all(isfinite, rj) || continue
            _pack_real_point!(q_buf, rj)
            k_loc, d = nn(tree, q_buf)
            if d < best_val[j]
                best_val[j] = d
                best_col[j] = fin_to[k_loc]
            end
        end
    end

    sortperm!(row_perm, best_val)
    fill!(matched, false)
    fill!(matched_ref, false)
    n_matched = 0
    @inbounds for j in row_perm
        k = best_col[j]
        if k > 0 && !matched[k]
            matched[k] = true
            matched_ref[j] = true
            order[j] = k
            n_matched += 1
        end
    end

    # Exact O(m^2) fallback on the small collided/unmatched subset
    m = n - n_matched
    if m == 1
        j0 = findfirst(!, matched_ref)
        k0 = findfirst(!, matched)
        order[j0] = k0
    elseif m > 1
        u_ref = Int[j for j in 1:n if !matched_ref[j]]
        u_col = Int[k for k in 1:n if !matched[k]]
        sub_dist = fill(Inf, m, m)
        for ref in refs
            @inbounds for (ck, k) in enumerate(u_col)
                tk = to_sort[k]
                for (rj, j) in enumerate(u_ref)
                    d = _sq_dist(ref[j], tk)
                    if d < sub_dist[rj, ck]
                        sub_dist[rj, ck] = d
                    end
                end
            end
        end
        sub_ord = Vector{Int}(undef, m)
        _align_from_distances!(
            sub_ord,
            sub_dist,
            Vector{Int}(undef, m),
            Vector{Float64}(undef, m),
            falses(m),
            falses(m),
        )
        @inbounds for (rj, j) in enumerate(u_ref)
            order[j] = u_col[sub_ord[rj]]
        end
    end
    return order
end

"Sorts 1D solutions according to the Euclidean norm."
function sort_1D(solns::Solutions(T); show_progress=true) where {T<:Number}
    sorted_solns = similar(solns) # preallocate
    # prefer real solution at first position
    sorted_solns[1] = sort(solns[1]; by=x -> abs.(imag(x)))

    n = length(solns[1])
    use_kdtree = n >= _KDTREE_SORT_THRESHOLD
    dist_buf = use_kdtree ? Matrix{Float64}(undef, 0, 0) : Matrix{Float64}(undef, n, n)
    best_col = Vector{Int}(undef, n)
    best_val = Vector{Float64}(undef, n)
    row_perm = Vector{Int}(undef, n)
    matched = falses(n)
    matched_ref = falses(n)
    order = Vector{Int}(undef, n)
    refs_buf = Vector{Vector{SteadyState(T)}}(undef, 1)

    bar = if show_progress
        Progress(length(solns); dt=1, desc="Ordering solutions into branches ...", barlen=50)
    else
        nothing
    end
    for i in 1:(length(solns) - 1)
        isnothing(bar) || ProgressMeter.next!(bar)
        if use_kdtree
            refs_buf[1] = sorted_solns[i]
            _align_kdtree!(
                order,
                refs_buf,
                solns[i + 1],
                best_col,
                best_val,
                row_perm,
                matched,
                matched_ref,
            )
        else
            _fill_sq_distances!(dist_buf, sorted_solns[i], solns[i + 1])
            _align_from_distances!(
                order, dist_buf, best_col, best_val, matched, matched_ref
            )
        end
        sorted_solns[i + 1] = solns[i + 1][order]
    end
    return sorted_solns
end

"""Get mapping between 2D indexes (parameter space) and a 1D Hilbert curve"""
function hilbert_indices(solns::AbstractMatrix)
    Lx, Ly = size(solns)
    mapping = Vector{Tuple{Int,Tuple{Int,Int}}}(undef, Lx * Ly)
    X = [0, 0]
    k = 0
    for j in 1:Ly
        for i in 1:Lx
            k += 1
            X[1] = i
            X[2] = j
            h = encode_hilbert(Simple2D(Int), X)
            mapping[k] = (h, (i, j))
        end
    end
    sort!(mapping; by=first)
    return Tuple{Int,Int}[el[2] for el in mapping]
end

"Generates a list of index pairs for a 2D array of solutions."
function naive_indices(solns::AbstractMatrix)
    Lx, Ly = size(solns)
    idx_pairs = Vector{Tuple{Int,Int}}(undef, Lx * Ly)
    k = 0
    for i in 1:Lx
        for j in 1:Ly
            k += 1
            idx_pairs[k] = (i, j)
        end
    end
    return idx_pairs
end

"Returns all neighbors of a point in a 2D grid, including diagonal ones."
function get_nn_2D(idx::Vector{Int}, Nx::Int, Ny::Int)
    x, y = idx[1], idx[2]
    neighbors = Vector{Int}[]
    for x2 in max(1, x - 1):min(Nx, x + 1)
        for y2 in max(1, y - 1):min(Ny, y + 1)
            (x != x2 || y != y2) && push!(neighbors, [x2, y2])
        end
    end
    return neighbors
end

_grid_indices(solns::AbstractMatrix, ::HilbertSorting) = hilbert_indices(solns)
_grid_indices(solns::AbstractMatrix, ::NearestSorting) = naive_indices(solns)

"""
    $(TYPEDSIGNATURES)

Sort 2D solutions according to `method` ([`NearestSorting()`](@ref) or
[`HilbertSorting()`](@ref)).
"""
function sort_2D(
    solns::Solutions(T), method::AbstractSorting=NearestSorting(); show_progress::Bool=true
) where {T}
    idx_pairs = _grid_indices(solns, method)

    Nx, Ny = size(solns)
    sorted_solns = similar(solns)
    visited = falses(Nx, Ny)
    # prefer real solution at first position
    i0, j0 = idx_pairs[1]
    sorted_solns[i0, j0] = sort(solns[i0, j0]; by=x -> abs.(imag(x)))
    visited[i0, j0] = true

    n = length(solns[1, 1])
    use_kdtree = n >= _KDTREE_SORT_THRESHOLD
    dist_buf = use_kdtree ? Matrix{Float64}(undef, 0, 0) : Matrix{Float64}(undef, n, n)
    best_col = Vector{Int}(undef, n)
    best_val = Vector{Float64}(undef, n)
    row_perm = Vector{Int}(undef, n)
    matched = falses(n)
    matched_ref = falses(n)
    order = Vector{Int}(undef, n)
    refs_buf = Vector{SteadyState(T)}[]

    bar = if show_progress
        Progress(
            length(idx_pairs);
            dt=1,
            desc="Ordering solutions into branches ...",
            barlen=50,
        )
    else
        nothing
    end
    for idx in 2:length(idx_pairs)
        isnothing(bar) || ProgressMeter.next!(bar)
        x, y = idx_pairs[idx]
        cur = solns[x, y]
        if use_kdtree
            empty!(refs_buf)
            for x2 in max(1, x - 1):min(Nx, x + 1), y2 in max(1, y - 1):min(Ny, y + 1)
                if (x2 != x || y2 != y) && visited[x2, y2]
                    push!(refs_buf, sorted_solns[x2, y2])
                end
            end
            _align_kdtree!(
                order, refs_buf, cur, best_col, best_val, row_perm, matched, matched_ref
            )
        else
            fill!(dist_buf, Inf)
            for x2 in max(1, x - 1):min(Nx, x + 1), y2 in max(1, y - 1):min(Ny, y + 1)
                if (x2 != x || y2 != y) && visited[x2, y2]
                    _min_sq_distances!(dist_buf, sorted_solns[x2, y2], cur)
                end
            end
            _align_from_distances!(
                order, dist_buf, best_col, best_val, matched, matched_ref
            )
        end
        sorted_solns[x, y] = cur[order]
        visited[x, y] = true
    end
    return sorted_solns
end

"Finds the order of solution branches based on the classification."
function find_branch_order(classification::Vector{BitVector})
    n_branches = length(classification[1])
    first_pos = Vector{Int}(undef, n_branches)
    n_active = 0
    for k in 1:n_branches
        pos = 0
        for (i, bv) in enumerate(classification)
            if bv[k]
                pos = i
                break
            end
        end
        first_pos[k] = pos
        pos > 0 && (n_active += 1)
    end
    active = Vector{Int}(undef, n_active)
    j = 0
    for k in 1:n_branches
        if first_pos[k] > 0
            j += 1
            active[j] = k
        end
    end
    sort!(active; by=k -> first_pos[k])
    return active
end

find_branch_order(classification) = collect(1:length(classification[1]))

"""
Orders the solution branches in `res` such that those classified positively by `classes`
are first.
"""
function order_branches!(res::Result, classes::Vector{String})
    for class in classes
        order_branches!(res, find_branch_order(res.classes[class]))
    end
end
order_branches!(res::Result, class::String) = order_branches!(res, [class])
function order_branches!(res::Result, order::Vector{Int})
    res.solutions .= _reorder_nested(res.solutions, order)
    for key in keys(res.classes)
        res.classes[key] = _reorder_nested(res.classes[key], order)
    end
end

function order_branches!(
    ::Result{D,Float64,P,F,Sp,Pr,Array{PhysicalPointSolutions,D}}, ::Vector{Int}
) where {D,P,F,Sp,Pr}
    return nothing
end

# ---------------------------------------------------------------------------
# Fold-safe real Float64 branch stitching for PhysicalPointSolutions
# ---------------------------------------------------------------------------

function _exact_col_sq_dist(X::Matrix{Float64}, i::Int, Y::Matrix{Float64}, j::Int)::Float64
    s = 0.0
    @inbounds for r in 1:size(X, 1)
        d = X[r, i] - Y[r, j]
        s += d * d
    end
    return s
end

@inline function _col_norm_sq(M::Matrix{Float64}, j::Int)::Float64
    s = 0.0
    @inbounds for r in 1:size(M, 1)
        v = M[r, j]
        s += v * v
    end
    return s
end

function _sq_dist_matrix_real(X::Matrix{Float64}, Y::Matrix{Float64})::Matrix{Float64}
    m = size(X, 2)
    n = size(Y, 2)
    D = Matrix{Float64}(undef, m, n)
    (m == 0 || n == 0) && return D
    if m >= 16 && n >= 16 && m <= 2000 && n <= 2000
        # BLAS-3 GEMM with cancellation guard: recompute exact sum-of-squares when D_ij is tiny
        mul!(D, transpose(X), Y)
        nx = Float64[_col_norm_sq(X, i) for i in 1:m]
        ny = Float64[_col_norm_sq(Y, j) for j in 1:n]
        @inbounds for j in 1:n
            nyj = ny[j]
            for i in 1:m
                scale = nx[i] + nyj
                dij = scale - 2.0 * D[i, j]
                D[i, j] =
                    (dij < 1e-8 * scale || dij < 0.0) ? _exact_col_sq_dist(X, i, Y, j) : dij
            end
        end
    else
        @inbounds for j in 1:n, i in 1:m
            D[i, j] = _exact_col_sq_dist(X, i, Y, j)
        end
    end
    return D
end

"""
Exact minimum-weight bipartite assignment for rectangular cost matrix `C` (m x n) with
optional unmatched edge cap `gate_sq` (implemented via augmenting paths, zero external deps).
Returns `match_col::Vector{Int}` of length `n` where `match_col[j]` is the matched row in `1:m`
or `0` if unmatched.
"""
function _min_weight_assign_gated(C::Matrix{Float64}, gate_sq::Float64)::Vector{Int}
    m, n = size(C)
    match_col = zeros(Int, n)
    (m == 0 || n == 0) && return match_col
    if m == n && isinf(gate_sq) && m <= 64
        p = _hungarian_square(C)
        @inbounds for j in 1:n
            i = p[j]
            if 1 <= i <= m && isfinite(C[i, j])
                match_col[j] = i
            end
        end
        return match_col
    end
    # Pad to square (m + n) for exact maximum-cardinality, minimum-weight gated assignment:
    # every skipped node pays `big = (min(m, n) + 1) * cap` (> sum of all valid edges),
    # while invalid edges (>= gate_sq) pay `3 * big` (> 2 * big for skipping both endpoints).
    sz = m + n
    if sz <= 64
        cap = if isfinite(gate_sq)
            max(gate_sq, 1.0)
        else
            max(1.0, 2.0 * maximum(x -> isfinite(x) ? x : 0.0, C; init=1.0))
        end
        big_cost = (min(m, n) + 1) * cap
        invalid_cost = 3.0 * big_cost
        A = Matrix{Float64}(undef, sz, sz)
        @inbounds for j in 1:sz, i in 1:sz
            if i <= m && j <= n
                c = C[i, j]
                A[i, j] = (isfinite(c) && c < gate_sq) ? c : invalid_cost
            elseif i <= m && j > n
                A[i, j] = big_cost
            elseif i > m && j <= n
                A[i, j] = big_cost
            else
                A[i, j] = 0.0
            end
        end
        p = _hungarian_square(A)
        @inbounds for j in 1:n
            i = p[j]
            if 1 <= i <= m && isfinite(C[i, j]) && C[i, j] < gate_sq
                match_col[j] = i
            end
        end
        return match_col
    end
    # Greedy global-min fallback for large unmatched remainder
    used_r = falses(m)
    used_c = falses(n)
    pairs_list = Tuple{Float64,Int,Int}[]
    @inbounds for j in 1:n, i in 1:m
        c = C[i, j]
        c < gate_sq && push!(pairs_list, (c, i, j))
    end
    sort!(pairs_list; by=first)
    @inbounds for (_, i, j) in pairs_list
        if !used_r[i] && !used_c[j]
            used_r[i] = true
            used_c[j] = true
            match_col[j] = i
        end
    end
    return match_col
end

"""
Exact O(N^3) shortest-augmenting-path (Hungarian) assignment on an N x N Float64 cost matrix.
Returns `p[j] = i` (matched row for each column `j in 1:N`).
"""
function _hungarian_square(A::Matrix{Float64})::Vector{Int}
    N = size(A, 1)
    u = zeros(Float64, N + 1)
    v = zeros(Float64, N + 1)
    p = zeros(Int, N + 1)
    way = zeros(Int, N + 1)
    minv = Vector{Float64}(undef, N + 1)
    used = falses(N + 1)
    @inbounds for i in 1:N
        p[1] = i
        j0 = 1
        fill!(minv, Inf)
        fill!(used, false)
        while true
            used[j0] = true
            i0 = p[j0]
            delta = Inf
            j1 = 0
            for j in 2:(N + 1)
                if !used[j]
                    cur = A[i0, j - 1] - u[i0] - v[j]
                    if cur < minv[j]
                        minv[j] = cur
                        way[j] = j0
                    end
                    if minv[j] < delta
                        delta = minv[j]
                        j1 = j
                    end
                end
            end
            j1 == 0 && break
            for j in 1:(N + 1)
                if used[j]
                    u[p[j]] += delta
                    v[j] -= delta
                else
                    minv[j] -= delta
                end
            end
            j0 = j1
            p[j0] == 0 && break
        end
        while true
            j1 = way[j0]
            p[j0] = p[j1]
            j0 = j1
            j0 == 1 && break
        end
    end
    out = Vector{Int}(undef, N)
    @inbounds for j in 1:N
        out[j] = p[j + 1]
    end
    return out
end

function _match_physical_pair(
    prev_data::Matrix{Float64},
    prev_bids::Vector{Int},
    cur::PhysicalPointSolutions,
    next_bid::Int,
)::Tuple{PhysicalPointSolutions,Int}
    m = size(prev_data, 2)
    n = size(cur.data, 2)
    if n == 0
        return PhysicalPointSolutions(cur.data, Int[], copy(cur.orbit_sizes)), next_bid
    end
    if m == 0
        bids = collect(next_bid:(next_bid + n - 1))
        return PhysicalPointSolutions(copy(cur.data), bids, copy(cur.orbit_sizes)),
        next_bid + n
    end

    D = _sq_dist_matrix_real(prev_data, cur.data)
    # Single pass over D computes both column minima (for adaptive fold gate) and column argmins
    col_mins = Vector{Float64}(undef, n)
    col_nn = zeros(Int, n)
    @inbounds for j in 1:n
        best = Inf
        bi = 0
        for i in 1:m
            d = D[i, j]
            if d < best
                best = d
                bi = i
            end
        end
        col_mins[j] = best
        col_nn[j] = bi
    end
    med_sq = sort(col_mins)[cld(n, 2)]
    max_norm_sq = maximum(j -> _col_norm_sq(cur.data, j), 1:n; init=1.0)
    gate_sq = m == n ? Inf : max(25.0 * med_sq, 0.25 * max(1.0, max_norm_sq), 1.0)

    match_col = if m + n <= 64
        _min_weight_assign_gated(D, gate_sq)
    else
        mc = zeros(Int, n)
        # Mutual nearest-neighbor fast pass (reuses col_nn from above)
        row_nn = zeros(Int, m)
        @inbounds for i in 1:m
            best = Inf
            bj = 0
            for j in 1:n
                d = D[i, j]
                if d < best
                    best = d
                    bj = j
                end
            end
            row_nn[i] = bj
        end
        used_r = falses(m)
        used_c = falses(n)
        @inbounds for j in 1:n
            i = col_nn[j]
            if i > 0 && row_nn[i] == j && D[i, j] < gate_sq
                mc[j] = i
                used_r[i] = true
                used_c[j] = true
            end
        end
        u_r = Int[i for i in 1:m if !used_r[i]]
        u_c = Int[j for j in 1:n if !used_c[j]]
        if !isempty(u_r) && !isempty(u_c)
            sub_m = _min_weight_assign_gated(D[u_r, u_c], gate_sq)
            @inbounds for (cj, j) in enumerate(u_c)
                ri = sub_m[cj]
                ri > 0 && (mc[j] = u_r[ri])
            end
        end
        mc
    end

    bids = Vector{Int}(undef, n)
    cur_next = next_bid
    @inbounds for j in 1:n
        i = match_col[j]
        if i > 0
            bids[j] = prev_bids[i]
        else
            bids[j] = cur_next
            cur_next += 1
        end
    end
    perm = sortperm(bids)
    sorted_bids = bids[perm]
    sorted_data = cur.data[:, perm]
    sorted_orbits = isempty(cur.orbit_sizes) ? Int[] : cur.orbit_sizes[perm]
    return PhysicalPointSolutions(sorted_data, sorted_bids, sorted_orbits), cur_next
end

function _sort_physical_1D(
    solns::Vector{PhysicalPointSolutions}; show_progress::Bool=true
)::Vector{PhysicalPointSolutions}
    K = length(solns)
    K == 0 && return solns
    out = Vector{PhysicalPointSolutions}(undef, K)
    first_ps = solns[1]
    n0 = length(first_ps)
    first_bids = collect(1:n0)
    out[1] = PhysicalPointSolutions(
        copy(first_ps.data), first_bids, copy(first_ps.orbit_sizes)
    )
    next_bid = n0 + 1

    bar = if show_progress && K > 1
        Progress(K; dt=1, desc="Ordering physical branches ...", barlen=50)
    else
        nothing
    end
    for k in 2:K
        isnothing(bar) || ProgressMeter.next!(bar)
        prev = out[k - 1]
        out[k], next_bid = _match_physical_pair(
            prev.data, prev.branch_ids, solns[k], next_bid
        )
    end
    return out
end

function _sort_physical_2D(
    solns::Matrix{PhysicalPointSolutions},
    method::AbstractSorting=NearestSorting();
    show_progress::Bool=true,
)::Matrix{PhysicalPointSolutions}
    Nx, Ny = size(solns)
    out = Matrix{PhysicalPointSolutions}(undef, Nx, Ny)
    isempty(solns) && return out
    idx_pairs = _grid_indices(solns, method)
    visited = falses(Nx, Ny)
    i0, j0 = idx_pairs[1]
    ps0 = solns[i0, j0]
    n0 = length(ps0)
    out[i0, j0] = PhysicalPointSolutions(
        copy(ps0.data), collect(1:n0), copy(ps0.orbit_sizes)
    )
    visited[i0, j0] = true
    next_bid = n0 + 1

    bar = if show_progress && length(idx_pairs) > 1
        Progress(length(idx_pairs); dt=1, desc="Ordering physical branches ...", barlen=50)
    else
        nothing
    end
    for idx in 2:length(idx_pairs)
        isnothing(bar) || ProgressMeter.next!(bar)
        x, y = idx_pairs[idx]
        # Pick the visited neighbor with the most solutions (or first visited) as anchor
        best_nx, best_ny = 0, 0
        best_cnt = -1
        for x2 in max(1, x - 1):min(Nx, x + 1), y2 in max(1, y - 1):min(Ny, y + 1)
            if (x2 != x || y2 != y) && visited[x2, y2]
                cnt = length(out[x2, y2])
                if cnt > best_cnt
                    best_cnt = cnt
                    best_nx, best_ny = x2, y2
                end
            end
        end
        if best_nx == 0
            best_nx, best_ny = idx_pairs[idx - 1]
        end
        prev = out[best_nx, best_ny]
        out[x, y], next_bid = _match_physical_pair(
            prev.data, prev.branch_ids, solns[x, y], next_bid
        )
        visited[x, y] = true
    end
    return out
end
