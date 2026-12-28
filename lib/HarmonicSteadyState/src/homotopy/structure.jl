# Structure analysis and proven-complete start-system synthesis for `WarmUp(AutoStart())`.

# ---------------------------------------------------------------------------
# 1. Atom-Contracted Tarjan SCC DAG Decomposition (preserving conjugate (z, w) pairs)
# ---------------------------------------------------------------------------

struct AtomSCC
    var_indices::Vector{Int}    # indices in original variable order
    eq_indices::Vector{Int}     # indices in original equation order
    pair_indices::Vector{Tuple{Int,Int}} # local (idx_z, iw) pairs inside this SCC
end

"""
Maximum bipartite matching via Hopcroft-Karp (`O(E * sqrt(n))`, zero external dependencies)
between left nodes `1:n` and right nodes `1:n` with adjacency `adj[u] ⊆ 1:n`.
Returns `(match_l, match_r, n_matched)`.
"""
function hopcroft_karp_matching(adj::Vector{Vector{Int}}, n::Int)
    match_l = zeros(Int, n)
    match_r = zeros(Int, n)
    dist = Vector{Int}(undef, n)
    queue = Vector{Int}(undef, n)
    inf_d = n + 1

    # Greedy identity/first-available warm-start preserves canonical ordering when diagonal exists
    matched = 0
    for u in 1:n
        if u in adj[u] && match_r[u] == 0
            match_l[u] = u
            match_r[u] = u
            matched += 1
        end
    end
    matched == n && return match_l, match_r, matched

    for u in 1:n
        match_l[u] != 0 && continue
        for v in adj[u]
            if match_r[v] == 0
                match_l[u] = v
                match_r[v] = u
                matched += 1
                break
            end
        end
    end
    matched == n && return match_l, match_r, matched

    function hopcroft_karp_bfs!()::Bool
        qhead = 1
        qtail = 0
        found_free = false
        for u in 1:n
            if match_l[u] == 0
                dist[u] = 0
                qtail += 1
                queue[qtail] = u
            else
                dist[u] = inf_d
            end
        end
        while qhead <= qtail
            u = queue[qhead]
            qhead += 1
            du = dist[u]
            for v in adj[u]
                u2 = match_r[v]
                if u2 == 0
                    found_free = true
                elseif dist[u2] == inf_d
                    dist[u2] = du + 1
                    qtail += 1
                    queue[qtail] = u2
                end
            end
        end
        return found_free
    end

    function hopcroft_karp_dfs!(u::Int)::Bool
        du = dist[u]
        for v in adj[u]
            u2 = match_r[v]
            if u2 == 0 || (dist[u2] == du + 1 && hopcroft_karp_dfs!(u2))
                match_l[u] = v
                match_r[v] = u
                return true
            end
        end
        dist[u] = inf_d
        return false
    end

    while hopcroft_karp_bfs!()
        for u in 1:n
            if match_l[u] == 0 && hopcroft_karp_dfs!(u)
                matched += 1
            end
        end
    end
    return match_l, match_r, matched
end

"""
Contract Wirtinger conjugate pairs `(idx_z, iw)` into single atom supernodes, compute a
permutation-invariant Dulmage-Mendelsohn matching via Hopcroft-Karp, and run Tarjan's SCC
algorithm on the atom dependency graph (zero external dependencies).
Returns topologically ordered SCCs `[C_1, ..., C_L]` where upstream SCCs come first.
"""
function atom_contracted_sccs(sys_zw::HC.System, wt::WirtingerTransform)::Vector{AtomSCC}
    vars = collect(HC.variables(sys_zw))
    exprs = HC.expressions(sys_zw)
    nvars = length(vars)
    length(exprs) == nvars ||
        return [AtomSCC(collect(1:nvars), collect(1:length(exprs)), copy(wt.pairs))]

    # Map each variable index to its atom supernode ID (equation atoms share conjugate pairs)
    var_to_atom = zeros(Int, nvars)
    atom_vars = Vector{Int}[]
    for (idx_z, iw) in wt.pairs
        push!(atom_vars, Int[idx_z, iw])
        aid = length(atom_vars)
        var_to_atom[idx_z] = aid
        var_to_atom[iw] = aid
    end
    for v in 1:nvars
        if var_to_atom[v] == 0
            push!(atom_vars, Int[v])
            var_to_atom[v] = length(atom_vars)
        end
    end
    natoms = length(atom_vars)
    natoms <= 1 && return [AtomSCC(collect(1:nvars), collect(1:nvars), copy(wt.pairs))]

    # Build equation-atom -> variable-atom bipartite incidence graph (matching atom sizes)
    supports, _ = SLP.support_coefficients(exprs, vars)
    eq_deps = [Int[] for _ in 1:natoms]
    eq_deps_all = [Int[] for _ in 1:natoms]
    for e_atom in 1:natoms
        seen = falses(natoms)
        e_sz = length(atom_vars[e_atom])
        for eq_idx in atom_vars[e_atom]
            exps = supports[eq_idx]
            for col in 1:size(exps, 2), v in 1:nvars
                if exps[v, col] != 0
                    va = var_to_atom[v]
                    if !seen[va]
                        seen[va] = true
                        push!(eq_deps_all[e_atom], va)
                        length(atom_vars[va]) == e_sz && push!(eq_deps[e_atom], va)
                    end
                end
            end
        end
    end

    # Maximum bipartite matching: match_r[var_atom] = eq_atom (size-preserving)
    _, match_r, n_matched = hopcroft_karp_matching(eq_deps, natoms)
    n_matched == natoms ||
        return [AtomSCC(collect(1:nvars), collect(1:nvars), copy(wt.pairs))]

    # Directed dependency graph on variable atoms: edge a -> b if eq(a) depends on var(b)
    deps = [Int[] for _ in 1:natoms]
    for a in 1:natoms
        e_atom = match_r[a]
        for b in eq_deps_all[e_atom]
            b != a && push!(deps[a], b)
        end
    end

    # Tarjan SCC on atom dependency graph (emits upstream dependencies before dependents)
    index_counter = Ref(0)
    indices = zeros(Int, natoms)
    lowlink = zeros(Int, natoms)
    on_stack = falses(natoms)
    stack = Int[]
    sccs_atoms = Vector{Int}[]

    function strongconnect(v::Int)
        index_counter[] += 1
        indices[v] = index_counter[]
        lowlink[v] = index_counter[]
        push!(stack, v)
        on_stack[v] = true
        for w in deps[v]
            if indices[w] == 0
                strongconnect(w)
                lowlink[v] = min(lowlink[v], lowlink[w])
            elseif on_stack[w]
                lowlink[v] = min(lowlink[v], indices[w])
            end
        end
        if lowlink[v] == indices[v]
            comp = Int[]
            while true
                w = pop!(stack)
                on_stack[w] = false
                push!(comp, w)
                w == v && break
            end
            sort!(comp)
            push!(sccs_atoms, comp)
        end
    end

    for v in 1:natoms
        indices[v] == 0 && strongconnect(v)
    end

    out = Vector{AtomSCC}(undef, length(sccs_atoms))
    for (ci, comp) in enumerate(sccs_atoms)
        v_list = Int[]
        e_list = Int[]
        local_pairs = Tuple{Int,Int}[]
        for a in comp
            av = atom_vars[a]
            ae = atom_vars[match_r[a]]
            if length(av) == 2
                i1 = length(v_list) + 1
                i2 = length(v_list) + 2
                push!(v_list, av[1], av[2])
                push!(e_list, ae[1], ae[2])
                push!(local_pairs, (i1, i2))
            else
                push!(v_list, av[1])
                push!(e_list, ae[1])
            end
        end
        out[ci] = AtomSCC(v_list, e_list, local_pairs)
    end
    return out
end

# ---------------------------------------------------------------------------
# 2. Safe O(nnz) Coordinate-Zero `only_torus` Screen (Zero False Positives)
# ---------------------------------------------------------------------------

"""
Prove via O(nnz) unit propagation whether EVERY complex solution `x in C^n` of the
parameter-free system `sys` must satisfy `x_k != 0` for all `k = 1:n`.
Returns `true` only when `x_k = 0` is algebraically refuted for every `k` (100% sound).
"""
function safe_only_torus(
    supports::Vector{Matrix{Int32}}, coeffs::Vector{<:AbstractVector}, nvars::Int
)::Bool
    neqs = length(supports)
    neqs == 0 && return false
    has_const = falses(neqs)
    @inbounds for i in 1:neqs
        exps, cs = supports[i], coeffs[i]
        tol_i = 1e-12 * maximum(abs, cs; init=0.0)
        for col in 1:size(exps, 2)
            if abs(cs[col]) > tol_i && all(v -> exps[v, col] == 0, 1:nvars)
                has_const[i] = true
                break
            end
        end
    end
    any(has_const) || return false

    zeroed = falses(nvars)
    for k in 1:nvars
        fill!(zeroed, false)
        zeroed[k] = true
        refuted = false
        changed = true
        while changed && !refuted
            changed = false
            @inbounds for i in 1:neqs
                exps = supports[i]
                n_nonconst = 0
                single_var = 0
                for col in 1:size(exps, 2)
                    killed = false
                    nz_count = 0
                    last_v = 0
                    for v in 1:nvars
                        exps[v, col] == 0 && continue
                        zeroed[v] && (killed=true; break)
                        nz_count += 1
                        last_v = v
                    end
                    (killed || nz_count == 0) && continue
                    n_nonconst += 1
                    single_var =
                        if nz_count == 1 && (single_var == 0 || single_var == last_v)
                            last_v
                        else
                            -1
                        end
                end
                if n_nonconst == 0
                    has_const[i] && (refuted=true; break)
                elseif !has_const[i] &&
                    n_nonconst == 1 &&
                    single_var > 0 &&
                    !zeroed[single_var]
                    zeroed[single_var] = true
                    changed = true
                end
            end
        end
        refuted || return false
    end
    return true
end

# ---------------------------------------------------------------------------
# 3. Monomial-Support Analyzer & Lazy ProductStart Synthesis
# ---------------------------------------------------------------------------

struct OscillatorSupportInfo
    n_osc::Int
    eligible::Bool
    is_pure_cross_kerr::Bool
    local_p::Vector{Int}          # local balanced degree p_i (1=cubic, 2=quintic, ...)
    has_pump::BitVector           # true if site i has w_i in f_{z_i} (or z_i in f_{w_i})
    adj::Vector{Vector{Int}}      # undirected coupling graph between oscillators
end

function analyze_oscillator_support(
    supports::Vector{Matrix{Int32}}, pairs::Vector{Tuple{Int,Int}}, nvars::Int
)::OscillatorSupportInfo
    n_osc = length(pairs)
    if n_osc == 0 || 2 * n_osc != nvars || length(supports) != nvars
        return OscillatorSupportInfo(n_osc, false, false, Int[], falses(0), Vector{Int}[])
    end
    var_to_osc = zeros(Int, nvars)
    is_z = falses(nvars)
    for (o, (idx_z, iw)) in enumerate(pairs)
        var_to_osc[idx_z] = o
        var_to_osc[iw] = o
        is_z[idx_z] = true
    end

    local_p = zeros(Int, n_osc)
    has_pump = falses(n_osc)
    has_drive = falses(n_osc)
    adj_sets = [Set{Int}() for _ in 1:n_osc]
    has_linear_cross = false
    has_cross_kerr = false
    eligible = true

    for o in 1:n_osc
        idx_z, iw = pairs[o]
        # Pass 1: find local balanced degree p_o on f_{idx_z} and f_{iw}
        p_z = 0
        p_w = 0
        for (eq_idx, primary_v, partner_v, is_z_eq) in
            ((idx_z, idx_z, iw, true), (iw, iw, idx_z, false))
            exps = supports[eq_idx]
            for col in 1:size(exps, 2)
                tot = 0
                only_self = true
                for v in 1:nvars
                    e = Int(exps[v, col])
                    e == 0 && continue
                    tot += e
                    if var_to_osc[v] != o
                        only_self = false
                    end
                end
                if only_self
                    ep = Int(exps[primary_v, col])
                    eq_p = Int(exps[partner_v, col])
                    if ep == eq_p + 1 && eq_p >= 1
                        if is_z_eq
                            eq_p > p_z && (p_z = eq_p)
                        else
                            eq_p > p_w && (p_w = eq_p)
                        end
                    elseif tot == 0
                        has_drive[o] = true
                    elseif tot == 1 && eq_p == 1
                        has_pump[o] = true
                    end
                end
            end
        end
        if p_z == 0 || p_z != p_w
            eligible = false
            break
        end
        local_p[o] = p_z
        max_deg = 2 * p_z + 1

        # Pass 2: verify every monomial satisfies degree & coupling structure
        for (eq_idx, primary_v, partner_v) in ((idx_z, idx_z, iw), (iw, iw, idx_z))
            exps = supports[eq_idx]
            for col in 1:size(exps, 2)
                tot = 0
                other_oscs = Int[]
                for v in 1:nvars
                    e = Int(exps[v, col])
                    e == 0 && continue
                    tot += e
                    ov = var_to_osc[v]
                    if ov != o && !(ov in other_oscs)
                        push!(other_oscs, ov)
                    end
                end
                if tot > max_deg
                    eligible = false
                    break
                end
                if isempty(other_oscs)
                    # Local monomial: must be degree <= 1 or balanced (p+1, p)
                    if tot > 1
                        ep = Int(exps[primary_v, col])
                        eq_p = Int(exps[partner_v, col])
                        if !(ep == eq_p + 1 && eq_p >= 1 && ep + eq_p <= max_deg)
                            eligible = false
                            break
                        end
                    end
                elseif tot == 1
                    has_linear_cross = true
                    push!(adj_sets[o], other_oscs[1])
                elseif tot == 3 && p_z == 1 && length(other_oscs) == 1
                    # Check pure cross-Kerr: primary_v * z_j * w_j
                    oj = other_oscs[1]
                    jz, jw = pairs[oj]
                    if exps[primary_v, col] == 1 && exps[jz, col] == 1 && exps[jw, col] == 1
                        has_cross_kerr = true
                        push!(adj_sets[o], oj)
                    else
                        eligible = false
                        break
                    end
                else
                    eligible = false
                    break
                end
            end
            eligible || break
        end
        eligible || break
    end

    # Symmetrize adjacency
    adj = [Int[] for _ in 1:n_osc]
    for o in 1:n_osc, nb in adj_sets[o]
        nb == o && continue
        nb in adj[o] || push!(adj[o], nb)
        o in adj[nb] || push!(adj[nb], o)
    end
    for o in 1:n_osc
        sort!(adj[o])
    end

    is_pure_ck =
        eligible &&
        has_cross_kerr &&
        !has_linear_cross &&
        !any(has_pump) &&
        all(==(1), local_p) &&
        all(has_drive)

    # Cross-Kerr mixed with linear/pump coupling is not covered by decoupled ProductStart
    if has_cross_kerr && !is_pure_ck
        eligible = false
    end

    return OscillatorSupportInfo(n_osc, eligible, is_pure_ck, local_p, has_pump, adj)
end

function is_forest(adj::Vector{Vector{Int}})::Bool
    n = length(adj)
    visited = falses(n)
    for root in 1:n
        visited[root] && continue
        stack = Tuple{Int,Int}[(root, 0)]
        while !isempty(stack)
            u, parent = pop!(stack)
            visited[u] && return false
            visited[u] = true
            for v in adj[u]
                v == parent && continue
                visited[v] && return false
                push!(stack, (v, u))
            end
        end
    end
    return true
end

"""
Exact O(N * B_max^2) tree DP partitioning a forest into connected blocks of size
`<= max_block_size` for unconditional Boundary-Pump on Duffing trees/forests.
Minimizes the log-root surrogate cost (unpumped boundary sites pay `log(5)` vs `log(3.75)`
for interior sites, while already-pumped sites pay `log(5)` regardless of cut).
"""
function tree_cut_blocks(
    adj::Vector{Vector{Int}}, max_block_size::Int, has_pump::BitVector=falses(length(adj))
)::Vector{Vector{Int}}
    n = length(adj)
    visited = falses(n)
    blocks = Vector{Int}[]
    log5 = log(5.0)
    log_int = log(3.75)
    children = [Int[] for _ in 1:n]
    dp = Vector{Matrix{Float64}}(undef, n)
    choices = Vector{Vector{Matrix{NTuple{5,Int}}}}(undef, n)

    for root in 1:n
        visited[root] && continue
        order = Int[root]
        visited[root] = true
        head = 1
        while head <= length(order)
            u = order[head]
            head += 1
            for v in adj[u]
                if !visited[v]
                    visited[v] = true
                    push!(children[u], v)
                    push!(order, v)
                end
            end
        end

        for idx in length(order):-1:1
            u = order[idx]
            cur = fill(Inf, max_block_size, 2)
            cur[1, 1] = has_pump[u] ? log5 : log_int
            cur[1, 2] = log5
            ch_list = children[u]
            ch_choices = Vector{Matrix{NTuple{5,Int}}}(undef, length(ch_list))

            for (ci, v) in enumerate(ch_list)
                dv = dp[v]
                best_cut_v, best_cut_vsz = findmin(@view dv[:, 2])
                nxt = fill(Inf, max_block_size, 2)
                ch_mat = fill((0, 0, 0, 0, 0), max_block_size, 2)

                for usz in 1:max_block_size, ubd in 1:2
                    c_u = cur[usz, ubd]
                    isfinite(c_u) || continue
                    if isfinite(best_cut_v)
                        add_u = (ubd == 1 && !has_pump[u]) ? (log5 - log_int) : 0.0
                        cand = c_u + add_u + best_cut_v
                        if cand < nxt[usz, 2]
                            nxt[usz, 2] = cand
                            ch_mat[usz, 2] = (usz, ubd, 1, best_cut_vsz, 2)
                        end
                    end
                    for vsz in 1:(max_block_size - usz), vbd in 1:2
                        c_v = dv[vsz, vbd]
                        isfinite(c_v) || continue
                        cand = c_u + c_v
                        nsz = usz + vsz
                        if cand < nxt[nsz, ubd]
                            nxt[nsz, ubd] = cand
                            ch_mat[nsz, ubd] = (usz, ubd, 0, vsz, vbd)
                        end
                    end
                end
                cur = nxt
                ch_choices[ci] = ch_mat
            end
            dp[u] = cur
            choices[u] = ch_choices
        end

        _, best_idx = findmin(dp[root])
        cut_edges = Set{Tuple{Int,Int}}()
        function reconstruct(u::Int, sz::Int, bd::Int)
            cur_sz, cur_bd = sz, bd
            for ci in length(children[u]):-1:1
                v = children[u][ci]
                psz, pbd, is_cut, vsz, vbd = choices[u][ci][cur_sz, cur_bd]
                if is_cut == 1
                    push!(cut_edges, (u, v), (v, u))
                end
                reconstruct(v, vsz, vbd)
                cur_sz, cur_bd = psz, pbd
            end
        end
        reconstruct(root, best_idx[1], best_idx[2])

        seen_c = falses(n)
        for u in order
            seen_c[u] && continue
            comp = Int[u]
            seen_c[u] = true
            q = 1
            while q <= length(comp)
                cur_n = comp[q]
                q += 1
                for nb in adj[cur_n]
                    (seen_c[nb] || (cur_n, nb) in cut_edges) && continue
                    seen_c[nb] = true
                    push!(comp, nb)
                end
            end
            push!(blocks, sort!(comp))
        end
    end
    return blocks
end

function random_balanced_atom_equations(
    z::HC.Expression,
    w::HC.Expression,
    p_deg::Int,
    with_pump::Bool,
    with_drive::Bool,
    rng::Random.AbstractRNG,
)::Tuple{HC.Expression,HC.Expression}
    random_complex() = complex(randn(rng), randn(rng))
    fz = random_complex() * z^(p_deg + 1) * w^p_deg + random_complex() * z
    fw = random_complex() * w^(p_deg + 1) * z^p_deg + random_complex() * w
    if with_pump
        fz += random_complex() * w
        fw += random_complex() * z
    end
    if with_drive
        fz += random_complex()
        fw += random_complex()
    end
    return fz, fw
end

"""
Solve the 2-variable local balanced atom system `G_i(z, w) = 0` directly via `HC.Polyhedral`
(takes < 1 ms) and return the `2 x d_i` root matrix.
"""
function solve_local_atom_roots(
    z::HC.Expression, w::HC.Expression, p_deg::Int, with_pump::Bool, rng::Random.AbstractRNG
)::Tuple{HC.Expression,HC.Expression,Matrix{ComplexF64}}
    fz, fw = random_balanced_atom_equations(z, w, p_deg, with_pump, true, rng)
    sub_sys = HC.System(HC.Expression[fz, fw]; variables=HC.Expression[z, w])
    sols = HC.solutions(
        HC.solve(
            sub_sys,
            HC.Polyhedral(; only_torus=true);
            executor=HC.SerialExecutor(),
            seed=rand(rng, UInt32),
            show_progress=false,
        ),
    )
    expected = with_pump ? (4 * p_deg + 1) : (2 * p_deg + 1)
    if length(sols) != expected
        sols = HC.solutions(
            HC.solve(
                sub_sys,
                HC.TotalDegree();
                executor=HC.SerialExecutor(),
                seed=rand(rng, UInt32),
                show_progress=false,
            ),
        )
    end
    mat = Matrix{ComplexF64}(undef, 2, length(sols))
    @inbounds for (j, s) in enumerate(sols)
        mat[1, j], mat[2, j] = s[1], s[2]
    end
    return fz, fw, mat
end

"""
Solve an undriven `Z_2`-symmetric 2-variable local balanced atom `G(z, w) = 0` (`G(-z,-w) = -G(z,w)`)
and return roots ordered symmetrically as `[+r_1, ..., +r_{2p}, 0, -r_{2p}, ..., -r_1]`
so index `j` and index `d + 1 - j` are exact negatives.
"""
function solve_local_atom_roots_z2(
    z::HC.Expression, w::HC.Expression, p_deg::Int, rng::Random.AbstractRNG
)::Tuple{HC.Expression,HC.Expression,Matrix{ComplexF64},Bool}
    fz, fw = random_balanced_atom_equations(z, w, p_deg, true, false, rng)
    sub_sys = HC.System(HC.Expression[fz, fw]; variables=HC.Expression[z, w])
    sols = HC.solutions(
        HC.solve(
            sub_sys,
            HC.TotalDegree();
            executor=HC.SerialExecutor(),
            seed=rand(rng, UInt32),
            show_progress=false,
        ),
    )
    expected = 4 * p_deg + 1
    empty_mat = Matrix{ComplexF64}(undef, 2, 0)
    length(sols) == expected || return fz, fw, empty_mat, false

    used = falses(expected)
    zero_idx = findfirst(s -> abs(s[1]) < 1e-8 && abs(s[2]) < 1e-8, sols)
    isnothing(zero_idx) && return fz, fw, empty_mat, false
    used[zero_idx] = true

    mat = Matrix{ComplexF64}(undef, 2, expected)
    mat[1, 2 * p_deg + 1] = zero(ComplexF64)
    mat[2, 2 * p_deg + 1] = zero(ComplexF64)
    k = 0
    for i in 1:expected
        used[i] && continue
        si = sols[i]
        partner = findfirst(
            j ->
                !used[j] &&
                abs(si[1] + sols[j][1]) < 1e-6 * max(1.0, abs(si[1])) &&
                abs(si[2] + sols[j][2]) < 1e-6 * max(1.0, abs(si[2])),
            (i + 1):expected,
        )
        isnothing(partner) && return fz, fw, empty_mat, false
        pj = i + partner
        used[i] = used[pj] = true
        k += 1
        rk = expected + 1 - k
        mat[1, k], mat[2, k] = si[1], si[2]
        mat[1, rk], mat[2, rk] = sols[pj][1], sols[pj][2]
    end
    return fz, fw, mat, k == 2 * p_deg
end

function is_z2_symmetric_at(sys, x::Vector{Float64}, nx::Vector{Float64}, p)::Bool
    pc = ComplexF64.(p)
    y = HC.evaluate(sys, x, pc)
    ny = HC.evaluate(sys, nx, pc)
    scale = max(1.0, maximum(abs, y))
    return maximum(abs, ny .+ y) <= 1e-11 * scale
end

"""
Test whether `problem.system` has exact sweep-invariant global `Z_2` sign symmetry
`F(-x; p) == -F(x; p)` across the entire sweep.
"""
function detect_global_z2_symmetry(
    problem::HomotopyContinuationProblem, parameter_values; sys=problem.system
)::Bool
    nvars = HC.nvariables(problem.system)
    nvars == 0 && return false
    rng = Random.MersenneTwister(0x22f2a101)
    x = randn(rng, Float64, nvars)
    nx = -x
    for p in parameter_values
        is_z2_symmetric_at(sys, x, nx, p) || return false
    end
    return true
end

function detect_global_z2_symmetry(
    problem::HomotopyContinuationProblem,
    parameter_values,
    start_parameters::AbstractVector{<:Number};
    sys=problem.system,
)::Bool
    detect_global_z2_symmetry(problem, parameter_values; sys) || return false
    nvars = HC.nvariables(problem.system)
    rng = Random.MersenneTwister(0x22f2a101)
    x = randn(rng, Float64, nvars)
    return is_z2_symmetric_at(sys, x, -x, start_parameters)
end

"""
Test whether a Wirtinger system on `n_osc >= 4` oscillators has exact sweep-invariant
cyclic shift symmetry `C_N` (`osc o -> mod1(o + 1, n_osc)`) across every sweep point.
"""
function detect_cyclic_ring(
    problem::HomotopyContinuationProblem,
    wt::WirtingerTransform,
    parameter_values;
    sys=problem.system,
)::Bool
    n_osc = length(wt.pairs)
    nvars = HC.nvariables(problem.system)
    (n_osc >= 4 && 2 * n_osc == nvars) || return false
    rng = Random.MersenneTwister(0xc4c11c01)
    x = randn(rng, Float64, nvars)
    x_cyc = copy(x)
    for o in 1:n_osc
        o_next = mod1(o + 1, n_osc)
        ia, ja = wt.pairs[o]
        ib, jb = wt.pairs[o_next]
        x_cyc[ib] = x[ia]
        x_cyc[jb] = x[ja]
    end
    y_exp = Vector{ComplexF64}(undef, nvars)
    for p in parameter_values
        pc = ComplexF64.(p)
        y = HC.evaluate(sys, x, pc)
        y_cyc = HC.evaluate(sys, x_cyc, pc)
        scale = max(1.0, maximum(abs, y))
        @inbounds for o in 1:n_osc
            o_next = mod1(o + 1, n_osc)
            ia, ja = wt.pairs[o]
            ib, jb = wt.pairs[o_next]
            y_exp[ib] = y[ia]
            y_exp[jb] = y[ja]
        end
        maximum(abs, y_cyc .- y_exp) <= 1e-11 * scale || return false
    end
    return true
end

"""
Build a `BitVector` selecting exactly one canonical cyclic necklace representative from
`{0, ..., base - 1}^n_osc` in mixed-radix order.
"""
function cyclic_necklace_mask(n_osc::Int, base::Int)::BitVector
    npaths = base^n_osc
    mask = falses(npaths)
    digits = Vector{Int}(undef, n_osc)
    @inbounds for idx in 1:npaths
        q = idx - 1
        for o in 1:n_osc
            q, r = divrem(q, base)
            digits[o] = r
        end
        # Check if digits is lexicographically <= all cyclic shifts
        canon = true
        for s in 1:(n_osc - 1)
            for k in 1:n_osc
                a = digits[k]
                b = digits[mod1(k + s, n_osc)]
                if b < a
                    canon = false
                    break
                elseif b > a
                    break
                end
            end
            canon || break
        end
        mask[idx] = canon
    end
    return mask
end

"""
Expand physical roots found from a `C_N` cyclic-necklace quotient by applying all `N`
cyclic shifts and deduplicating, restoring the exact full physical steady-state set.
"""
function expand_cyclic_orbits(
    sols::Vector{Vector{Float64}}, wt::WirtingerTransform; tol::Float64=1e-6
)::Vector{Vector{Float64}}
    n_osc = length(wt.pairs)
    nvars = 2 * n_osc
    expanded = Vector{Float64}[]
    sizehint!(expanded, n_osc * length(sols))
    for x in sols
        push!(expanded, x)
        for s in 1:(n_osc - 1)
            xs = Vector{Float64}(undef, nvars)
            @inbounds for o in 1:n_osc
                o2 = mod1(o + s, n_osc)
                ia, ja = wt.pairs[o]
                ib, jb = wt.pairs[o2]
                xs[ib] = x[ia]
                xs[jb] = x[ja]
            end
            push!(expanded, xs)
        end
    end
    return deduplicate_real_solutions!(expanded; tol)
end

function build_decoupled_product_start(
    vars::Vector{HC.Expression},
    pairs::Vector{Tuple{Int,Int}},
    local_p::Vector{Int},
    with_pump::Bool,
    rng::Random.AbstractRNG,
    tracker_options::HC.TrackerOptions,
    endgame_options::HC.EndgameOptions;
    identical_atoms::Bool=false,
)::HC.ProductStart{HC.System,HC.CartesianProductStarts}
    nvars = length(vars)
    n_osc = length(pairs)
    start_exprs = Vector{HC.Expression}(undef, nvars)
    block_vars = Vector{Vector{Int}}(undef, n_osc)
    block_roots = Vector{Matrix{ComplexF64}}(undef, n_osc)
    if identical_atoms
        z0, w0 = vars[pairs[1][1]], vars[pairs[1][2]]
        fz0, fw0, mat0 = solve_local_atom_roots(z0, w0, local_p[1], with_pump, rng)
        for o in 1:n_osc
            idx_z, iw = pairs[o]
            if o == 1
                start_exprs[idx_z] = fz0
                start_exprs[iw] = fw0
            else
                smap = Dict{HC.Expression,HC.Expression}(z0 => vars[idx_z], w0 => vars[iw])
                start_exprs[idx_z] = HC.subs(fz0, smap)
                start_exprs[iw] = HC.subs(fw0, smap)
            end
            block_vars[o] = Int[idx_z, iw]
            block_roots[o] = copy(mat0)
        end
    else
        for o in 1:n_osc
            idx_z, iw = pairs[o]
            fz, fw, mat = solve_local_atom_roots(
                vars[idx_z], vars[iw], local_p[o], with_pump, rng
            )
            start_exprs[idx_z] = fz
            start_exprs[iw] = fw
            block_vars[o] = Int[idx_z, iw]
            block_roots[o] = mat
        end
    end
    G = HC.System(start_exprs; variables=vars)
    starts = HC.CartesianProductStarts(block_vars, block_roots)
    return HC.ProductStart(G, starts; tracker_options, endgame_options)
end

abstract type ProductStartResult end

struct NoProductStart <: ProductStartResult
    reason::String
    estimated_paths::Int
end

struct BuiltProductStart <: ProductStartResult
    start::HC.ProductStart{HC.System,HC.CartesianProductStarts}
    label::String
    n_paths::Int
    sym_mode::Int
end

struct SweepResultCollector
    failed::Threads.Atomic{Int}
    coincident::Threads.Atomic{Int}
end

function (c::SweepResultCollector)(r::HC.Result, _)
    stats = HC.statistics(r)
    stats.failed > 0 && Threads.atomic_add!(c.failed, stats.failed)
    stats.coincident_paths > 0 && Threads.atomic_add!(c.coincident, stats.coincident_paths)
    return HC.solutions(r)
end

function run_parameter_sweep(
    sys::HC.System,
    starts::Vector{Vector{ComplexF64}},
    p_start::AbstractVector,
    targets;
    executor::HC.AbstractExecutor,
    seed::UInt32,
    show_progress::Bool=false,
    tracker_options::HC.TrackerOptions=HC.TrackerOptions(),
    endgame_options::HC.EndgameOptions=HC.EndgameOptions(),
)
    collector = SweepResultCollector(Threads.Atomic{Int}(0), Threads.Atomic{Int}(0))
    sweep_alg = HC.ParameterSweep(
        starts,
        p_start => targets;
        transform_result=collector,
        tracker_options,
        endgame_options,
    )
    raw = HC.solve(sys, sweep_alg; executor, seed, show_progress)
    return raw, Int64(collector.failed[]), Int64(collector.coincident[])
end

function solve_autostart_system(
    sys_zw::HC.System,
    wt::WirtingerTransform,
    used_wirtinger::Bool,
    prod_res::ProductStartResult,
    compile::HC.CompileMode.T;
    executor::HC.AbstractExecutor,
    seed::UInt32,
    show_progress::Bool=false,
    tracker_options::HC.TrackerOptions=HC.TrackerOptions(),
    endgame_options::HC.EndgameOptions=HC.EndgameOptions(),
    log_diagnostics::Bool=false,
)::Tuple{Vector{Vector{ComplexF64}},Int64,Int64,Int64,String}
    compiled_st = compile_homotopy_system(sys_zw, compile, executor)
    res0, start_lbl, diag_lbl = if prod_res isa BuiltProductStart
        (
            HC.solve(compiled_st, prod_res.start; executor, seed, show_progress),
            prod_res.label,
            "WarmUp AutoStart ($(prod_res.label))",
        )
    else
        sup, coef = SLP.support_coefficients(
            HC.expressions(sys_zw), collect(HC.variables(sys_zw))
        )
        safe_t = safe_only_torus(sup, coef, HC.nvariables(sys_zw))
        (
            HC.solve(
                compiled_st,
                HC.Polyhedral(; only_torus=safe_t, tracker_options, endgame_options);
                executor,
                seed,
                show_progress,
            ),
            safe_t ? "auto_polyhedral_torus" : "auto_polyhedral",
            "WarmUp AutoStart Polyhedral",
        )
    end
    log_diagnostics && log_homotopy_diagnostics(res0, diag_lbl)
    sols = HC.solutions(res0)
    (used_wirtinger || prod_res isa BuiltProductStart) && from_wirtinger!(sols, wt)
    st0 = HC.statistics(res0)
    return sols,
    Int64(HC.npaths(res0)), Int64(st0.failed), Int64(st0.coincident_paths),
    start_lbl
end

"""
Synthesize a lazy `HC.ProductStart` (`HC.CartesianProductStarts`) for a Wirtinger SCC
when monomial-support analysis proves completeness (Pure Cross-Kerr `3^N`, generalized
odd-degree `(4p_i+1)^N` including `5^N` KPO & `9^N` quintic, or unconditional Tree-Cut DP
Boundary-Pump on unpumped Duffing forests/trees).
Returns a `BuiltProductStart` (with `sym_mode` in `{0, 1, 2}` for none, lazy `Z_2`
half-range, or `C_N` necklace quotient) or `NoProductStart`.
"""
function try_build_product_start(
    fixed_zw::HC.System,
    pairs::Vector{Tuple{Int,Int}},
    alg::AutoStart,
    rng::Random.AbstractRNG;
    allow_z2::Bool=false,
    allow_cn::Bool=false,
    tracker_options::HC.TrackerOptions=HC.TrackerOptions(),
    endgame_options::HC.EndgameOptions=HC.EndgameOptions(),
)::ProductStartResult
    vars = collect(HC.variables(fixed_zw))
    exprs = HC.expressions(fixed_zw)
    nvars = length(vars)
    supports, _ = SLP.support_coefficients(exprs, vars)
    info = analyze_oscillator_support(supports, pairs, nvars)
    info.eligible || return NoProductStart("", 0)

    n_osc = info.n_osc
    # For small systems (N <= 3) without pure cross-Kerr, Wirtinger Polyhedral is already
    # exact BKK and fast (< 50 ms). Still use ProductStart for Pure Cross-Kerr or N >= 4
    # (or when all sites are pumped KPOs with N >= 3).
    if info.is_pure_cross_kerr
        est_paths = capped_power(3, n_osc, alg.max_paths + 1)
        est_paths > alg.max_paths && return NoProductStart("exceeds_max_paths", est_paths)
        use_cn = allow_cn && n_osc >= 4 && est_paths <= 500_000
        ps = build_decoupled_product_start(
            vars,
            pairs,
            fill(1, n_osc),
            false,
            rng,
            tracker_options,
            endgame_options;
            identical_atoms=use_cn,
        )
        lbl = if use_cn
            "auto_cn_product_cross_kerr_3^$n_osc"
        else
            "auto_product_cross_kerr_3^$n_osc"
        end
        return BuiltProductStart(ps, lbl, length(ps.starts), use_cn ? 2 : 0)
    end

    # Check if Tree-Cut DP Boundary-Pump wins on an unpumped cubic forest/tree (N >= 4)
    all_cubic = all(==(1), info.local_p)
    if all_cubic && n_osc >= 4 && !all(info.has_pump) && is_forest(info.adj)
        B_cap = min(alg.max_block_size, cld(n_osc, 2))
        if B_cap >= 2 && B_cap < n_osc
            blocks = tree_cut_blocks(info.adj, B_cap, info.has_pump)
            if length(blocks) >= 2
                # Identify boundary sites (sites with a neighbor in a different block)
                site_block = zeros(Int, n_osc)
                for (bi, blk) in enumerate(blocks), o in blk
                    site_block[o] = bi
                end
                is_boundary = falses(n_osc)
                for o in 1:n_osc
                    bo = site_block[o]
                    for nb in info.adj[o]
                        if site_block[nb] != bo
                            is_boundary[o] = true
                            break
                        end
                    end
                end

                # Build block start systems by dropping inter-block couplings and adding
                # generic complex parametric pumps on unpumped boundary sites
                start_exprs = Vector{HC.Expression}(undef, nvars)
                block_vars = Vector{Vector{Int}}(undef, length(blocks))
                block_roots = Vector{Matrix{ComplexF64}}(undef, length(blocks))
                total_paths = 1
                ok_bp = true

                for (bi, blk) in enumerate(blocks)
                    b_var_idx = Int[]
                    in_blk = falses(nvars)
                    for o in blk
                        idx_z, iw = pairs[o]
                        push!(b_var_idx, idx_z, iw)
                        in_blk[idx_z] = true
                        in_blk[iw] = true
                    end
                    # Zero out variables outside this block
                    zero_map = Dict{HC.Expression,HC.Expression}()
                    for v in 1:nvars
                        in_blk[v] || (zero_map[vars[v]] = HC.Expression(0))
                    end
                    blk_exprs = HC.Expression[]
                    for o in blk
                        idx_z, iw = pairs[o]
                        ez = HC.expand(HC.subs(exprs[idx_z], zero_map))
                        ew = HC.expand(HC.subs(exprs[iw], zero_map))
                        if is_boundary[o] && !info.has_pump[o]
                            λ1 = complex(randn(rng), randn(rng))
                            λ2 = complex(randn(rng), randn(rng))
                            ez = HC.expand(ez + λ1 * vars[iw])
                            ew = HC.expand(ew + λ2 * vars[idx_z])
                        end
                        start_exprs[idx_z] = ez
                        start_exprs[iw] = ew
                        push!(blk_exprs, ez, ew)
                    end
                    blk_vars_expr = vars[b_var_idx]
                    sub_sys = HC.System(blk_exprs; variables=blk_vars_expr)
                    sub_res = HC.solve(
                        sub_sys,
                        HC.Polyhedral();
                        executor=HC.SerialExecutor(),
                        seed=rand(rng, UInt32),
                        show_progress=false,
                    )
                    sub_sols = HC.solutions(sub_res)
                    if isempty(sub_sols) || HC.statistics(sub_res).failed > 0
                        ok_bp = false
                        break
                    end
                    # Check overflow against max_paths
                    if length(sub_sols) > fld(alg.max_paths, max(1, total_paths))
                        ok_bp = false
                        break
                    end
                    total_paths *= length(sub_sols)
                    mat = Matrix{ComplexF64}(undef, length(b_var_idx), length(sub_sols))
                    @inbounds for (j, s) in enumerate(sub_sols), r in eachindex(s)
                        mat[r, j] = s[r]
                    end
                    block_vars[bi] = b_var_idx
                    block_roots[bi] = mat
                end

                # Use Tree-Cut BP if it succeeded and beats naive 5^N
                naive_5n = capped_power(5, n_osc, typemax(Int))
                if ok_bp && total_paths < naive_5n
                    G = HC.System(start_exprs; variables=vars)
                    starts = HC.CartesianProductStarts(block_vars, block_roots)
                    return BuiltProductStart(
                        HC.ProductStart(G, starts; tracker_options, endgame_options),
                        "auto_tree_cut_bp_$(length(blocks))blk",
                        length(starts),
                        0,
                    )
                end
            end
        end
    end

    # Generalized odd-degree balanced ProductStart: prod_i (4*p_i + 1)
    # (5^N KPO, 9^N quintic, etc.)
    if n_osc >= 3
        est_paths = 1
        for o in 1:n_osc
            d_o = 4 * info.local_p[o] + 1
            if d_o > fld(alg.max_paths, max(1, est_paths))
                return NoProductStart("exceeds_max_paths", alg.max_paths + 1)
            end
            est_paths *= d_o
        end
        # Prefer decoupled (4p+1)^N ProductStart over Polyhedral when N >= 4
        # OR all sites are already pumped (where 5^N IS exact BKK and saves mixed-cell overhead!)
        if n_osc >= 4 || all(info.has_pump)
            all_same_p = all(==(info.local_p[1]), info.local_p)
            # Option A: C_N cyclic ring equivariant necklace quotient (N-fold speedup!)
            if allow_cn && all_same_p && n_osc >= 4 && est_paths <= 500_000
                ps = build_decoupled_product_start(
                    vars,
                    pairs,
                    info.local_p,
                    true,
                    rng,
                    tracker_options,
                    endgame_options;
                    identical_atoms=true,
                )
                lbl = all_cubic ? "auto_cn_product_5^$n_osc" : "auto_cn_product_$est_paths"
                return BuiltProductStart(ps, lbl, length(ps.starts), 2)
            end

            # Option B: Lazy global Z_2 half-range quotient (exact 2x path reduction)
            if allow_z2
                start_exprs = Vector{HC.Expression}(undef, nvars)
                block_vars = Vector{Vector{Int}}(undef, n_osc)
                block_roots = Vector{Matrix{ComplexF64}}(undef, n_osc)
                ok_z2 = true
                for o in 1:n_osc
                    idx_z, iw = pairs[o]
                    fz, fw, mat, ok = solve_local_atom_roots_z2(
                        vars[idx_z], vars[iw], info.local_p[o], rng
                    )
                    if !ok
                        ok_z2 = false
                        break
                    end
                    start_exprs[idx_z] = fz
                    start_exprs[iw] = fw
                    block_vars[o] = Int[idx_z, iw]
                    block_roots[o] = mat
                end
                if ok_z2
                    G = HC.System(start_exprs; variables=vars)
                    starts = HC.CartesianProductStarts(block_vars, block_roots)
                    lbl = if all_cubic
                        "auto_z2_product_5^$n_osc"
                    else
                        "auto_z2_product_$est_paths"
                    end
                    return BuiltProductStart(
                        HC.ProductStart(G, starts; tracker_options, endgame_options),
                        lbl,
                        length(starts),
                        1,
                    )
                end
            end

            # Option C: Standard decoupled ProductStart
            ps = build_decoupled_product_start(
                vars, pairs, info.local_p, true, rng, tracker_options, endgame_options
            )
            lbl = all_cubic ? "auto_product_5^$n_osc" : "auto_product_odd_deg_$est_paths"
            return BuiltProductStart(ps, lbl, length(ps.starts), 0)
        end
    end

    return NoProductStart("", 0)
end

function capped_power(base::Int, exp::Int, cap::Int)::Int
    acc = 1
    for _ in 1:exp
        acc > fld(cap, base) && return cap
        acc *= base
    end
    return acc
end

# ---------------------------------------------------------------------------
# 4. Exact Sweep-Invariant S_N and S_c x S_{N-c} Twin-Clique Cluster Collapse
# ---------------------------------------------------------------------------

"""
Detect sweep-invariant twin-clique symmetry: either pure `S_N` (`core_oscs = Int[]`,
`N_big >= 6`) or `S_c x S_{N-c}` (`1 <= |core_oscs| <= 2` defect/cavity core + `N_big >= 5`
identical cubic nonlinear oscillators, either all-to-all coupled or coupled via the core).
Enforces the exact non-zero effective damping guard on unpumped cliques.
Returns `(is_clique, core_oscs, clique_oscs, k_max)`.
"""
function are_twins_at!(
    x_sw::Vector{Float64},
    x::Vector{Float64},
    y0::Vector{ComplexF64},
    tol::Float64,
    sys::HC.System,
    wt::WirtingerTransform,
    p::Vector{ComplexF64},
    a::Int,
    b::Int,
)::Bool
    ia, ja = wt.pairs[a]
    ib, jb = wt.pairs[b]
    @inbounds begin
        x_sw[ia], x_sw[ib] = x[ib], x[ia]
        x_sw[ja], x_sw[jb] = x[jb], x[ja]
    end
    y_sw = HC.evaluate(sys, x_sw, p)
    @inbounds begin
        x_sw[ia], x_sw[ib] = x[ia], x[ib]
        x_sw[ja], x_sw[jb] = x[ja], x[jb]
    end
    @inbounds for r in eachindex(y0)
        src = r == ia ? ib : (r == ib ? ia : (r == ja ? jb : (r == jb ? ja : r)))
        abs(y_sw[r] - y0[src]) <= tol || return false
    end
    return true
end

function partition_twins_at!(
    x_sw::Vector{Float64},
    x::Vector{Float64},
    y0::Vector{ComplexF64},
    tol::Float64,
    sys::HC.System,
    wt::WirtingerTransform,
    p::Vector{ComplexF64},
    oscs::Vector{Int},
)::Vector{Vector{Int}}
    m = length(oscs)
    assigned = falses(m)
    classes = Vector{Int}[]
    for idx in 1:m
        assigned[idx] && continue
        o = oscs[idx]
        cls = Int[o]
        assigned[idx] = true
        for idx2 in (idx + 1):m
            assigned[idx2] && continue
            o2 = oscs[idx2]
            if are_twins_at!(x_sw, x, y0, tol, sys, wt, p, o, o2)
                push!(cls, o2)
                assigned[idx2] = true
            end
        end
        push!(classes, cls)
    end
    return classes
end

@inline function clique_size_valid(n_core::Int, n_big::Int)::Bool
    return n_core <= 2 && (n_core == 0 ? n_big >= 6 : n_big >= 5)
end

function detect_clique_collapse(
    problem::HomotopyContinuationProblem,
    wt::WirtingerTransform,
    parameter_values,
    fixed_zw::HC.System;
    sys::HC.System=problem.system,
)::Tuple{Bool,Vector{Int},Vector{Int},Int}
    n_osc = length(wt.pairs)
    nvars = HC.nvariables(problem.system)
    (n_osc >= 6 && 2 * n_osc == nvars && !isempty(parameter_values)) ||
        return false, Int[], Int[], 0
    rng = Random.MersenneTwister(0x51a9c11c)
    x = randn(rng, Float64, nvars)
    x_sw = copy(x)

    # Partition candidate twin classes at the first sweep point only and bail out early
    p1 = ComplexF64.(first(parameter_values))
    y1 = HC.evaluate(sys, x, p1)
    tol1 = 1e-11 * max(1.0, maximum(abs, y1))
    classes = partition_twins_at!(x_sw, x, y1, tol1, sys, wt, p1, collect(1:n_osc))

    best_ci = argmax(length.(classes))
    clique_oscs = classes[best_ci]
    core_oscs = Int[]
    for (ci, cls) in enumerate(classes)
        ci == best_ci && continue
        append!(core_oscs, cls)
    end
    clique_size_valid(length(core_oscs), length(clique_oscs)) ||
        return false, Int[], Int[], 0

    # Verify surviving candidate clique across remaining sweep points 2:K
    p_checks = [ComplexF64.(p) for p in parameter_values]
    for pi in 2:length(p_checks)
        p = p_checks[pi]
        y_p = HC.evaluate(sys, x, p)
        tol_p = 1e-11 * max(1.0, maximum(abs, y_p))
        sub_classes = partition_twins_at!(x_sw, x, y_p, tol_p, sys, wt, p, clique_oscs)
        if length(sub_classes) > 1
            sub_best = argmax(length.(sub_classes))
            clique_oscs = sub_classes[sub_best]
            for (ci, cls) in enumerate(sub_classes)
                ci == sub_best && continue
                append!(core_oscs, cls)
            end
            clique_size_valid(length(core_oscs), length(clique_oscs)) ||
                return false, Int[], Int[], 0
        end
    end
    sort!(core_oscs)

    # Verify structural requirements on the clique oscillators (cubic local nonlinearity,
    # linear coupling to all other clique members and to core oscillators) at generic
    # Wirtinger start parameters so swept parameters crossing zero at midpoint are not missed.
    supports, coeffs = SLP.support_coefficients(
        HC.expressions(fixed_zw), collect(HC.variables(fixed_zw))
    )
    var_to_osc = zeros(Int, nvars)
    var_is_z = falses(nvars)
    for (o, (idx_z, iw)) in enumerate(wt.pairs)
        var_to_osc[idx_z] = o
        var_to_osc[iw] = o
        var_is_z[idx_z] = true
    end
    in_clique = falses(n_osc)
    for o in clique_oscs
        in_clique[o] = true
    end
    rep = clique_oscs[1]
    idx_z_r, iw_r = wt.pairs[rep]
    has_cubic_z = false
    has_cubic_w = false
    has_pump = false
    a_cub_z = zero(ComplexF64)
    for (eq_idx, prim, part) in ((idx_z_r, idx_z_r, iw_r), (iw_r, iw_r, idx_z_r))
        exps = supports[eq_idx]
        cs = coeffs[eq_idx]
        for col in 1:size(exps, 2)
            tot = 0
            other = false
            other_v = 0
            for v in 1:nvars
                e = Int(exps[v, col])
                e == 0 && continue
                tot += e
                if var_to_osc[v] != rep
                    other = true
                    other_v = v
                end
            end
            if other
                # Inter-oscillator coupling must be strictly linear (total degree 1)
                tot == 1 || return false, Int[], Int[], 0
                # Parametric/anisotropic clique coupling (z_i with w_j or w_i with z_j)
                # injects an effective local pump -(J/2)*w_i into the fixed-mean site equation.
                if in_clique[var_to_osc[other_v]] && (
                    (eq_idx == idx_z_r && !var_is_z[other_v]) ||
                    (eq_idx == iw_r && var_is_z[other_v])
                )
                    has_pump = true
                end
            else
                if tot == 3
                    if Int(exps[prim, col]) == 2 && Int(exps[part, col]) == 1
                        if eq_idx == idx_z_r
                            has_cubic_z = true
                            a_cub_z += ComplexF64(cs[col])
                        else
                            has_cubic_w = true
                        end
                    else
                        return false, Int[], Int[], 0
                    end
                elseif tot == 1 && Int(exps[part, col]) == 1
                    has_pump = true
                elseif tot > 1
                    return false, Int[], Int[], 0
                end
            end
        end
    end
    (has_cubic_z && has_cubic_w) || return false, Int[], Int[], 0

    # Also verify core equations couple linearly to clique oscillators
    for co in core_oscs
        ic, jc = wt.pairs[co]
        for eq_idx in (ic, jc)
            exps = supports[eq_idx]
            for col in 1:size(exps, 2)
                tot = 0
                touches_clique = false
                for v in 1:nvars
                    e = Int(exps[v, col])
                    e == 0 && continue
                    tot += e
                    in_clique[var_to_osc[v]] && (touches_clique = true)
                end
                if touches_clique && tot != 1
                    return false, Int[], Int[], 0
                end
            end
        end
    end

    # Damping guard on unpumped cliques across every sweep point:
    # require isotropic linear block (no hidden effective pump) and nonzero effective damping
    # Im(conj(a_cub) * b_eff) != 0 and tr(J_11 - J_12) != 0.
    if !has_pump
        (i1, j1) = wt.pairs[clique_oscs[1]]
        (i2, j2) = wt.pairs[clique_oscs[2]]
        z0 = zeros(Float64, nvars)
        for p in p_checks
            J0 = HC.jacobian(sys, z0, p)
            d11 = J0[i1, i1] - J0[i1, i2]
            d12 = J0[i1, j1] - J0[i1, j2]
            d21 = J0[j1, i1] - J0[j1, i2]
            d22 = J0[j1, j1] - J0[j1, j2]
            if abs(d11 - d22) > 1e-9 * max(1.0, abs(d11), abs(d22)) ||
                abs(d12 + d21) > 1e-9 * max(1.0, abs(d12), abs(d21))
                has_pump = true
                break
            end
            tr_eff = d11 + d22
            b_eff = ComplexF64(0.5 * real(tr_eff), 0.5 * real(d21 - d12))
            if abs(tr_eff) <= 1e-10 || abs(imag(conj(a_cub_z) * b_eff)) <= 1e-10
                return false, Int[], Int[], 0
            end
        end
    end
    k_max = has_pump ? 5 : 3
    return true, core_oscs, clique_oscs, k_max
end

"""
Generate all integer partitions of `N` into `k` positive parts `n_1 >= n_2 >= ... >= n_k >= 1`.
"""
function integer_partitions(N::Int, k::Int)::Vector{Vector{Int}}
    out = Vector{Int}[]
    buf = Vector{Int}(undef, k)
    function partition_recurse!(rem::Int, slots::Int, max_val::Int, pos::Int)
        if slots == 1
            if 1 <= rem <= max_val
                buf[pos] = rem
                push!(out, copy(buf))
            end
            return nothing
        end
        lo = cld(rem, slots)
        hi = min(max_val, rem - (slots - 1))
        for v in hi:-1:lo
            buf[pos] = v
            partition_recurse!(rem - v, slots - 1, v, pos + 1)
        end
        return nothing
    end
    partition_recurse!(N, k, N, 1)
    return out
end

function multinomial_orbit_size(N::Int, parts::Vector{Int})::Int
    acc = BigInt(factorial(big(N)))
    for m in parts
        acc ÷= factorial(big(m))
    end
    return acc > typemax(Int) ? typemax(Int) : Int(acc)
end

"""
Solve an `S_N` or `S_c x S_{N-c}` symmetric clique (`|core_oscs| <= 2`, `|clique_oscs| >= 5`)
via exact `k`-cluster collapse (`k <= k_max`), keeping core oscillators explicit and collapsing
the twin clique into `k` cluster amplitudes parameterized by integer multiplicities.
Returns `(Array{PhysicalPointSolutions,D}, CompletenessCertificate)`.
"""
function solve_clique_collapse(
    problem::HomotopyContinuationProblem,
    wt::WirtingerTransform,
    parameter_values,
    start_parameters::Vector{ComplexF64},
    core_oscs::Vector{Int},
    clique_oscs::Vector{Int},
    k_max::Int,
    run::HC.RunSettings,
    im_tol::Float64,
    tracker_opts::HC.TrackerOptions=HC.TrackerOptions(),
    endgame_opts::HC.EndgameOptions=HC.EndgameOptions(),
)
    vars_uv = collect(HC.variables(problem.system))
    pars_uv = collect(HC.parameters(problem.system))
    exprs_uv = HC.expressions(problem.system)
    nvars = length(vars_uv)
    n_pts = length(parameter_values)
    n_core = length(core_oscs)
    n_big = length(clique_oscs)
    out = Array{PhysicalPointSolutions,ndims(parameter_values)}(
        undef, size(parameter_values)
    )

    # Template equations for representative clique oscillator
    rep_osc = clique_oscs[1]
    i_rep, j_rep = wt.pairs[rep_osc]
    e_u_rep = exprs_uv[i_rep]
    e_v_rep = exprs_uv[j_rep]

    pt_sols = [Vector{Float64}[] for _ in 1:n_pts]
    pt_orbits = [Int[] for _ in 1:n_pts]
    total_paths = Int64(0)
    total_failed = Int64(0)
    total_col = Int64(0)
    targets_vec = vec(parameter_values)
    rng = Random.MersenneTwister(HC.seed(run))
    p_start = start_parameters

    max_k = min(k_max, n_big)
    parts_by_k = Vector{Vector{Vector{Int}}}(undef, 0)
    n_parts_tot = 0
    truncated = false
    for k in 1:max_k
        ps_k = integer_partitions(n_big, k)
        if n_parts_tot + length(ps_k) <= 1500
            push!(parts_by_k, ps_k)
            n_parts_tot += length(ps_k)
        else
            truncated = true
            break
        end
    end

    inv_nbig = 1.0 / n_big
    inv_nm1 = 1.0 / (n_big - 1)

    for (k, parts_k) in enumerate(parts_by_k)
        core_u = [HC.variable(Symbol(:__core_u_, m)) for m in 1:n_core]
        core_v = [HC.variable(Symbol(:__core_v_, m)) for m in 1:n_core]
        u_vars = [HC.variable(Symbol(:__cl_u_, c)) for c in 1:k]
        v_vars = [HC.variable(Symbol(:__cl_v_, c)) for c in 1:k]
        m_pars = [HC.variable(Symbol(:__cl_m_, c)) for c in 1:k]

        cl_vars = HC.Expression[]
        for m in 1:n_core
            push!(cl_vars, core_u[m], core_v[m])
        end
        for c in 1:k
            push!(cl_vars, u_vars[c], v_vars[c])
        end
        cl_pars = vcat(pars_uv, m_pars)

        sum_u = sum(m_pars[r] * u_vars[r] for r in 1:k)
        sum_v = sum(m_pars[r] * v_vars[r] for r in 1:k)

        base_core = Dict{HC.Expression,HC.Expression}()
        for m2 in 1:n_core
            io, jo = wt.pairs[core_oscs[m2]]
            base_core[vars_uv[io]] = core_u[m2]
            base_core[vars_uv[jo]] = core_v[m2]
        end

        cl_exprs = HC.Expression[]
        if n_core > 0
            sdict = copy(base_core)
            mean_u, mean_v = sum_u * inv_nbig, sum_v * inv_nbig
            for o in clique_oscs
                io, jo = wt.pairs[o]
                sdict[vars_uv[io]], sdict[vars_uv[jo]] = mean_u, mean_v
            end
            for co in core_oscs
                ic, jc = wt.pairs[co]
                push!(
                    cl_exprs,
                    HC.expand(HC.subs(exprs_uv[ic], sdict)),
                    HC.expand(HC.subs(exprs_uv[jc], sdict)),
                )
            end
        end

        for c in 1:k
            avg_u, avg_v = (sum_u - u_vars[c]) * inv_nm1, (sum_v - v_vars[c]) * inv_nm1
            sdict = copy(base_core)
            sdict[vars_uv[i_rep]], sdict[vars_uv[j_rep]] = u_vars[c], v_vars[c]
            for idx_o in 2:n_big
                io, jo = wt.pairs[clique_oscs[idx_o]]
                sdict[vars_uv[io]], sdict[vars_uv[jo]] = avg_u, avg_v
            end
            push!(
                cl_exprs,
                HC.expand(HC.subs(e_u_rep, sdict)),
                HC.expand(HC.subs(e_v_rep, sdict)),
            )
        end
        cl_sys = HC.System(cl_exprs; variables=cl_vars, parameters=cl_pars)

        n_cl_pairs = n_core + k
        wt_cl = WirtingerTransform([(2c - 1, 2c) for c in 1:n_cl_pairs])

        sweep_targets = Vector{Vector{ComplexF64}}(undef, n_pts * length(parts_k))
        t_idx = 0
        for part in parts_k, p in targets_vec
            t_idx += 1
            vec_p = Vector{ComplexF64}(undef, length(p) + k)
            @inbounds for j in eachindex(p)
                vec_p[j] = ComplexF64(p[j])
            end
            @inbounds for c in 1:k
                vec_p[length(p) + c] = ComplexF64(part[c], 0.0)
            end
            sweep_targets[t_idx] = vec_p
        end

        best_raw = Vector{Vector{Vector{ComplexF64}}}()
        best_paths = Int64(0)
        best_failed = typemax(Int64)
        best_col = typemax(Int64)
        base_seed = UInt64(HC.seed(run))

        for attempt in 1:3
            m_start = [
                complex(Float64(n_big) / k, 0.0) *
                (1.0 + 0.35 * (0.5 + 0.5 * rand(rng)) * cis(2π * rand(rng))) for _ in 1:k
            ]
            p_cl_start = vcat(p_start, m_start)
            fixed_cl = HC.fix_parameters(cl_sys, p_cl_start)
            poly_cl, used_w = apply_wirtinger(fixed_cl, wt_cl, AutoCoordinates())
            attempt_seed = UInt32(
                mod(base_seed + UInt64(attempt - 1) * UInt64(2654435761), UInt64(1) << 32)
            )
            res0 = HC.solve(
                poly_cl,
                HC.Polyhedral(; tracker_options=tracker_opts, endgame_options=endgame_opts);
                executor=HC.executor(run),
                seed=attempt_seed,
                show_progress=false,
            )
            starts_k = HC.solutions(res0)
            used_w && from_wirtinger!(starts_k, wt_cl)
            paths_k = Int64(length(starts_k)) * Int64(length(parts_k)) * Int64(n_pts)
            failed_k = Int64(HC.statistics(res0).failed)
            col_k = Int64(HC.statistics(res0).coincident_paths)

            if isempty(starts_k)
                if attempt == 1 || failed_k + col_k < best_failed + best_col
                    best_raw = Vector{Vector{Vector{ComplexF64}}}()
                    best_paths = paths_k
                    best_failed = failed_k
                    best_col = col_k
                end
                failed_k == 0 && col_k == 0 && break
                continue
            end

            raw_attempt, sweep_failed, sweep_col = run_parameter_sweep(
                cl_sys,
                starts_k,
                p_cl_start,
                sweep_targets;
                executor=HC.executor(run),
                seed=attempt_seed,
                tracker_options=tracker_opts,
                endgame_options=endgame_opts,
            )
            failed_k += sweep_failed
            col_k += sweep_col

            if attempt == 1 || failed_k + col_k < best_failed + best_col
                best_raw = raw_attempt
                best_paths = paths_k
                best_failed = failed_k
                best_col = col_k
            end
            failed_k == 0 && col_k == 0 && break
        end

        total_paths += best_paths
        total_failed += best_failed
        total_col += best_col
        isempty(best_raw) && continue
        raw_k = best_raw

        c_off = 2 * n_core
        t_idx = 0
        for part in parts_k
            orb = multinomial_orbit_size(n_big, part)
            # Group contiguous indices with identical multiplicity for deterministic canonicalization
            eq_runs = Tuple{Int,Int}[]
            r_lo = 1
            while r_lo <= k
                r_hi = r_lo
                while r_hi < k && part[r_hi + 1] == part[r_lo]
                    r_hi += 1
                end
                push!(eq_runs, (r_lo, r_hi))
                r_lo = r_hi + 1
            end
            for pt in 1:n_pts
                t_idx += 1
                sols_here = raw_k[t_idx]
                for s in sols_here
                    all(x -> isfinite(x) && abs(imag(x)) < im_tol, s) || continue
                    # Extract cluster (u, v) pairs and require genuinely distinct clusters
                    cl_uv = Vector{Tuple{Float64,Float64}}(undef, k)
                    @inbounds for c in 1:k
                        cl_uv[c] = (real(s[c_off + 2c - 1]), real(s[c_off + 2c]))
                    end
                    distinct = true
                    for a in 1:k, b in (a + 1):k
                        ua, va = cl_uv[a]
                        ub, vb = cl_uv[b]
                        du = ua - ub
                        dv = va - vb
                        sc = max(1.0, ua * ua + va * va, ub * ub + vb * vb)
                        if du * du + dv * dv < 1e-10 * sc
                            distinct = false
                            break
                        end
                    end
                    distinct || continue
                    # Deterministically sort clusters within each equal-multiplicity run so all
                    # permutations of equal parts collapse to one canonical representative.
                    for (r_lo, r_hi) in eq_runs
                        if r_hi > r_lo
                            sub = @view cl_uv[r_lo:r_hi]
                            sort!(sub)
                        end
                    end

                    full_v = Vector{Float64}(undef, nvars)
                    for m in 1:n_core
                        io, jo = wt.pairs[core_oscs[m]]
                        full_v[io] = real(s[2m - 1])
                        full_v[jo] = real(s[2m])
                    end
                    pos = 0
                    for c in 1:k
                        uc, vc = cl_uv[c]
                        for _ in 1:part[c]
                            pos += 1
                            io, jo = wt.pairs[clique_oscs[pos]]
                            full_v[io] = uc
                            full_v[jo] = vc
                        end
                    end
                    if !contains_near_real(pt_sols[pt], full_v, 1e-10)
                        push!(pt_sols[pt], full_v)
                        push!(pt_orbits[pt], orb)
                    end
                end
            end
        end
    end

    total_unique = Int64(0)
    for pt in 1:n_pts
        out[pt] = PhysicalPointSolutions(pt_sols[pt], nvars; orbit_sizes=pt_orbits[pt])
        total_unique += length(pt_sols[pt])
    end

    complete_partitions = !truncated && (max_k == k_max)
    level = if total_failed == 0 && total_col == 0 && complete_partitions
        CompletenessLevel.PROVEN_HOMOTOPY
    else
        CompletenessLevel.INCOMPLETE
    end
    lbl = if n_core == 0
        "auto_sn_cluster_collapse_N$n_big"
    else
        "auto_sc_sn_cluster_collapse_$(n_core)+$n_big"
    end
    cert = CompletenessCertificate(;
        level,
        method=lbl,
        paths_tracked=total_paths,
        unique_finite=total_unique,
        failed=total_failed,
        unresolved_collisions=total_col,
    )
    return out, cert
end

# ---------------------------------------------------------------------------
# 5. Fill-Safe Interface-Checked Linear Schur Pre-Elimination
# ---------------------------------------------------------------------------

"""
Detect strictly linear variables `L_elim` that can be safely eliminated via numerical Schur
complement without rank inflation:
- For each connected component `C_L` of linear variables with affine pivot equations `E_C`,
  let `∂C_L ⊆ C_L` be the interface variables appearing in nonlinear equations and `N(C_L)`
  be the nonlinear variables coupled to `C_L`.
- If `|∂C_L| >= |N(C_L)|`, eliminate all of `C_L`.
- Else if `|C_L| > |∂C_L|`, eliminate only the interior `C_L \\ ∂C_L` (zero rank inflation!).
Returns `(elim_vars, keep_vars, pivot_eqs, rem_eqs)` or empty `elim_vars` if none apply.
"""
function detect_fill_safe_linear_schur(
    problem::HomotopyContinuationProblem,
    p_sample::AbstractVector{<:Number},
    parameter_values=(),
)::Tuple{Vector{Int},Vector{Int},Vector{Int},Vector{Int}}
    fixed_uv = HC.fix_parameters(problem.system, p_sample)
    vars = collect(HC.variables(fixed_uv))
    exprs = HC.expressions(fixed_uv)
    nvars = length(vars)
    (nvars >= 6 && length(exprs) == nvars) || return Int[], Int[], Int[], Int[]

    supports, _ = SLP.support_coefficients(exprs, vars)
    # 1. Identify strictly linear variables across start + sweep sample points
    is_lin_var = trues(nvars)
    var_seen = falses(nvars)
    is_aff_eq = trues(nvars)
    sample_sups = Vector{Vector{Matrix{Int32}}}([supports])
    if !isempty(parameter_values)
        for pt in (first(parameter_values), last(parameter_values))
            fixed_pt = HC.fix_parameters(problem.system, ComplexF64.(pt))
            spt, _ = SLP.support_coefficients(
                HC.expressions(fixed_pt), collect(HC.variables(fixed_pt))
            )
            push!(sample_sups, spt)
        end
    end
    for sups in sample_sups, eq in 1:nvars
        exps = sups[eq]
        for col in 1:size(exps, 2)
            tot = 0
            for v in 1:nvars
                tot += Int(exps[v, col])
            end
            if tot > 1
                is_aff_eq[eq] = false
                for v in 1:nvars
                    exps[v, col] != 0 && (is_lin_var[v] = false)
                end
            elseif tot == 1
                for v in 1:nvars
                    exps[v, col] != 0 && (var_seen[v] = true)
                end
            end
        end
    end
    for v in 1:nvars
        var_seen[v] || (is_lin_var[v] = false)
    end
    n_lin = count(is_lin_var)
    (n_lin >= 2 && n_lin < nvars) || return Int[], Int[], Int[], Int[]

    # Precompute equation-variable incidence matrix once (eliminates repeated support scans)
    inc = falses(nvars, nvars)
    @inbounds for eq in 1:nvars, v in 1:nvars
        inc[eq, v] = any(!iszero, @view supports[eq][v, :])
    end

    # 2. Find linear-variable / affine-equation matching
    lin_vars = findall(is_lin_var)
    aff_eqs = Int[eq for eq in 1:nvars if is_aff_eq[eq] && any(v -> inc[eq, v], lin_vars)]
    isempty(aff_eqs) && return Int[], Int[], Int[], Int[]

    lin_pos = zeros(Int, nvars)
    for (i, v) in enumerate(lin_vars)
        lin_pos[v] = i
    end
    adj_lin = [Int[] for _ in 1:n_lin]
    eq_lin_vars = [Int[] for _ in eachindex(aff_eqs)]
    eq_nl_vars = [Int[] for _ in eachindex(aff_eqs)]
    for (ei, eq) in enumerate(aff_eqs)
        for v in 1:nvars
            inc[eq, v] || continue
            push!(
                is_lin_var[v] ? eq_lin_vars[ei] : eq_nl_vars[ei],
                is_lin_var[v] ? lin_pos[v] : v,
            )
        end
        lv = eq_lin_vars[ei]
        for a in eachindex(lv), b in (a + 1):length(lv)
            u, w = lv[a], lv[b]
            w in adj_lin[u] || push!(adj_lin[u], w)
            u in adj_lin[w] || push!(adj_lin[w], u)
        end
    end

    is_interface = BitVector(
        any(eq -> !is_aff_eq[eq] && inc[eq, v], 1:nvars) for v in lin_vars
    )

    visited = falses(n_lin)
    elim_vars = Int[]
    pivot_eqs = Int[]
    for start in 1:n_lin
        visited[start] && continue
        comp = Int[start]
        visited[start] = true
        q = 1
        while q <= length(comp)
            u = comp[q]
            q += 1
            for w in adj_lin[u]
                if !visited[w]
                    visited[w] = true
                    push!(comp, w)
                end
            end
        end
        comp_mask = falses(n_lin)
        for u in comp
            comp_mask[u] = true
        end
        comp_eq_idx = Int[
            ei for ei in eachindex(aff_eqs) if
            !isempty(eq_lin_vars[ei]) && all(u -> comp_mask[u], eq_lin_vars[ei])
        ]
        length(comp_eq_idx) == length(comp) || continue
        comp_eqs = aff_eqs[comp_eq_idx]

        # Nonlinear neighborhood N(C_L)
        nl_nbrs = falses(nvars)
        for ei in comp_eq_idx, v in eq_nl_vars[ei]
            nl_nbrs[v] = true
        end
        for eq in 1:nvars
            is_aff_eq[eq] && continue
            any(u -> inc[eq, lin_vars[u]], comp) || continue
            for v in 1:nvars
                (!is_lin_var[v] && inc[eq, v]) && (nl_nbrs[v] = true)
            end
        end

        n_iface = count(u -> is_interface[u], comp)
        n_nl_nbrs = count(nl_nbrs)
        # Eliminate when interface-dominated OR a small rank-r linear hub (1-2 linear cavity
        # modes, <= 4 vars) coupled to <= 10 nonlinear oscillators (<= 20 vars): the Schur
        # complement adds strictly linear coupling and immediately unlocks ProductStart.
        if n_iface >= n_nl_nbrs || (length(comp) <= 4 && n_nl_nbrs <= 20)
            append!(elim_vars, lin_vars[comp])
            append!(pivot_eqs, comp_eqs)
        elseif length(comp) > n_iface
            int_vars = Int[lin_vars[u] for u in comp if !is_interface[u]]
            int_eqs = Int[
                eq for eq in comp_eqs if !any(v -> !is_lin_var[v] && inc[eq, v], 1:nvars) &&
                    any(v -> inc[eq, v], int_vars)
            ]
            if length(int_eqs) == length(int_vars) && !isempty(int_vars)
                append!(elim_vars, int_vars)
                append!(pivot_eqs, int_eqs)
            end
        end
    end

    length(elim_vars) >= 2 || return Int[], Int[], Int[], Int[]
    sort!(elim_vars)
    sort!(pivot_eqs)
    keep_vars = setdiff(1:nvars, elim_vars)
    rem_eqs = setdiff(1:nvars, pivot_eqs)
    return elim_vars, keep_vars, pivot_eqs, rem_eqs
end

abstract type SchurBlocksResult end

struct SingularSchurBlock <: SchurBlocksResult end

struct SchurBlocks <: SchurBlocksResult
    F_lu::LinearAlgebra.LU{ComplexF64,Matrix{ComplexF64},Vector{Int}}
    A1N::Matrix{ComplexF64}
    b1::Vector{ComplexF64}
    S::Matrix{ComplexF64}
    c_vec::Vector{ComplexF64}
end

function extract_schur_blocks(
    sys,
    z0::Vector{Float64},
    p::Vector{ComplexF64},
    pivot_eqs::Vector{Int},
    elim_vars::Vector{Int},
    keep_vars::Vector{Int},
    rem_eqs::Vector{Int},
)::SchurBlocksResult
    J0 = HC.jacobian(sys, z0, p)
    F0 = HC.evaluate(sys, z0, p)
    M1 = ComplexF64[J0[r, c] for r in pivot_eqs, c in elim_vars]
    sv = svdvals(M1)
    (isempty(sv) || sv[end] <= 1e-10 * max(1.0, sv[1])) && return SingularSchurBlock()
    A1N = ComplexF64[J0[r, c] for r in pivot_eqs, c in keep_vars]
    b1 = ComplexF64[F0[r] for r in pivot_eqs]
    M2 = ComplexF64[J0[r, c] for r in rem_eqs, c in elim_vars]
    F_lu = LinearAlgebra.lu(M1)
    S = -M2 * (F_lu \ A1N)
    c_vec = -M2 * (F_lu \ b1)
    return SchurBlocks(F_lu, A1N, b1, S, c_vec)
end

function pack_schur_parameters(
    p_base::AbstractVector,
    S::Matrix{ComplexF64},
    c_vec::Vector{ComplexF64},
    S_nz::Vector{Tuple{Int,Int}},
    c_nz::Vector{Int},
)::Vector{ComplexF64}
    np = length(p_base)
    ns = length(S_nz)
    nc = length(c_nz)
    out = Vector{ComplexF64}(undef, np + ns + nc)
    @inbounds for k in 1:np
        out[k] = ComplexF64(p_base[k])
    end
    @inbounds for (k, (i, j)) in enumerate(S_nz)
        out[np + k] = S[i, j]
    end
    @inbounds for (k, i) in enumerate(c_nz)
        out[np + ns + k] = c_vec[i]
    end
    return out
end

# Drop Float64 cancellation residuals (e.g. ~1e-16 * w_j from numerical Schur blocks
# under Wirtinger (ei +/- im*ej)) so Polyhedral mixed-volume sees the true support.
function prune_wirtinger_noise(sys::HC.System; rel_tol::Float64=1e-14)::HC.System
    vars = collect(HC.variables(sys))
    exprs = collect(HC.expressions(sys))
    nvars = length(vars)
    supports, coeffs = SLP.support_coefficients(exprs, vars)
    pruned = Vector{HC.Expression}(undef, length(exprs))
    dropped_any = false
    for eq in eachindex(exprs)
        exps = supports[eq]
        cs = coeffs[eq]
        max_c = maximum(abs, cs; init=0.0)
        thresh = rel_tol * max_c
        keep = Int[col for col in eachindex(cs) if abs(cs[col]) > thresh]
        if length(keep) == length(cs)
            pruned[eq] = exprs[eq]
        else
            dropped_any = true
            acc = HC.Expression(0)
            for col in keep
                term = HC.Expression(cs[col])
                for v in 1:nvars
                    e = Int(exps[v, col])
                    e == 0 && continue
                    term = e == 1 ? term * vars[v] : term * vars[v]^e
                end
                acc = acc + term
            end
            pruned[eq] = acc
        end
    end
    return dropped_any ? HC.System(pruned; variables=vars) : sys
end

abstract type LinearSchurSolveResult end

struct SchurDeclined <: LinearSchurSolveResult end

struct SchurSolved{Sol} <: LinearSchurSolveResult
    solutions::Sol
    certificate::CompletenessCertificate
end

"""
Execute Fill-Safe Linear Schur Pre-Elimination on `problem`:
eliminates `elim_vars` numerically via `M_1(p_k)^{-1}` at each sweep point (zero symbolic
matrix inversion, checking `cond(M_1) < 1e10`), solves the reduced `|keep_vars|`-variable
system, and back-substitutes `x_L = -M_1(p_k) \\ (A_{1N}(p_k) x_N + b_1(p_k))`.
Returns `SchurSolved` or `SchurDeclined` if inapplicable or near a resonance pole.
"""
function try_linear_schur_solve(
    problem::HomotopyContinuationProblem,
    wt::WirtingerTransform,
    parameter_values,
    start_parameters::Vector{ComplexF64},
    alg::AutoStart,
    run::HC.RunSettings,
    compile::HC.CompileMode.T,
    storage::AbstractStoragePolicy,
    im_tol::Float64,
    tracker_opts::HC.TrackerOptions=HC.TrackerOptions(),
    endgame_opts::HC.EndgameOptions=HC.EndgameOptions();
    sys=problem.system,
)::LinearSchurSolveResult
    elim_vars, keep_vars, pivot_eqs, rem_eqs = detect_fill_safe_linear_schur(
        problem, start_parameters, parameter_values
    )
    isempty(elim_vars) && return SchurDeclined()

    nvars = HC.nvariables(problem.system)
    nL = length(elim_vars)
    nN = length(keep_vars)
    targets_vec = vec(parameter_values)
    n_pts = length(targets_vec)

    # Extract numerical linear blocks at start & every sweep point and verify conditioning
    z0 = zeros(Float64, nvars)
    st_blocks = extract_schur_blocks(
        sys, z0, start_parameters, pivot_eqs, elim_vars, keep_vars, rem_eqs
    )
    st_blocks isa SchurBlocks || return SchurDeclined()
    S_st, c_st = st_blocks.S, st_blocks.c_vec

    F_lu_list = Vector{LinearAlgebra.LU{ComplexF64,Matrix{ComplexF64},Vector{Int}}}(
        undef, n_pts
    )
    A1N_list = Vector{Matrix{ComplexF64}}(undef, n_pts)
    b1_list = Vector{Vector{ComplexF64}}(undef, n_pts)
    S_list = Vector{Matrix{ComplexF64}}(undef, n_pts)
    c_list = Vector{Vector{ComplexF64}}(undef, n_pts)

    for (ti, p) in enumerate(targets_vec)
        blks = extract_schur_blocks(
            sys, z0, ComplexF64.(p), pivot_eqs, elim_vars, keep_vars, rem_eqs
        )
        blks isa SchurBlocks || return SchurDeclined()
        F_lu_list[ti] = blks.F_lu
        A1N_list[ti] = blks.A1N
        b1_list[ti] = blks.b1
        S_list[ti] = blks.S
        c_list[ti] = blks.c_vec
    end

    # Identify structurally nonzero entries of S and c across start + sweep
    S_nz = Tuple{Int,Int}[]
    for j in 1:nN, i in 1:nN
        nz = abs(S_st[i, j]) > 1e-13 || any(S -> abs(S[i, j]) > 1e-13, S_list)
        nz && push!(S_nz, (i, j))
    end
    c_nz = Int[]
    for i in 1:nN
        nz = abs(c_st[i]) > 1e-13 || any(cv -> abs(cv[i]) > 1e-13, c_list)
        nz && push!(c_nz, i)
    end

    # Build reduced parametric system F_red(x_N; p, S_nz, c_nz)
    vars_all = collect(HC.variables(problem.system))
    pars_all = collect(HC.parameters(problem.system))
    exprs_all = HC.expressions(problem.system)
    zero_elim = Dict{HC.Expression,HC.Expression}(
        vars_all[v] => HC.Expression(0) for v in elim_vars
    )
    red_vars = vars_all[keep_vars]
    s_pars = [HC.variable(Symbol(:__schur_S_, k)) for k in eachindex(S_nz)]
    c_pars = [HC.variable(Symbol(:__schur_c_, k)) for k in eachindex(c_nz)]
    red_pars = vcat(pars_all, s_pars, c_pars)

    red_exprs = HC.Expression[HC.subs(exprs_all[e], zero_elim) for e in rem_eqs]
    for (k, (i, j)) in enumerate(S_nz)
        red_exprs[i] = red_exprs[i] + s_pars[k] * red_vars[j]
    end
    for (k, i) in enumerate(c_nz)
        red_exprs[i] = red_exprs[i] + c_pars[k]
    end
    red_exprs = HC.Expression[HC.expand(e) for e in red_exprs]
    red_sys = HC.System(red_exprs; variables=red_vars, parameters=red_pars)

    # Build augmented start & target parameter vectors without generator splatting
    p_red_start = pack_schur_parameters(start_parameters, S_st, c_st, S_nz, c_nz)
    p_red_targets = Vector{Vector{ComplexF64}}(undef, n_pts)
    for ti in 1:n_pts
        p_red_targets[ti] = pack_schur_parameters(
            targets_vec[ti], S_list[ti], c_list[ti], S_nz, c_nz
        )
    end

    # Local Wirtinger pairs inside keep_vars (only when equations stay aligned with keep_vars)
    red_pairs = Tuple{Int,Int}[]
    if keep_vars == rem_eqs
        keep_map = Dict{Int,Int}(v => idx for (idx, v) in enumerate(keep_vars))
        for (idx_z, iw) in wt.pairs
            if haskey(keep_map, idx_z) && haskey(keep_map, iw)
                push!(red_pairs, (keep_map[idx_z], keep_map[iw]))
            end
        end
    end
    wt_red = WirtingerTransform(red_pairs)

    # Solve reduced system via Wirtinger Polyhedral / ProductStart + ParameterSweep
    fixed_red_start = HC.fix_parameters(red_sys, p_red_start)
    red_zw, used_w = apply_wirtinger(fixed_red_start, wt_red, AutoCoordinates())
    if used_w
        red_zw = prune_wirtinger_noise(red_zw)
    end
    rng = Random.MersenneTwister(HC.seed(run))
    # For <= 4 remaining oscillators (nN <= 8), Wirtinger Polyhedral hits the exact BKK root
    # count with zero paths to infinity on rank-deficient Schur complements (avoiding 5^N
    # diverging-path overhead); use ProductStart for larger reduced cores (nN >= 10).
    prod_res = if used_w && nN >= 10
        try_build_product_start(
            red_zw,
            red_pairs,
            alg,
            rng;
            tracker_options=tracker_opts,
            endgame_options=endgame_opts,
        )
    else
        NoProductStart("", 0)
    end
    if prod_res isa NoProductStart && prod_res.reason == "exceeds_max_paths"
        @warn "AutoStart (linear Schur reduced) estimated $(prod_res.estimated_paths) paths (> max_paths=$(alg.max_paths)). Returning INCOMPLETE."
        cert = CompletenessCertificate(;
            level=CompletenessLevel.INCOMPLETE,
            method="auto_linear_schur_exceeds_max_paths",
            paths_tracked=0,
        )
        return SchurSolved(empty_solutions(storage, parameter_values, nvars), cert)
    end
    exec = HC.executor(run)
    start_sols, warmup_paths, tot_fail, tot_col, _ = solve_autostart_system(
        red_zw,
        wt_red,
        used_w,
        prod_res,
        compile;
        executor=exec,
        seed=HC.seed(run),
        tracker_options=tracker_opts,
        endgame_options=endgame_opts,
    )

    check_all_solutions_budget(storage, n_pts, length(start_sols), nvars)

    compiled_red = compile_homotopy_system(red_sys, compile, exec)
    raw_red, sweep_fail, sweep_col = run_parameter_sweep(
        compiled_red,
        start_sols,
        p_red_start,
        p_red_targets;
        executor=exec,
        seed=HC.seed(run),
        show_progress=HC.show_progress(run),
        tracker_options=tracker_opts,
        endgame_options=endgame_opts,
    )
    tot_fail += sweep_fail
    tot_col += sweep_col

    # Back-substitute x_L = -M1 \ (A1N * x_N + b1) into full nvars vector
    tot_uniq = Int64(0)
    out = if storage isa PhysicalOnly
        full_cache = HC.NewtonCache(problem.system)
        out_phys = Array{PhysicalPointSolutions,ndims(parameter_values)}(
            undef, size(parameter_values)
        )
        for ti in 1:n_pts
            F_lu, A1N, b1 = F_lu_list[ti], A1N_list[ti], b1_list[ti]
            reals = Vector{Float64}[]
            for xN in raw_red[ti]
                all(c -> isfinite(c) && abs(imag(c)) < im_tol, xN) || continue
                xL = -(F_lu \ (A1N * xN .+ b1))
                all(c -> isfinite(c) && abs(imag(c)) < im_tol, xL) || continue
                full_c = Vector{ComplexF64}(undef, nvars)
                @inbounds for (k, v) in enumerate(keep_vars)
                    full_c[v] = ComplexF64(real(xN[k]), 0.0)
                end
                @inbounds for (k, v) in enumerate(elim_vars)
                    full_c[v] = ComplexF64(real(xL[k]), 0.0)
                end
                nr = HC.newton(
                    full_cache,
                    full_c,
                    targets_vec[ti];
                    atol=1e-13,
                    rtol=1e-13,
                    max_iters=4,
                )
                sol_use = HC.is_success(nr) ? HC.solution(nr) : full_c
                if all(c -> isfinite(c) && abs(imag(c)) < im_tol, sol_use)
                    push!(reals, Float64[real(c) for c in sol_use])
                end
            end
            deduped = deduplicate_real_solutions!(reals; tol=1e-6)
            out_phys[ti] = PhysicalPointSolutions(deduped, nvars)
            tot_uniq += length(deduped)
        end
        out_phys
    else
        out_all = Array{Vector{Vector{ComplexF64}},ndims(parameter_values)}(
            undef, size(parameter_values)
        )
        for ti in 1:n_pts
            F_lu, A1N, b1 = F_lu_list[ti], A1N_list[ti], b1_list[ti]
            sols_ti = Vector{ComplexF64}[]
            for xN in raw_red[ti]
                all(isfinite, xN) || continue
                xL = -(F_lu \ (A1N * xN .+ b1))
                all(isfinite, xL) || continue
                full_c = Vector{ComplexF64}(undef, nvars)
                @inbounds for (k, v) in enumerate(keep_vars)
                    full_c[v] = xN[k]
                end
                @inbounds for (k, v) in enumerate(elim_vars)
                    full_c[v] = xL[k]
                end
                push!(sols_ti, full_c)
            end
            out_all[ti] = sols_ti
            tot_uniq += length(sols_ti)
        end
        out_all
    end
    cert = CompletenessCertificate(;
        level=homotopy_completeness_level(tot_fail, tot_col),
        method="auto_linear_schur_$(nL)elim",
        paths_tracked=warmup_paths + Int64(length(start_sols)) * Int64(n_pts),
        unique_finite=tot_uniq,
        failed=tot_fail,
        unresolved_collisions=tot_col,
    )
    return SchurSolved(out, cert)
end
