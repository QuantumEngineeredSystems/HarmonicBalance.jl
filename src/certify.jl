"""
Rigorous a posteriori certification of periodic orbits in Fourier space via the
radii-polynomial (Urabe / Newton-Kantorovich) theorem in the Banach algebra ``\\ell^1``.

Reference: A. Hungria, J.-P. Lessard, J. D. Mireles James, "Rigorous numerics for analytic
solutions of differential equations: the radii polynomial approach", Math. Comp. 85 (2016),
1427-1459; M. Urabe, "Galerkin's procedure for nonlinear periodic systems", Arch. Rational
Mech. Anal. 20 (1965), 120-152.
"""

const _EMPTY_SLP_SEQ = SLP.build_instruction_sequence_from_expressions(
    SLP.Expression[SLP.Expression(0.0)], SLP.Expression[], SLP.Expression[], false
)

struct _ODEVerifier
    n::Int
    has_velocity_nonlinearity::Bool
    linear_time_dep::Bool
    max_degree::Int
    n_swept::Int
    M_is_const::Bool
    M_const::Matrix{Float64}
    M_seq::SLP.InstructionSequence
    N_eval_seq::SLP.InstructionSequence
    N_jac_seq::SLP.InstructionSequence
    monomial_is_const::Bool
    const_deg_coeffs::Vector{Pair{Int,Float64}}
    monomial_seq::SLP.InstructionSequence
    monomial_deg::Vector{Int}
    monomial_time_dep::BitVector
    freq_direct::Bool
    freq_swept_idx::Vector{Int}
    freq_scale::Vector{Float64}
    ansatz_freq_seq::SLP.InstructionSequence
    cs_direct::Bool
    cs_direct_idx::Vector{Int}
    ansatz_cs_seq::SLP.InstructionSequence
    ansatz_offsets::Vector{Int} # length n + 1; variable j owns components offsets[j]:(offsets[j+1]-1)
end

# Precompute real/imag DFT matrices E_re[k+1, m+1] + i*E_im[k+1, m+1] = (1/N) * exp(-2πi k m / N)
# for k in 0:Kmax so the DFT uses real BLAS `dgemm` directly on `Float64` grids.
function _dft_matrices(Kmax::Int, N::Int)
    E_re = Matrix{Float64}(undef, Kmax + 1, N)
    E_im = Matrix{Float64}(undef, Kmax + 1, N)
    invN = 1.0 / N
    @inbounds for m in 0:(N - 1)
        E_re[1, m + 1] = invN
        E_im[1, m + 1] = 0.0
        if Kmax >= 1
            step = cis(-2π * m * invN)
            cur = step * invN
            for k in 1:Kmax
                E_re[k + 1, m + 1] = real(cur)
                E_im[k + 1, m + 1] = imag(cur)
                cur *= step
            end
        end
    end
    return E_re, E_im
end

function _base_frequency(freqs::Vector{Float64}; tol=1e-9, max_den=1000)
    ref = 0.0
    for f in freqs
        if abs(f) > tol
            ref = abs(f)
            break
        end
    end
    ref == 0.0 && throw(ArgumentError("Cannot certify a system with no nonzero harmonics."))
    g = Rational{Int}(1, 1)
    first_nz = true
    for f in freqs
        af = abs(f)
        af > tol || continue
        r = rationalize(Int, af / ref; tol)
        denominator(r) <= max_den || throw(
            ArgumentError(
                "Radii-polynomial certification requires commensurate harmonics."
            ),
        )
        g = first_nz ? r : gcd(g, r)
        first_nz = false
    end
    return ref * float(g)
end

function _try_eval_const(expr, rules_vals::Dict{Symbol,Float64})::Union{Nothing,Float64}
    val = unwrap(expr)
    val isa Number && return Float64(real(val))
    if SymbolicUtils.isconst(val)
        c = SymbolicUtils.unwrap_const(val)
        return c isa Number ? Float64(real(c)) : nothing
    end
    if !SymbolicUtils.iscall(val)
        s = Symbol(val)
        return haskey(rules_vals, s) ? rules_vals[s] : nothing
    end
    op = SymbolicUtils.operation(val)
    args = SymbolicUtils.arguments(val)
    if op === (+)
        acc = 0.0
        for a in args
            v = _try_eval_const(a, rules_vals)
            isnothing(v) && return nothing
            acc += v
        end
        return acc
    elseif op === (*)
        acc = 1.0
        for a in args
            v = _try_eval_const(a, rules_vals)
            isnothing(v) && return nothing
            acc *= v
        end
        return acc
    elseif op === (-)
        a1 = _try_eval_const(args[1], rules_vals)
        isnothing(a1) && return nothing
        length(args) == 1 && return -a1
        a2 = _try_eval_const(args[2], rules_vals)
        isnothing(a2) && return nothing
        return a1 - a2
    elseif op === (/)
        a1 = _try_eval_const(args[1], rules_vals)
        a2 = _try_eval_const(args[2], rules_vals)
        (isnothing(a1) || isnothing(a2)) && return nothing
        return a1 / a2
    elseif op === (^)
        a1 = _try_eval_const(args[1], rules_vals)
        a2 = _try_eval_const(args[2], rules_vals)
        (isnothing(a1) || isnothing(a2)) && return nothing
        return a1^a2
    elseif op === sin
        a1 = _try_eval_const(args[1], rules_vals)
        return isnothing(a1) ? nothing : sin(a1)
    elseif op === cos
        a1 = _try_eval_const(args[1], rules_vals)
        return isnothing(a1) ? nothing : cos(a1)
    elseif op === tan
        a1 = _try_eval_const(args[1], rules_vals)
        return isnothing(a1) ? nothing : tan(a1)
    elseif op === exp
        a1 = _try_eval_const(args[1], rules_vals)
        return isnothing(a1) ? nothing : exp(a1)
    elseif op === log
        a1 = _try_eval_const(args[1], rules_vals)
        return isnothing(a1) ? nothing : log(a1)
    elseif op === sqrt
        a1 = _try_eval_const(args[1], rules_vals)
        return isnothing(a1) ? nothing : sqrt(a1)
    elseif op === sinh
        a1 = _try_eval_const(args[1], rules_vals)
        return isnothing(a1) ? nothing : sinh(a1)
    elseif op === cosh
        a1 = _try_eval_const(args[1], rules_vals)
        return isnothing(a1) ? nothing : cosh(a1)
    elseif op === tanh
        a1 = _try_eval_const(args[1], rules_vals)
        return isnothing(a1) ? nothing : tanh(a1)
    end
    return nothing
end

function _is_symbolic_one(x)::Bool
    u = unwrap(x)
    u isa Number && return isone(u)
    if SymbolicUtils.isconst(u)
        c = SymbolicUtils.unwrap_const(u)
        return c isa Number && isone(c)
    end
    return false
end

function _ode_needs_expand_derivatives(expr, state_idx::Dict{Any,Int})::Bool
    val = unwrap(expr)
    SymbolicUtils.iscall(val) || return false
    haskey(state_idx, val) && return false
    op = SymbolicUtils.operation(val)
    if op isa Symbolics.Differential
        return true
    end
    for a in SymbolicUtils.arguments(val)
        _ode_needs_expand_derivatives(a, state_idx) && return true
    end
    return false
end

function _try_parse_linear_freq(
    expr, swept_idx_map::Dict{Symbol,Int}, rules_vals::Dict{Symbol,Float64}
)::Tuple{Bool,Int,Float64}
    cval = _try_eval_const(expr, rules_vals)
    if !isnothing(cval)
        return (true, 0, cval)
    end
    val = unwrap(expr)
    if !SymbolicUtils.iscall(val)
        s = Symbol(val)
        idx = get(swept_idx_map, s, 0)
        return idx > 0 ? (true, idx, 1.0) : (false, 0, 0.0)
    end
    op = SymbolicUtils.operation(val)
    if op === (*)
        scale = 1.0
        s_idx = 0
        for a in SymbolicUtils.arguments(val)
            ca = _try_eval_const(a, rules_vals)
            if !isnothing(ca)
                scale *= ca
            elseif !SymbolicUtils.iscall(a)
                idx = get(swept_idx_map, Symbol(a), 0)
                (idx > 0 && s_idx == 0) || return (false, 0, 0.0)
                s_idx = idx
            else
                return (false, 0, 0.0)
            end
        end
        return s_idx > 0 ? (true, s_idx, scale) : (false, 0, 0.0)
    end
    return (false, 0, 0.0)
end

function _add_sig_power!(sig_buf::Vector{Pair{Int,Int}}, idx::Int, p::Int)
    for k in eachindex(sig_buf)
        if sig_buf[k].first == idx
            sig_buf[k] = idx => (sig_buf[k].second + p)
            return nothing
        end
    end
    push!(sig_buf, idx => p)
    return nothing
end

function _build_ode_verifier(res::Result)
    eom = source(res)
    eom isa HarmonicEquation{DifferentialEquation} || throw(
        ArgumentError(
            "certify_solutions! requires a Result derived from a DifferentialEquation."
        ),
    )
    any(hv -> hv.kind == LimitCycleFrequency, eom.variables) && throw(
        ArgumentError(
            "certify_solutions! currently supports forced/parametric periodic systems, not autonomous limit cycles.",
        ),
    )
    diff_eq = source(eom)
    isempty(diff_eq.complex_variables) || throw(
        ArgumentError("certify_solutions! currently supports real natural variables only."),
    )

    t_sym = only(get_independent_variables(diff_eq))
    t_unwrapped = unwrap(t_sym)
    nvars = collect(keys(diff_eq.equations))
    n = length(nvars)

    rules = res.fixed_parameters
    rules_vals = Dict{Symbol,Float64}()
    for (k, v) in pairs(rules)
        sk = _slp_var_symbol(k)
        uv = unwrap(v)
        if uv isa Number
            rules_vals[sk] = Float64(real(uv))
        elseif SymbolicUtils.isconst(uv)
            rules_vals[sk] = Float64(real(SymbolicUtils.unwrap_const(uv)))
        end
    end
    swept_syms = collect(keys(res.swept_parameters))
    free_syms = _free_symbols(res)
    swept_set = Set{Any}(unwrap(x) for x in swept_syms)

    # Map original natural variables and their 1st/2nd time derivatives directly:
    # 1:n => x_i, (n+1):2n => dx_i/dt, (2n+1):3n => d^2 x_i / dt^2
    state_idx = Dict{Any,Int}()
    sizehint!(state_idx, 3n)
    slp_state_N = Vector{SLP.Expression}(undef, 2n)
    deriv_map_N = Dict{Any,SLP.Expression}()
    sizehint!(deriv_map_N, 3n)
    slp_zero = SLP.Expression(0)
    for i in 1:n
        v = nvars[i]
        uv = unwrap(v)
        udx = unwrap(d(v, t_sym, 1))
        uddx = unwrap(d(v, t_sym, 2))
        state_idx[uv] = i
        state_idx[udx] = n + i
        state_idx[uddx] = 2n + i
        sx = SLP.variable(Symbol("__cert_x", i))
        sdx = SLP.variable(Symbol("__cert_dx", i))
        slp_state_N[i] = sx
        slp_state_N[n + i] = sdx
        deriv_map_N[uv] = sx
        deriv_map_N[udx] = sdx
        deriv_map_N[uddx] = slp_zero
    end

    # Single pass over each ODE equation: extract mass matrix M, linear time-dependence,
    # nonlinear polynomial monomials, and SLP residual N (at ddx = 0) without creating
    # temporary Symbolics variables or running Symbolics.expand / substitute_all.
    M_const = zeros(Float64, n, n)
    M_sym = fill(Num(0), n, n)
    M_is_const = true
    M_const_direct_ok = true
    linear_time_dep = false
    has_vel_nl = false

    monomial_deg = Int[]
    monomial_time_dep = BitVector()
    monomial_coeffs = Num[]
    monomial_const_vals = Float64[]
    monomial_all_const = true

    sig_map = Dict{Vector{Pair{Int,Int}},Int}()
    group_degs = Int[]
    group_vels = Bool[]
    group_coeffs = Num[]
    sig_buf = Pair{Int,Int}[]
    coeff_buf = Any[]

    tp_params = Num[t_sym, swept_syms...]
    sym_map_N, _, slp_tp_N = _build_slp_sym_map(Num[], tp_params, rules)
    N_exprs = Vector{SLP.Expression}(undef, n)

    for i in 1:n
        eq = diff_eq.equations[nvars[i]]
        eq_diff = eq.lhs - eq.rhs
        if _ode_needs_expand_derivatives(eq.lhs, state_idx) ||
            _ode_needs_expand_derivatives(eq.rhs, state_idx)
            eq_diff = Symbolics.expand_derivatives(eq_diff)
        end
        N_exprs[i] = _symbolic_to_slp(eq_diff, sym_map_N, deriv_map_N)

        empty!(sig_map)
        empty!(group_degs)
        empty!(group_vels)
        empty!(group_coeffs)

        for term in QuestBase.expanded_terms(unwrap(eq_diff))
            has_denom = !_is_symbolic_one(term.denominator)
            if has_denom && QuestBase.contains_variable(term.denominator, state_idx)
                throw(
                    ArgumentError(
                        "certify_solutions! requires polynomial nonlinearities in the state variables.",
                    ),
                )
            end
            deg = 0
            ddx_deg = 0
            ddx_col = 0
            has_dx = false
            empty!(sig_buf)
            empty!(coeff_buf)
            for factor in term.factors
                sidx = get(state_idx, factor, 0)
                if sidx > 2n
                    ddx_deg += 1
                    ddx_col = sidx - 2n
                elseif sidx > 0
                    deg += 1
                    sidx > n && (has_dx = true)
                    _add_sig_power!(sig_buf, sidx, 1)
                elseif SymbolicUtils.iscall(factor) &&
                    SymbolicUtils.operation(factor) === (^)
                    base, expo = SymbolicUtils.arguments(factor)
                    bidx = get(state_idx, base, 0)
                    if bidx > 0
                        c_exp = SymbolicUtils.unwrap_const(expo)
                        (c_exp isa Integer || (c_exp isa Real && isinteger(c_exp))) ||
                            throw(
                                ArgumentError(
                                    "certify_solutions! requires integer polynomial powers in state variables.",
                                ),
                            )
                        p = Int(c_exp)
                        p >= 1 || throw(
                            ArgumentError(
                                "certify_solutions! requires positive polynomial powers in state variables.",
                            ),
                        )
                        if bidx > 2n
                            ddx_deg += p
                            ddx_col = bidx - 2n
                        else
                            deg += p
                            bidx > n && (has_dx = true)
                            _add_sig_power!(sig_buf, bidx, p)
                        end
                    else
                        _is_symbolic_one(factor) || push!(coeff_buf, factor)
                    end
                else
                    _is_symbolic_one(factor) || push!(coeff_buf, factor)
                end
            end

            coeff = if isempty(coeff_buf)
                has_denom ? Num(1) / Num(term.denominator) : Num(1)
            elseif length(coeff_buf) == 1
                c0 = Num(coeff_buf[1])
                has_denom ? c0 / Num(term.denominator) : c0
            else
                c0 = Num(coeff_buf[1])
                for ci in 2:length(coeff_buf)
                    c0 = c0 * Num(coeff_buf[ci])
                end
                has_denom ? c0 / Num(term.denominator) : c0
            end

            if ddx_deg > 0
                if ddx_deg > 1 || deg > 0
                    throw(
                        ArgumentError(
                            "certify_solutions! requires a state-independent mass matrix."
                        ),
                    )
                end
                cval = _try_eval_const(coeff, rules_vals)
                if !isnothing(cval)
                    M_const[i, ddx_col] += cval
                    M_sym[i, ddx_col] = M_sym[i, ddx_col] + coeff
                else
                    M_const_direct_ok = false
                    ucoeff = unwrap(coeff)
                    if QuestBase.contains_variable(ucoeff, state_idx)
                        m_sub = substitute_all(coeff, rules)
                        QuestBase.contains_variable(unwrap(m_sub), state_idx) && throw(
                            ArgumentError(
                                "certify_solutions! requires a state-independent mass matrix.",
                            ),
                        )
                    end
                    for sw in swept_set
                        if QuestBase.occurs_within(sw, ucoeff)
                            M_is_const = false
                            break
                        end
                    end
                    M_sym[i, ddx_col] = M_sym[i, ddx_col] + coeff
                end
            elseif deg >= 2
                cval = _try_eval_const(coeff, rules_vals)
                if isnothing(cval) && QuestBase.contains_variable(unwrap(coeff), state_idx)
                    throw(
                        ArgumentError(
                            "certify_solutions! requires polynomial nonlinearities in the state variables.",
                        ),
                    )
                end
                sort!(sig_buf; by=first)
                gi = get(sig_map, sig_buf, 0)
                if gi == 0
                    push!(group_degs, deg)
                    push!(group_vels, has_dx)
                    push!(group_coeffs, coeff)
                    sig_map[copy(sig_buf)] = length(group_degs)
                else
                    group_coeffs[gi] = group_coeffs[gi] + coeff
                end
            else
                cval = _try_eval_const(coeff, rules_vals)
                if isnothing(cval)
                    ucoeff = unwrap(coeff)
                    if QuestBase.contains_variable(ucoeff, state_idx)
                        throw(
                            ArgumentError(
                                "certify_solutions! requires polynomial nonlinearities in the state variables.",
                            ),
                        )
                    end
                    if deg == 1 &&
                        !linear_time_dep &&
                        QuestBase.occurs_within(t_unwrapped, ucoeff)
                        linear_time_dep = true
                    end
                end
            end
        end

        for gi in eachindex(group_degs)
            coeff = group_coeffs[gi]
            cval = _try_eval_const(coeff, rules_vals)
            if !isnothing(cval)
                iszero(cval) && continue
                push!(monomial_deg, group_degs[gi])
                push!(monomial_time_dep, false)
                push!(monomial_coeffs, coeff)
                push!(monomial_const_vals, abs(cval))
                group_vels[gi] && (has_vel_nl = true)
            else
                monomial_all_const = false
                push!(monomial_deg, group_degs[gi])
                push!(
                    monomial_time_dep, QuestBase.occurs_within(t_unwrapped, unwrap(coeff))
                )
                push!(monomial_coeffs, coeff)
                group_vels[gi] && (has_vel_nl = true)
            end
        end
    end

    M_seq = if M_is_const && M_const_direct_ok
        _EMPTY_SLP_SEQ
    else
        sym_map_M, slp_swept_M, _ = _build_slp_sym_map(swept_syms, Num[], rules)
        M_exprs = SLP.Expression[_symbolic_to_slp(e, sym_map_M) for e in vec(M_sym)]
        seq = SLP.build_instruction_sequence_from_expressions(
            M_exprs, slp_swept_M, SLP.Expression[], false
        )
        if M_is_const
            m_interp = SLP.Interpreter(Vector{Float64}, seq)
            SLP.execute!(vec(M_const), m_interp, zeros(Float64, length(swept_syms)))
            _EMPTY_SLP_SEQ
        else
            seq
        end
    end

    # Single SLP SystemSpec builds BOTH eval_sequence (for chord Newton residual) and jacobian_sequence
    spec_N = SLP.SystemSpec(N_exprs, slp_state_N, slp_tp_N)
    N_eval_seq = spec_N.eval_sequence
    N_jac_seq = spec_N.jacobian_sequence

    max_deg = maximum(monomial_deg; init=1)
    const_deg_coeffs = Pair{Int,Float64}[]
    monomial_seq = if isempty(monomial_coeffs)
        _EMPTY_SLP_SEQ
    elseif monomial_all_const
        deg_map = Dict{Int,Float64}()
        for idx in eachindex(monomial_deg)
            d_val = monomial_deg[idx]
            deg_map[d_val] = get(deg_map, d_val, 0.0) + monomial_const_vals[idx]
        end
        for kv in deg_map
            push!(const_deg_coeffs, kv)
        end
        sort!(const_deg_coeffs; by=first)
        _EMPTY_SLP_SEQ
    else
        sym_map_mon, slp_tp_mon, _ = _build_slp_sym_map(tp_params, Num[], rules)
        mon_exprs = SLP.Expression[
            _symbolic_to_slp(c, sym_map_mon) for c in monomial_coeffs
        ]
        SLP.build_instruction_sequence_from_expressions(
            mon_exprs, slp_tp_mon, SLP.Expression[], false
        )
    end

    # Ansatz frequencies (of swept) and cosine/sine amplitudes (of free_syms)
    ansatz_offsets = Vector{Int}(undef, n + 1)
    freq_nums = Num[]
    cs_nums = Num[]
    ansatz_offsets[1] = 1
    for (j, xvar) in enumerate(nvars)
        comps = eom.ansatz[xvar]
        for c in comps
            push!(freq_nums, c.frequency)
            push!(cs_nums, c.cosine)
            push!(cs_nums, c.sine)
        end
        ansatz_offsets[j + 1] = length(freq_nums) + 1
    end

    swept_idx_map = Dict{Symbol,Int}()
    for (i, s) in enumerate(swept_syms)
        swept_idx_map[_slp_var_symbol(s)] = i
    end
    freq_direct = true
    freq_swept_idx = Vector{Int}(undef, length(freq_nums))
    freq_scale = Vector{Float64}(undef, length(freq_nums))
    for (i, fn) in enumerate(freq_nums)
        ok, sidx, sc = _try_parse_linear_freq(fn, swept_idx_map, rules_vals)
        if ok
            freq_swept_idx[i] = sidx
            freq_scale[i] = sc
        else
            freq_direct = false
            break
        end
    end
    ansatz_freq_seq = if freq_direct
        _EMPTY_SLP_SEQ
    else
        sym_map_f, slp_swept_f, _ = _build_slp_sym_map(swept_syms, Num[], rules)
        freq_exprs = SLP.Expression[_symbolic_to_slp(e, sym_map_f) for e in freq_nums]
        SLP.build_instruction_sequence_from_expressions(
            freq_exprs, slp_swept_f, SLP.Expression[], false
        )
    end

    free_idx_map = Dict{Symbol,Int}()
    for (i, s) in enumerate(free_syms)
        free_idx_map[_slp_var_symbol(s)] = i
    end
    cs_direct = true
    cs_direct_idx = Vector{Int}(undef, length(cs_nums))
    for (i, cn) in enumerate(cs_nums)
        if _is_symbolic_zero(cn)
            cs_direct_idx[i] = 0
        else
            u = unwrap(cn)
            if !SymbolicUtils.iscall(u)
                idx = get(free_idx_map, Symbol(u), 0)
                if idx > 0
                    cs_direct_idx[i] = idx
                else
                    cs_direct = false
                    break
                end
            elseif SymbolicUtils.isterm(u) &&
                !(SymbolicUtils.operation(u) isa Symbolics.Differential)
                idx = get(free_idx_map, Symbol(SymbolicUtils.operation(u)), 0)
                if idx > 0
                    cs_direct_idx[i] = idx
                else
                    cs_direct = false
                    break
                end
            else
                cs_direct = false
                break
            end
        end
    end
    ansatz_cs_seq = if cs_direct
        _EMPTY_SLP_SEQ
    else
        sym_map_cs, slp_free_cs, _ = _build_slp_sym_map(free_syms, Num[], rules)
        cs_exprs = SLP.Expression[_symbolic_to_slp(e, sym_map_cs) for e in cs_nums]
        SLP.build_instruction_sequence_from_expressions(
            cs_exprs, slp_free_cs, SLP.Expression[], false
        )
    end

    return _ODEVerifier(
        n,
        has_vel_nl,
        linear_time_dep,
        max_deg,
        length(swept_syms),
        M_is_const,
        M_const,
        M_seq,
        N_eval_seq,
        N_jac_seq,
        monomial_all_const,
        const_deg_coeffs,
        monomial_seq,
        monomial_deg,
        monomial_time_dep,
        freq_direct,
        freq_swept_idx,
        freq_scale,
        ansatz_freq_seq,
        cs_direct,
        cs_direct_idx,
        ansatz_cs_seq,
        ansatz_offsets,
    )
end

# Per-task reusable workspace (zero interpreter / buffer reallocation across points and branches)
mutable struct _CertWorkspace
    M_interp::SLP.Interpreter{Vector{Float64}}
    N_eval_interp::SLP.Interpreter{Vector{Float64}}
    N_interp::SLP.Interpreter{Vector{Float64}}
    mon_interp::SLP.Interpreter{Vector{Float64}}
    freq_interp::SLP.Interpreter{Vector{Float64}}
    cs_interp::SLP.Interpreter{Vector{Float64}}
    dft_cache::Dict{Tuple{Int,Int},Tuple{Matrix{Float64},Matrix{Float64}}}
    # Small fixed-size buffers
    x_dx::Vector{Float64}
    ddx_t::Vector{Float64}
    tp_buf::Vector{Float64}
    N_val::Vector{Float64}
    J_all::Matrix{Float64}
    M_mat::Matrix{Float64}
    C_avg::Matrix{Float64}
    K_avg::Matrix{Float64}
    freqs_buf::Vector{Float64}
    harm_ks::Vector{Int}
    cs_buf::Vector{Float64}
    mon_buf::Vector{Float64}
    Lk_buf::Matrix{ComplexF64}
    ipiv_n::Vector{BlasInt}
    rhs_n::Vector{ComplexF64}
    tail_L_inv_mats::Array{ComplexF64,3}
    # Dynamic buffers resized lazily when (N_fft, Kmax, M_cert) grows
    grid_buf::Matrix{Float64}
    grid_res::Matrix{Float64}
    hat_re::Matrix{Float64}
    hat_im::Matrix{Float64}
    hat_res_re::Matrix{Float64}
    hat_res_im::Matrix{Float64}
    F_hat::Matrix{ComplexF64}
    Q_x::Array{ComplexF64,3}
    Q_dx::Array{ComplexF64,3}
    F_R_vec::Vector{Float64}
    F_R_backup::Vector{Float64}
    DF_R::Matrix{Float64}
    DF_work::Matrix{Float64}
    ipiv::Vector{BlasInt}
    da_buf::Vector{Float64}
    A_R::Matrix{Float64}
    col_vec::Vector{Float64}
    mapped_vec::Vector{Float64}
    U_t2f::Matrix{Float64}
    W_t2f::Matrix{Float64}
    t2f_wl::Vector{Float64}
    tail_idx::Vector{Int}
    cx_re::Matrix{Float64}
    cx_im::Matrix{Float64}
    kw_buf::Vector{Float64}
    kw2_buf::Vector{Float64}
    a_bar::Matrix{ComplexF64}
    a_cur::Matrix{ComplexF64}
    a_next::Matrix{ComplexF64}
    kept_modes::BitMatrix
end

function _CertWorkspace(v::_ODEVerifier)
    n = v.n
    n_comp = v.ansatz_offsets[end] - 1
    n_mon = max(1, length(v.monomial_deg))
    return _CertWorkspace(
        SLP.Interpreter(Vector{Float64}, v.M_seq),
        SLP.Interpreter(Vector{Float64}, v.N_eval_seq),
        SLP.Interpreter(Vector{Float64}, v.N_jac_seq),
        SLP.Interpreter(Vector{Float64}, v.monomial_seq),
        SLP.Interpreter(Vector{Float64}, v.ansatz_freq_seq),
        SLP.Interpreter(Vector{Float64}, v.ansatz_cs_seq),
        Dict{Tuple{Int,Int},Tuple{Matrix{Float64},Matrix{Float64}}}(),
        zeros(Float64, 2n),
        Vector{Float64}(undef, n),
        zeros(Float64, 1 + v.n_swept),
        Vector{Float64}(undef, n),
        Matrix{Float64}(undef, n, 2n),
        Matrix{Float64}(undef, n, n),
        Matrix{Float64}(undef, n, n),
        Matrix{Float64}(undef, n, n),
        Vector{Float64}(undef, n_comp),
        Vector{Int}(undef, n_comp),
        Vector{Float64}(undef, 2 * n_comp),
        Vector{Float64}(undef, n_mon),
        Matrix{ComplexF64}(undef, n, n),
        Vector{BlasInt}(undef, n),
        Vector{ComplexF64}(undef, n),
        Array{ComplexF64,3}(undef, 0, 0, 0),
        Matrix{Float64}(undef, 0, 0),
        Matrix{Float64}(undef, 0, 0),
        Matrix{Float64}(undef, 0, 0),
        Matrix{Float64}(undef, 0, 0),
        Matrix{Float64}(undef, 0, 0),
        Matrix{Float64}(undef, 0, 0),
        Matrix{ComplexF64}(undef, 0, 0),
        Array{ComplexF64,3}(undef, 0, 0, 0),
        Array{ComplexF64,3}(undef, 0, 0, 0),
        Vector{Float64}(undef, 0),
        Vector{Float64}(undef, 0),
        Matrix{Float64}(undef, 0, 0),
        Matrix{Float64}(undef, 0, 0),
        Vector{BlasInt}(undef, 0),
        Vector{Float64}(undef, 0),
        Matrix{Float64}(undef, 0, 0),
        Vector{Float64}(undef, 0),
        Vector{Float64}(undef, 0),
        Matrix{Float64}(undef, 0, 0),
        Matrix{Float64}(undef, 0, 0),
        Vector{Float64}(undef, 0),
        Int[],
        Matrix{Float64}(undef, 0, 0),
        Matrix{Float64}(undef, 0, 0),
        Vector{Float64}(undef, 0),
        Vector{Float64}(undef, 0),
        Matrix{ComplexF64}(undef, 0, 0),
        Matrix{ComplexF64}(undef, 0, 0),
        Matrix{ComplexF64}(undef, 0, 0),
        BitMatrix(undef, 0, 0),
    )
end

function _ensure_cert_buffers!(
    ws::_CertWorkspace, n::Int, M_cert::Int, Kmax::Int, N_fft::Int
)
    ncols = n + 2 * n * n
    N_fin = n * (2 * M_cert + 1)
    if n >= 2
        n_tail = Kmax - M_cert
        if size(ws.tail_L_inv_mats) != (n, n, n_tail)
            ws.tail_L_inv_mats = Array{ComplexF64,3}(undef, n, n, n_tail)
        end
    end
    if size(ws.grid_buf) != (N_fft, ncols)
        ws.grid_buf = Matrix{Float64}(undef, N_fft, ncols)
        ws.grid_res = Matrix{Float64}(undef, N_fft, n)
    end
    if size(ws.hat_re) != (Kmax + 1, ncols)
        ws.hat_re = Matrix{Float64}(undef, Kmax + 1, ncols)
        ws.hat_im = Matrix{Float64}(undef, Kmax + 1, ncols)
    end
    if size(ws.hat_res_re) != (M_cert + 1, n)
        ws.hat_res_re = Matrix{Float64}(undef, M_cert + 1, n)
        ws.hat_res_im = Matrix{Float64}(undef, M_cert + 1, n)
    end
    if size(ws.F_hat) != (Kmax + 1, n)
        ws.F_hat = Matrix{ComplexF64}(undef, Kmax + 1, n)
        ws.Q_x = Array{ComplexF64,3}(undef, Kmax + 1, n, n)
        ws.Q_dx = Array{ComplexF64,3}(undef, Kmax + 1, n, n)
    end
    if length(ws.F_R_vec) != N_fin
        ws.F_R_vec = Vector{Float64}(undef, N_fin)
        ws.F_R_backup = Vector{Float64}(undef, N_fin)
        ws.DF_R = Matrix{Float64}(undef, N_fin, N_fin)
        ws.DF_work = Matrix{Float64}(undef, N_fin, N_fin)
        ws.ipiv = Vector{BlasInt}(undef, N_fin)
        ws.da_buf = Vector{Float64}(undef, N_fin)
        ws.A_R = Matrix{Float64}(undef, N_fin, N_fin)
        ws.col_vec = Vector{Float64}(undef, N_fin)
        ws.mapped_vec = Vector{Float64}(undef, N_fin)
    end
    max_t2f_active = Kmax * n
    need_t2f_cols = 2 * max_t2f_active
    if size(ws.U_t2f, 1) != N_fin || size(ws.U_t2f, 2) < need_t2f_cols
        ws.U_t2f = Matrix{Float64}(undef, N_fin, need_t2f_cols)
        ws.W_t2f = Matrix{Float64}(undef, N_fin, need_t2f_cols)
    end
    if length(ws.t2f_wl) < max_t2f_active
        resize!(ws.t2f_wl, max_t2f_active)
    end
    if size(ws.a_bar) != (M_cert + 1, n)
        ws.a_bar = Matrix{ComplexF64}(undef, M_cert + 1, n)
        ws.a_cur = Matrix{ComplexF64}(undef, M_cert + 1, n)
        ws.a_next = Matrix{ComplexF64}(undef, M_cert + 1, n)
        ws.kept_modes = BitMatrix(undef, M_cert + 1, n)
        ws.cx_re = Matrix{Float64}(undef, M_cert, n)
        ws.cx_im = Matrix{Float64}(undef, M_cert, n)
        ws.kw_buf = Vector{Float64}(undef, M_cert)
        ws.kw2_buf = Vector{Float64}(undef, M_cert)
    end
    return nothing
end

# Hermitian-symmetric mode access: stored for k >= 0; mode -k is conj(mode k).
@inline function _hmode3(A::Array{ComplexF64,3}, k::Int, i::Int, j::Int)
    return k >= 0 ? @inbounds(A[k + 1, i, j]) : conj(@inbounds(A[-k + 1, i, j]))
end

# Matrix 1-norm: max_j sum_i |A_{ij}|
function _mat_l1_norm(A::AbstractMatrix)
    best = 0.0
    @inbounds for j in axes(A, 2)
        s = 0.0
        for i in axes(A, 1)
            s += abs(A[i, j])
        end
        s > best && (best = s)
    end
    return best
end

@inline function _fast_hypot(x::Float64, y::Float64)::Float64
    s = muladd(x, x, y * y)
    s == 0.0 && return 0.0
    return (s > 1e-290 && s < 1e290) ? sqrt(s) : hypot(x, y)
end

@inline _fast_abs(z::ComplexF64)::Float64 = _fast_hypot(real(z), imag(z))

# Exact smallest singular value of a 2x2 real or complex matrix without LAPACK allocation
@inline function _min_svdval_2x2(a, b, c, d)::Float64
    f2 = abs2(a) + abs2(b) + abs2(c) + abs2(d)
    f2 == 0.0 && return 0.0
    det_abs = abs(a * d - b * c)
    det_abs == 0.0 && return 0.0
    disc = f2 * f2 - 4.0 * det_abs * det_abs
    s1_sq = 0.5 * (f2 + (disc > 0.0 ? sqrt(disc) : 0.0))
    return det_abs / sqrt(s1_sq)
end

# Rigorous upper bound on sup_{|k| > M_cert} ||L(k)^{-1}||_1 (and optionally |k|ω ||L(k)^{-1}||_1).
# For n == 2, also populates ws.tail_L_inv_mats in the same zero-allocation pass.
function _tail_inverse_bound_and_cache!(
    ws::_CertWorkspace,
    M::Matrix{Float64},
    C::Matrix{Float64},
    K::Matrix{Float64},
    ω::Float64,
    M_cert::Int,
    Kmax::Int;
    weight_vel::Bool=false,
)
    n = size(M, 1)
    # Scalar n == 1 fast path (zero matrix allocations, zero LAPACK)
    if n == 1
        m11, c11, k11 = M[1, 1], C[1, 1], K[1, 1]
        if iszero(m11)
            abs(c11) < 1e-13 && return Inf
            cinv = 1.0 / abs(c11)
            μ0 = abs(k11) * cinv
            K_asym = max(M_cert + 1, ceil(Int, 2.0 * μ0 / ω) + 1)
            bound = 0.0
            for k in (M_cert + 1):K_asym
                lk = complex(k11, k * ω * c11)
                al = abs(lk)
                al < 1e-13 && return Inf
                w = weight_vel ? max(1.0, k * ω) : 1.0
                val = w / al
                val > bound && (bound = val)
            end
            asym = weight_vel ? 2.0 * cinv : 2.0 * cinv / ((K_asym + 1) * ω)
            return max(bound, asym)
        else
            abs(m11) < 1e-13 && return Inf
            minv = 1.0 / abs(m11)
            μ1 = abs(c11) * minv
            μ0 = abs(k11) * minv
            k_req = ceil(Int, (μ1 + sqrt(μ1^2 + 2.0 * μ0)) / ω) + 1
            K_asym = max(M_cert + 1, k_req)
            bound = 0.0
            for k in (M_cert + 1):K_asym
                kw = k * ω
                lk = complex(-(kw^2) * m11 + k11, kw * c11)
                al = abs(lk)
                al < 1e-13 && return Inf
                w = weight_vel ? max(1.0, kw) : 1.0
                val = w / al
                val > bound && (bound = val)
            end
            k_next = K_asym + 1
            w_asym = weight_vel ? max(1.0, k_next * ω) : 1.0
            asym = w_asym * 2.0 * minv / ((k_next * ω)^2)
            return max(bound, asym)
        end
    end

    # Closed-form 2x2 fast path (zero allocations, zero LAPACK, fills tail_L_inv_mats in one pass)
    if n == 2
        @inbounds begin
            m11, m21, m12, m22 = M[1, 1], M[2, 1], M[1, 2], M[2, 2]
            c11, c21, c12, c22 = C[1, 1], C[2, 1], C[1, 2], C[2, 2]
            k11, k21, k12, k22 = K[1, 1], K[2, 1], K[1, 2], K[2, 2]
        end
        zero_M = (m11 == 0.0 && m21 == 0.0 && m12 == 0.0 && m22 == 0.0)
        if zero_M
            _min_svdval_2x2(c11, c12, c21, c22) < 1e-13 && return Inf
            inv_det = 1.0 / (c11 * c22 - c12 * c21)
            ci11, ci12 = c22 * inv_det, -c12 * inv_det
            ci21, ci22 = -c21 * inv_det, c11 * inv_det
            Cinv_norm = max(abs(ci11) + abs(ci21), abs(ci12) + abs(ci22))
            ck11 = ci11 * k11 + ci12 * k21
            ck21 = ci21 * k11 + ci22 * k21
            ck12 = ci11 * k12 + ci12 * k22
            ck22 = ci21 * k12 + ci22 * k22
            μ0 = max(abs(ck11) + abs(ck21), abs(ck12) + abs(ck22))
            K_asym = max(M_cert + 1, ceil(Int, 2.0 * μ0 / ω) + 1)
            asym = weight_vel ? 2.0 * Cinv_norm : 2.0 * Cinv_norm / ((K_asym + 1) * ω)
        else
            _min_svdval_2x2(m11, m12, m21, m22) < 1e-13 && return Inf
            inv_det = 1.0 / (m11 * m22 - m12 * m21)
            mi11, mi12 = m22 * inv_det, -m12 * inv_det
            mi21, mi22 = -m21 * inv_det, m11 * inv_det
            Minv_norm = max(abs(mi11) + abs(mi21), abs(mi12) + abs(mi22))
            mc11 = mi11 * c11 + mi12 * c21
            mc21 = mi21 * c11 + mi22 * c21
            mc12 = mi11 * c12 + mi12 * c22
            mc22 = mi21 * c12 + mi22 * c22
            μ1 = max(abs(mc11) + abs(mc21), abs(mc12) + abs(mc22))
            mk11 = mi11 * k11 + mi12 * k21
            mk21 = mi21 * k11 + mi22 * k21
            mk12 = mi11 * k12 + mi12 * k22
            mk22 = mi21 * k12 + mi22 * k22
            μ0 = max(abs(mk11) + abs(mk21), abs(mk12) + abs(mk22))
            k_req = ceil(Int, (μ1 + sqrt(μ1^2 + 2.0 * μ0)) / ω) + 1
            K_asym = max(M_cert + 1, k_req)
            k_next = K_asym + 1
            w_asym = weight_vel ? max(1.0, k_next * ω) : 1.0
            asym = w_asym * 2.0 * Minv_norm / ((k_next * ω)^2)
        end
        bound = 0.0
        L_inv_mats = ws.tail_L_inv_mats
        K_loop_hi = max(K_asym, Kmax)
        @inbounds for k in (M_cert + 1):K_loop_hi
            kw = k * ω
            kw2 = -(kw * kw)
            a11 = complex(kw2 * m11 + k11, kw * c11)
            a21 = complex(kw2 * m21 + k21, kw * c21)
            a12 = complex(kw2 * m12 + k12, kw * c12)
            a22 = complex(kw2 * m22 + k22, kw * c22)
            _min_svdval_2x2(a11, a12, a21, a22) < 1e-13 && return Inf
            inv_d = inv(a11 * a22 - a12 * a21)
            i11 = a22 * inv_d
            i21 = -a21 * inv_d
            i12 = -a12 * inv_d
            i22 = a11 * inv_d
            if k <= Kmax
                idx = k - M_cert
                L_inv_mats[1, 1, idx] = i11
                L_inv_mats[2, 1, idx] = i21
                L_inv_mats[1, 2, idx] = i12
                L_inv_mats[2, 2, idx] = i22
            end
            if k <= K_asym
                w = weight_vel ? max(1.0, kw) : 1.0
                n1 = max(abs(i11) + abs(i21), abs(i12) + abs(i22))
                val = w * n1
                val > bound && (bound = val)
            end
        end
        return max(bound, asym)
    end

    # General n >= 3 path
    if all(iszero, M)
        minimum(svdvals(C)) < 1e-13 && return Inf
        Cinv = inv(C)
        Cinv_norm = _mat_l1_norm(Cinv)
        μ0 = _mat_l1_norm(Cinv * K)
        K_asym = max(M_cert + 1, ceil(Int, 2 * μ0 / ω) + 1)
        asym = weight_vel ? 2 * Cinv_norm : 2 * Cinv_norm / ((K_asym + 1) * ω)
    else
        minimum(svdvals(M)) < 1e-13 && return Inf
        Minv = inv(M)
        Minv_norm = _mat_l1_norm(Minv)
        μ1 = _mat_l1_norm(Minv * C)
        μ0 = _mat_l1_norm(Minv * K)
        k_req = ceil(Int, (μ1 + sqrt(μ1^2 + 2 * μ0)) / ω) + 1
        K_asym = max(M_cert + 1, k_req)
        k_next = K_asym + 1
        w_asym = weight_vel ? max(1.0, k_next * ω) : 1.0
        asym = w_asym * 2 * Minv_norm / ((k_next * ω)^2)
    end

    bound = 0.0
    Lk_buf = ws.Lk_buf
    ipiv_n = ws.ipiv_n
    L_inv_mats = ws.tail_L_inv_mats
    K_loop_hi = max(K_asym, Kmax)
    L_tmp = K_asym > Kmax ? Matrix{ComplexF64}(undef, n, n) : nothing
    for k in (M_cert + 1):K_loop_hi
        kw = k * ω
        kw2 = -(kw * kw)
        @inbounds for j in 1:n, i in 1:n
            Lk_buf[i, j] = kw2 * M[i, j] + K[i, j] + im * (kw * C[i, j])
        end
        if k <= K_asym
            minimum(svdvals(Lk_buf)) < 1e-13 && return Inf
        end
        _, _, info = LAPACK.getrf!(Lk_buf, ipiv_n; check=false)
        info == 0 || return Inf
        if k <= Kmax
            L_inv = view(L_inv_mats, :, :, k - M_cert)
            fill!(L_inv, 0.0im)
            @inbounds for i in 1:n
                L_inv[i, i] = 1.0 + 0.0im
            end
            LAPACK.getrs!('N', Lk_buf, ipiv_n, L_inv)
            if k <= K_asym
                w = weight_vel ? max(1.0, kw) : 1.0
                val = w * _mat_l1_norm(L_inv)
                val > bound && (bound = val)
            end
        else
            tmp_mat = L_tmp::Matrix{ComplexF64}
            fill!(tmp_mat, 0.0im)
            @inbounds for i in 1:n
                tmp_mat[i, i] = 1.0 + 0.0im
            end
            LAPACK.getrs!('N', Lk_buf, ipiv_n, tmp_mat)
            w = weight_vel ? max(1.0, kw) : 1.0
            val = w * _mat_l1_norm(tmp_mat)
            val > bound && (bound = val)
        end
    end
    return max(bound, asym)
end

function _solve_radii_polynomial(
    Y0::Float64,
    Z1::Float64,
    A_norm::Float64,
    a_norm::Float64,
    deg_coeffs::Vector{Pair{Int,Float64}},
)
    (isfinite(Y0) && isfinite(Z1) && isfinite(A_norm) && Z1 < 1.0) || return (false, Inf)
    if isempty(deg_coeffs)
        return (true, Y0 / (1.0 - Z1))
    end
    function eval_p(r::Float64)
        Δ = 0.0
        @inbounds for (p, Cp) in deg_coeffs
            Δ += p * Cp * ((a_norm + r)^(p - 1) - a_norm^(p - 1))
        end
        return A_norm * r * Δ + (Z1 - 1.0) * r + Y0
    end
    function eval_dp(r::Float64)
        dΔ = 0.0
        @inbounds for (p, Cp) in deg_coeffs
            dΔ +=
                p *
                Cp *
                (
                    ((a_norm + r)^(p - 1) - a_norm^(p - 1)) +
                    r * (p - 1) * (a_norm + r)^(p - 2)
                )
        end
        return A_norm * dΔ + (Z1 - 1.0)
    end

    r_hi = max(1e-6, 2.0 * Y0 / (1.0 - Z1))
    for _ in 1:60
        eval_dp(r_hi) > 0.0 && break
        r_hi *= 2.0
    end
    eval_dp(r_hi) <= 0.0 && return (false, Inf)
    r_lo = 0.0
    for _ in 1:60
        r_mid = 0.5 * (r_lo + r_hi)
        if eval_dp(r_mid) < 0.0
            r_lo = r_mid
        else
            r_hi = r_mid
        end
    end
    r_star = 0.5 * (r_lo + r_hi)
    eval_p(r_star) < 0.0 || return (false, Inf)

    a_lo, a_hi = 0.0, r_star
    for _ in 1:60
        mid = 0.5 * (a_lo + a_hi)
        if eval_p(mid) < 0.0
            a_hi = mid
        else
            a_lo = mid
        end
    end
    return (true, a_hi)
end

# Parameter-point-invariant quantities shared across all branches at a given sweep point.
struct _CertPointContext
    ω::Float64
    M_cert::Int
    Kmax::Int
    N_fft::Int
    E_dft_re::Matrix{Float64}
    E_dft_im::Matrix{Float64}
    tail_L_inv::Float64
    deg_coeffs::Vector{Pair{Int,Float64}}
    harm_ks::Vector{Int}
end

function _prepare_point_context(
    v::_ODEVerifier,
    ws::_CertWorkspace,
    swept_vals::Vector{Float64},
    max_harmonic::Union{Nothing,Int},
    refine::Bool,
)::_CertPointContext
    n = v.n
    if v.freq_direct
        @inbounds for idx in eachindex(ws.freqs_buf)
            sidx = v.freq_swept_idx[idx]
            ws.freqs_buf[idx] =
                sidx > 0 ? v.freq_scale[idx] * swept_vals[sidx] : v.freq_scale[idx]
        end
    else
        SLP.execute!(ws.freqs_buf, ws.freq_interp, swept_vals)
    end
    ω = _base_frequency(ws.freqs_buf)

    n_comp = length(ws.freqs_buf)
    harm_ks = ws.harm_ks
    M0 = 0
    @inbounds for idx in 1:n_comp
        k = round(Int, ws.freqs_buf[idx] / ω)
        harm_ks[idx] = k
        ak = abs(k)
        ak > M0 && (M0 = ak)
    end

    M_cert = if isnothing(max_harmonic)
        min(25, max(3 * M0, ceil(Int, 8.0 / ω), 11))
    else
        max(max_harmonic, M0)
    end
    M_active = refine ? M_cert : M0
    Kmax = max(v.max_degree * M_active + 4, M_cert + 4)
    N_fft = max(64, 2 * Kmax + 2)
    T = 2π / ω

    dft_key = (Kmax, N_fft)
    E_dft_re, E_dft_im = get!(ws.dft_cache, dft_key) do
        return _dft_matrices(Kmax, N_fft)
    end

    _ensure_cert_buffers!(ws, n, M_cert, Kmax, N_fft)

    # Precompute k*ω and -(k*ω)^2 once per parameter point for Fourier synthesis
    @inbounds for k in 1:M_cert
        kw = k * ω
        ws.kw_buf[k] = kw
        ws.kw2_buf[k] = -(kw * kw)
    end

    # Evaluate mass matrix M and time-averaged linear matrices C_avg, K_avg at zero state
    if v.M_is_const
        copyto!(ws.M_mat, v.M_const)
    else
        SLP.execute!(vec(ws.M_mat), ws.M_interp, swept_vals)
    end

    fill!(ws.x_dx, 0.0)
    @inbounds for i in 1:v.n_swept
        ws.tp_buf[1 + i] = swept_vals[i]
    end
    J_all = ws.J_all
    if !v.linear_time_dep
        # Linear terms are time-independent: 1 evaluation instead of N_fft!
        ws.tp_buf[1] = 0.0
        SLP.execute!(ws.N_val, J_all, ws.N_interp, ws.x_dx, ws.tp_buf)
        @inbounds for j in 1:n, i in 1:n
            ws.K_avg[i, j] = J_all[i, j]
            ws.C_avg[i, j] = J_all[i, n + j]
        end
    else
        fill!(ws.C_avg, 0.0)
        fill!(ws.K_avg, 0.0)
        @inbounds for m in 0:(N_fft - 1)
            ws.tp_buf[1] = m * T / N_fft
            SLP.execute!(ws.N_val, J_all, ws.N_interp, ws.x_dx, ws.tp_buf)
            for j in 1:n, i in 1:n
                ws.K_avg[i, j] += J_all[i, j]
                ws.C_avg[i, j] += J_all[i, n + j]
            end
        end
        invN = 1.0 / N_fft
        ws.K_avg .*= invN
        ws.C_avg .*= invN
    end

    tail_L_inv = _tail_inverse_bound_and_cache!(
        ws,
        ws.M_mat,
        ws.C_avg,
        ws.K_avg,
        ω,
        M_cert,
        Kmax;
        weight_vel=v.has_velocity_nonlinearity,
    )

    # Compute monomial coefficient l1 bounds once per parameter point
    deg_coeffs = if v.monomial_is_const
        v.const_deg_coeffs
    else
        dc = Pair{Int,Float64}[]
        n_mon = length(v.monomial_deg)
        if n_mon > 0
            deg_map = Dict{Int,Float64}()
            any_td = any(v.monomial_time_dep)
            if !any_td
                ws.tp_buf[1] = 0.0
                SLP.execute!(ws.mon_buf, ws.mon_interp, ws.tp_buf)
                @inbounds for idx in 1:n_mon
                    d_val = v.monomial_deg[idx]
                    deg_map[d_val] = get(deg_map, d_val, 0.0) + abs(ws.mon_buf[idx])
                end
            else
                c_grid = Matrix{Float64}(undef, N_fft, n_mon)
                @inbounds for m in 0:(N_fft - 1)
                    ws.tp_buf[1] = m * T / N_fft
                    SLP.execute!(ws.mon_buf, ws.mon_interp, ws.tp_buf)
                    for idx in 1:n_mon
                        c_grid[m + 1, idx] = ws.mon_buf[idx]
                    end
                end
                c_hat_re = E_dft_re * c_grid
                c_hat_im = E_dft_im * c_grid
                @inbounds for idx in 1:n_mon
                    c_l1 = 0.0
                    v0 = complex(c_hat_re[1, idx], c_hat_im[1, idx])
                    if abs(v0) > 1e-15
                        c_l1 += abs(real(v0))
                    end
                    for k in 1:Kmax
                        av = _fast_hypot(c_hat_re[k + 1, idx], c_hat_im[k + 1, idx])
                        av > 1e-15 && (c_l1 += 2.0 * av)
                    end
                    d_val = v.monomial_deg[idx]
                    deg_map[d_val] = get(deg_map, d_val, 0.0) + c_l1
                end
            end
            for kv in deg_map
                push!(dc, kv)
            end
            sort!(dc; by=first)
        end
        dc
    end

    return _CertPointContext(
        ω, M_cert, Kmax, N_fft, E_dft_re, E_dft_im, tail_L_inv, deg_coeffs, harm_ks
    )
end

const _SQRT2 = sqrt(2.0)
const _INV_SQRT2 = 1.0 / sqrt(2.0)

function _compute_dft_range!(
    ws::_CertWorkspace, ctx::_CertPointContext, n::Int, k_lo::Int, k_hi::Int
)
    k_lo <= k_hi || return nothing
    rows = (k_lo + 1):(k_hi + 1)
    hat_re = ws.hat_re
    hat_im = ws.hat_im
    mul!(view(hat_re, rows, :), view(ctx.E_dft_re, rows, :), ws.grid_buf)
    mul!(view(hat_im, rows, :), view(ctx.E_dft_im, rows, :), ws.grid_buf)
    F_hat = ws.F_hat
    Q_x = ws.Q_x
    Q_dx = ws.Q_dx
    k_start = k_lo == 0 ? 1 : k_lo
    if k_lo == 0
        @inbounds for i in 1:n
            r0 = hat_re[1, i]
            i0 = hat_im[1, i]
            F_hat[1, i] = muladd(r0, r0, i0 * i0) > 1e-30 ? complex(r0) : 0.0im
        end
    end
    @inbounds for i in 1:n, k in k_start:k_hi
        rk = hat_re[k + 1, i]
        ik = hat_im[k + 1, i]
        F_hat[k + 1, i] = muladd(rk, rk, ik * ik) > 1e-30 ? complex(rk, ik) : 0.0im
    end
    col_x = n
    col_dx = n + n * n
    @inbounds for j in 1:n, i in 1:n
        off = (j - 1) * n + i
        cx = col_x + off
        cdx = col_dx + off
        if k_lo == 0
            rx0 = hat_re[1, cx]
            ix0 = hat_im[1, cx]
            Q_x[1, i, j] = muladd(rx0, rx0, ix0 * ix0) > 1e-30 ? complex(rx0) : 0.0im
            rdx0 = hat_re[1, cdx]
            idx0 = hat_im[1, cdx]
            Q_dx[1, i, j] = muladd(rdx0, rdx0, idx0 * idx0) > 1e-30 ? complex(rdx0) : 0.0im
        end
        for k in k_start:k_hi
            rxk = hat_re[k + 1, cx]
            ixk = hat_im[k + 1, cx]
            Q_x[k + 1, i, j] =
                muladd(rxk, rxk, ixk * ixk) > 1e-30 ? complex(rxk, ixk) : 0.0im
            rdxk = hat_re[k + 1, cdx]
            idxk = hat_im[k + 1, cdx]
            Q_dx[k + 1, i, j] =
                muladd(rdxk, rdxk, idxk * idxk) > 1e-30 ? complex(rdxk, idxk) : 0.0im
        end
    end
    return nothing
end

function _prepare_synth_coeffs!(
    ws::_CertWorkspace, a_cur::Matrix{ComplexF64}, n::Int, M_cert::Int, N_fft::Int
)::Int
    max_k = 0
    @inbounds for j in 1:n, k in M_cert:-1:0
        if !iszero(a_cur[k + 1, j])
            k > max_k && (max_k = k)
            break
        end
    end
    s2N = 2.0 * N_fft
    cx_re = ws.cx_re
    cx_im = ws.cx_im
    @inbounds for j in 1:n, k in 1:max_k
        ak = a_cur[k + 1, j]
        cx_re[k, j] = s2N * real(ak)
        cx_im[k, j] = s2N * imag(ak)
    end
    return max_k
end

@inline function _synthesize_state!(
    x_dx::Vector{Float64},
    ddx_t::Vector{Float64},
    a_cur::Matrix{ComplexF64},
    cx_re::Matrix{Float64},
    cx_im::Matrix{Float64},
    E_dft_re::Matrix{Float64},
    E_dft_im::Matrix{Float64},
    kw_buf::Vector{Float64},
    kw2_buf::Vector{Float64},
    n::Int,
    max_k::Int,
    mp1::Int,
)
    @inbounds for j in 1:n
        xv = real(a_cur[1, j])
        dxv = 0.0
        ddxv = 0.0
        @simd for k in 1:max_k
            er = E_dft_re[k + 1, mp1]
            ei = E_dft_im[k + 1, mp1]
            cr = cx_re[k, j]
            ci = cx_im[k, j]
            re2 = muladd(cr, er, ci * ei)
            im2 = muladd(ci, er, -cr * ei)
            xv += re2
            dxv = muladd(-kw_buf[k], im2, dxv)
            ddxv = muladd(kw2_buf[k], re2, ddxv)
        end
        x_dx[j] = xv
        x_dx[n + j] = dxv
        ddx_t[j] = ddxv
    end
    return nothing
end

# Residual-only assembly: evaluates N_eval_interp (no Jacobian), computes DFT only for
# rows 0:M_cert and n columns, and writes ws.F_R_vec.
function _assemble_fourier_residual!(
    v::_ODEVerifier,
    ws::_CertWorkspace,
    a_cur::Matrix{ComplexF64},
    ctx::_CertPointContext,
    swept_vals::Vector{Float64},
)
    n = v.n
    ω = ctx.ω
    M_cert = ctx.M_cert
    N_fft = ctx.N_fft
    E_dft_re = ctx.E_dft_re
    E_dft_im = ctx.E_dft_im
    dt = (2π / ω) / N_fft
    M_mat = ws.M_mat
    grid_res = ws.grid_res
    x_dx = ws.x_dx
    ddx_t = ws.ddx_t
    tp_buf = ws.tp_buf
    N_val = ws.N_val
    cx_re = ws.cx_re
    cx_im = ws.cx_im
    kw_buf = ws.kw_buf
    kw2_buf = ws.kw2_buf

    @inbounds for i in 1:v.n_swept
        tp_buf[1 + i] = swept_vals[i]
    end

    max_k = _prepare_synth_coeffs!(ws, a_cur, n, M_cert, N_fft)

    @inbounds for m in 0:(N_fft - 1)
        tp_buf[1] = m * dt
        mp1 = m + 1
        _synthesize_state!(
            x_dx,
            ddx_t,
            a_cur,
            cx_re,
            cx_im,
            E_dft_re,
            E_dft_im,
            kw_buf,
            kw2_buf,
            n,
            max_k,
            mp1,
        )

        SLP.execute!(N_val, ws.N_eval_interp, x_dx, tp_buf)
        for i in 1:n
            acc = N_val[i]
            for j in 1:n
                acc += M_mat[i, j] * ddx_t[j]
            end
            grid_res[mp1, i] = acc
        end
    end

    hat_res_re = ws.hat_res_re
    hat_res_im = ws.hat_res_im
    if n == 1
        @inbounds for r in 1:(M_cert + 1)
            hat_res_re[r, 1] = 0.0
            hat_res_im[r, 1] = 0.0
        end
        @inbounds for m in 1:N_fft
            g = grid_res[m, 1]
            @simd for r in 1:(M_cert + 1)
                hat_res_re[r, 1] = muladd(E_dft_re[r, m], g, hat_res_re[r, 1])
                hat_res_im[r, 1] = muladd(E_dft_im[r, m], g, hat_res_im[r, 1])
            end
        end
    else
        rows = 1:(M_cert + 1)
        mul!(hat_res_re, view(E_dft_re, rows, :), grid_res)
        mul!(hat_res_im, view(E_dft_im, rows, :), grid_res)
    end

    F_R_vec = ws.F_R_vec
    @inbounds for i in 1:n
        v0 = hat_res_re[1, i]
        F_R_vec[i] = abs(v0) > 1e-15 ? v0 : 0.0
    end
    @inbounds for k in 1:M_cert
        rc = (2 * k - 1) * n
        rs = 2 * k * n
        for i in 1:n
            fr = hat_res_re[k + 1, i]
            fi = hat_res_im[k + 1, i]
            if muladd(fr, fr, fi * fi) > 1e-30
                F_R_vec[rc + i] = _SQRT2 * fr
                F_R_vec[rs + i] = _SQRT2 * fi
            else
                F_R_vec[rc + i] = 0.0
                F_R_vec[rs + i] = 0.0
            end
        end
    end
    return nothing
end

function _assemble_fourier_system!(
    v::_ODEVerifier,
    ws::_CertWorkspace,
    a_cur::Matrix{ComplexF64},
    ctx::_CertPointContext,
    swept_vals::Vector{Float64};
    full_dft::Bool=true,
)
    n = v.n
    ω = ctx.ω
    M_cert = ctx.M_cert
    Kmax = ctx.Kmax
    N_fft = ctx.N_fft
    E_dft_re = ctx.E_dft_re
    E_dft_im = ctx.E_dft_im
    dt = (2π / ω) / N_fft
    M_mat = ws.M_mat
    C_avg = ws.C_avg
    K_avg = ws.K_avg
    grid_buf = ws.grid_buf
    x_dx = ws.x_dx
    ddx_t = ws.ddx_t
    tp_buf = ws.tp_buf
    N_val = ws.N_val
    J_all = ws.J_all
    cx_re = ws.cx_re
    cx_im = ws.cx_im
    kw_buf = ws.kw_buf
    kw2_buf = ws.kw2_buf

    @inbounds for i in 1:v.n_swept
        tp_buf[1 + i] = swept_vals[i]
    end

    max_k = _prepare_synth_coeffs!(ws, a_cur, n, M_cert, N_fft)

    @inbounds for m in 0:(N_fft - 1)
        tp_buf[1] = m * dt
        mp1 = m + 1
        _synthesize_state!(
            x_dx,
            ddx_t,
            a_cur,
            cx_re,
            cx_im,
            E_dft_re,
            E_dft_im,
            kw_buf,
            kw2_buf,
            n,
            max_k,
            mp1,
        )

        SLP.execute!(N_val, J_all, ws.N_interp, x_dx, tp_buf)
        for i in 1:n
            acc = N_val[i]
            for j in 1:n
                acc += M_mat[i, j] * ddx_t[j]
            end
            grid_buf[mp1, i] = acc
        end
        col_x = n
        col_dx = n + n * n
        for j in 1:n, i in 1:n
            off = (j - 1) * n + i
            grid_buf[mp1, col_x + off] = J_all[i, j] - K_avg[i, j]
            grid_buf[mp1, col_dx + off] = J_all[i, n + j] - C_avg[i, j]
        end
    end

    K_hi = full_dft ? Kmax : min(Kmax, 2 * M_cert)
    _compute_dft_range!(ws, ctx, n, 0, K_hi)

    F_hat = ws.F_hat
    Q_x = ws.Q_x
    Q_dx = ws.Q_dx
    F_R_vec = ws.F_R_vec
    DF_R = ws.DF_R

    # Real unitary Fourier basis: [a_0, sqrt(2)*Re(a_1), sqrt(2)*Im(a_1), ...]
    @inbounds for i in 1:n
        F_R_vec[i] = real(F_hat[1, i])
    end
    @inbounds for k in 1:M_cert
        rc = (2 * k - 1) * n
        rs = 2 * k * n
        for i in 1:n
            fk = F_hat[k + 1, i]
            F_R_vec[rc + i] = _SQRT2 * real(fk)
            F_R_vec[rs + i] = _SQRT2 * imag(fk)
        end
    end

    # Assemble DF_R = U^* DF_M U in column-major order
    # Column l = 0
    @inbounds for j in 1:n
        for i in 1:n
            DF_R[i, j] = K_avg[i, j] + real(Q_x[1, i, j])
        end
        for k in 1:M_cert
            rc = (2 * k - 1) * n
            rs = 2 * k * n
            for i in 1:n
                p = Q_x[k + 1, i, j]
                DF_R[rc + i, j] = _SQRT2 * real(p)
                DF_R[rs + i, j] = _SQRT2 * imag(p)
            end
        end
    end

    # Columns l = 1:M_cert
    @inbounds for l in 1:M_cert
        cc = (2 * l - 1) * n
        cs = 2 * l * n
        lw = l * ω
        lw2 = -(lw * lw)
        for j in 1:n
            # Row k = 0: D(0, +l) = conj(Q_x[l]) + i*lw*conj(Q_dx[l])
            for i in 1:n
                px = Q_x[l + 1, i, j]
                pdx = Q_dx[l + 1, i, j]
                d_re = real(px) + lw * imag(pdx)
                d_im = -imag(px) + lw * real(pdx)
                DF_R[i, cc + j] = _SQRT2 * d_re
                DF_R[i, cs + j] = -_SQRT2 * d_im
            end
            # Rows k = 1:M_cert
            for k in 1:M_cert
                rc = (2 * k - 1) * n
                rs = 2 * k * n
                dk_p = k - l
                dk_n = k + l
                has_n = dk_n <= K_hi
                is_diag = k == l
                for i in 1:n
                    # P = D(+k, +l)
                    qx_p = _hmode3(Q_x, dk_p, i, j)
                    qdx_p = _hmode3(Q_dx, dk_p, i, j)
                    pr = real(qx_p) - lw * imag(qdx_p)
                    pi_ = imag(qx_p) + lw * real(qdx_p)
                    if is_diag
                        pr += lw2 * M_mat[i, j] + K_avg[i, j]
                        pi_ += lw * C_avg[i, j]
                    end
                    # N = D(+k, -l) = Q_x[k+l] - i*lw*Q_dx[k+l]
                    if has_n
                        qx_n = Q_x[dk_n + 1, i, j]
                        qdx_n = Q_dx[dk_n + 1, i, j]
                        nr = real(qx_n) + lw * imag(qdx_n)
                        ni = imag(qx_n) - lw * real(qdx_n)
                    else
                        nr = 0.0
                        ni = 0.0
                    end
                    DF_R[rc + i, cc + j] = pr + nr
                    DF_R[rs + i, cc + j] = pi_ + ni
                    DF_R[rc + i, cs + j] = -pi_ + ni
                    DF_R[rs + i, cs + j] = pr - nr
                end
            end
        end
    end
    return nothing
end

function _apply_newton_step!(
    a_dst::Matrix{ComplexF64},
    a_src::Matrix{ComplexF64},
    da::Vector{Float64},
    step::Float64,
    n::Int,
    M_cert::Int,
)
    s_inv2 = step * _INV_SQRT2
    @inbounds for j in 1:n
        val0 = real(a_src[1, j]) - step * da[j]
        a_dst[1, j] = abs(val0) > 1e-15 ? complex(val0) : 0.0im
        for k in 1:M_cert
            rc = (2 * k - 1) * n + j
            rs = 2 * k * n + j
            ak = a_src[k + 1, j]
            vr = real(ak) - s_inv2 * da[rc]
            vi = imag(ak) - s_inv2 * da[rs]
            avg = complex(vr, vi)
            a_dst[k + 1, j] = abs(avg) > 1e-15 ? avg : 0.0im
        end
    end
    return nothing
end

function _fourier_newton_refine!(
    v::_ODEVerifier,
    ws::_CertWorkspace,
    ctx::_CertPointContext,
    swept_vals::Vector{Float64};
    maxiter::Int=15,
)::Bool
    n = v.n
    M_cert = ctx.M_cert
    Kmax = ctx.Kmax
    K_newton = min(Kmax, 2 * M_cert)

    copyto!(ws.a_cur, ws.a_bar)
    _assemble_fourier_system!(v, ws, ws.a_cur, ctx, swept_vals; full_dft=false)
    df_fresh = true

    # Stage 1a: Lyapunov-Schmidt tail warm-start (up to 2 frozen-kept steps) in real Fourier basis.
    # Factor DF_tail once and evaluate residual-only F(a_next) to avoid full Jacobian re-assembly.
    tail_idx = ws.tail_idx
    empty!(tail_idx)
    @inbounds for j in 1:n
        ws.kept_modes[1, j] || push!(tail_idx, j)
    end
    @inbounds for k in 1:M_cert
        rc = (2 * k - 1) * n
        rs = 2 * k * n
        for j in 1:n
            if !ws.kept_modes[k + 1, j]
                push!(tail_idx, rc + j)
                push!(tail_idx, rs + j)
            end
        end
    end
    da = ws.da_buf
    DF_work = ws.DF_work
    ipiv = ws.ipiv
    F_R_vec = ws.F_R_vec
    F_R_backup = ws.F_R_backup
    if !isempty(tail_idx)
        ntail = length(tail_idx)
        F_tail = view(ws.col_vec, 1:ntail)
        DF_tail = view(DF_work, 1:ntail, 1:ntail)
        ipiv_tail = view(ipiv, 1:ntail)
        tail_lu_ready = false
        for _ in 1:2
            tail_sq = 0.0
            @inbounds for (ti, idx) in enumerate(tail_idx)
                v_i = F_R_vec[idx]
                F_tail[ti] = v_i
                tail_sq += v_i * v_i
            end
            tail_norm = sqrt(tail_sq)
            tail_norm < 1e-10 && break
            if !tail_lu_ready
                @inbounds for (cj, idx_j) in enumerate(tail_idx),
                    (ci, idx_i) in enumerate(tail_idx)

                    DF_tail[ci, cj] = ws.DF_R[idx_i, idx_j]
                end
                _, _, info = LAPACK.getrf!(DF_tail, ipiv_tail; check=false)
                info == 0 || break
                tail_lu_ready = true
            end
            LAPACK.getrs!('N', DF_tail, ipiv_tail, F_tail)
            all(isfinite, F_tail) || break
            da_norm = sqrt(sum(abs2, F_tail))
            step = da_norm > 1.0 ? 1.0 / da_norm : 1.0
            fill!(da, 0.0)
            @inbounds for (ti, idx) in enumerate(tail_idx)
                da[idx] = F_tail[ti]
            end
            copyto!(F_R_backup, F_R_vec)
            _apply_newton_step!(ws.a_next, ws.a_cur, da, step, n, M_cert)
            _assemble_fourier_residual!(v, ws, ws.a_next, ctx, swept_vals)
            new_tail_sq = 0.0
            @inbounds for idx in tail_idx
                v_i = F_R_vec[idx]
                new_tail_sq += v_i * v_i
            end
            if sqrt(new_tail_sq) < tail_norm
                copyto!(ws.a_cur, ws.a_next)
                df_fresh = false
            else
                copyto!(F_R_vec, F_R_backup)
                break
            end
        end
    end

    # Stage 1b: Chord-accelerated Newton in real Fourier basis.
    # Reuse the already-assembled DF_R(a_bar) for the first factorization rather than
    # re-assembling immediately after Stage 1a; refresh DF_R immediately if contraction slows.
    res_norm = sqrt(sum(abs2, F_R_vec))
    have_df = true
    lu_ready = false
    full_iters = 0
    chord_since_lu = 0
    while res_norm >= 1e-10 && full_iters < maxiter
        if !lu_ready
            if !have_df
                _assemble_fourier_system!(v, ws, ws.a_cur, ctx, swept_vals; full_dft=false)
                df_fresh = true
                have_df = true
                res_norm = sqrt(sum(abs2, F_R_vec))
                res_norm < 1e-10 && break
            end
            copyto!(DF_work, ws.DF_R)
            _, _, info = LAPACK.getrf!(DF_work, ipiv; check=false)
            info == 0 || return false
            lu_ready = true
            full_iters += 1
            chord_since_lu = df_fresh ? 0 : 1
        end

        copyto!(da, F_R_vec)
        LAPACK.getrs!('N', DF_work, ipiv, da)
        all(isfinite, da) || return false
        da_norm = sqrt(sum(abs2, da))
        step = da_norm > 1.0 ? 1.0 / da_norm : 1.0

        copyto!(F_R_backup, F_R_vec)
        _apply_newton_step!(ws.a_next, ws.a_cur, da, step, n, M_cert)
        _assemble_fourier_residual!(v, ws, ws.a_next, ctx, swept_vals)
        new_res = sqrt(sum(abs2, F_R_vec))

        if new_res > 5.0 * res_norm + 1e-8
            if chord_since_lu > 0
                # Stale chord Jacobian caused overshoot: reject step and refresh exact DF_R
                copyto!(F_R_vec, F_R_backup)
                lu_ready = false
                have_df = false
                continue
            end
            step *= 0.5
            _apply_newton_step!(ws.a_next, ws.a_cur, da, step, n, M_cert)
            _assemble_fourier_residual!(v, ws, ws.a_next, ctx, swept_vals)
            new_res = sqrt(sum(abs2, F_R_vec))
        end

        copyto!(ws.a_cur, ws.a_next)
        df_fresh = false
        # Divergence guard: sum of |a_k| over k in -M_cert:M_cert
        @inbounds for j in 1:n
            s = _fast_abs(ws.a_cur[1, j])
            for k in 1:M_cert
                s += 2.0 * _fast_abs(ws.a_cur[k + 1, j])
            end
            s > 1e3 && return false
        end

        if new_res < 1e-10
            res_norm = new_res
            break
        end
        if new_res < 0.25 * res_norm && chord_since_lu < 4
            chord_since_lu += 1
        else
            lu_ready = false
            have_df = false
        end
        res_norm = new_res
    end

    res_norm < 1e-8 || return false
    # Assemble exact full-bandwidth Fourier system at the converged orbit for rigorous bounds
    if !df_fresh
        _assemble_fourier_system!(v, ws, ws.a_cur, ctx, swept_vals; full_dft=true)
    elseif K_newton < Kmax
        _compute_dft_range!(ws, ctx, n, K_newton + 1, Kmax)
    end
    return true
end

function _orbit_distance(a1::Matrix{ComplexF64}, a2::Matrix{ComplexF64})
    nr, nc = size(a1)
    d = 0.0
    @inbounds for j in 1:nc
        d += _fast_abs(a1[1, j] - a2[1, j])
        for k in 2:nr
            d += 2.0 * _fast_abs(a1[k, j] - a2[k, j])
        end
    end
    return d
end

function _certify_branch!(
    v::_ODEVerifier,
    ws::_CertWorkspace,
    ctx::_CertPointContext,
    free_vals::Vector{Float64},
    swept_vals::Vector{Float64};
    refine::Bool=true,
    max_shift::Float64=0.5,
)
    n = v.n
    ω = ctx.ω
    M_cert = ctx.M_cert
    Kmax = ctx.Kmax
    N_fin = n * (2 * M_cert + 1)

    isfinite(ctx.tail_L_inv) || return (false, Inf, Inf)

    # 1. Reconstruct Fourier candidate a_bar from ansatz amplitudes
    if v.cs_direct
        @inbounds for idx in eachindex(ws.cs_buf)
            fidx = v.cs_direct_idx[idx]
            ws.cs_buf[idx] = fidx > 0 ? free_vals[fidx] : 0.0
        end
    else
        SLP.execute!(ws.cs_buf, ws.cs_interp, free_vals)
    end
    fill!(ws.a_bar, 0.0im)
    fill!(ws.kept_modes, false)
    @inbounds for j in 1:n
        lo = v.ansatz_offsets[j]
        hi = v.ansatz_offsets[j + 1] - 1
        for idx in lo:hi
            k = ctx.harm_ks[idx]
            c = ws.cs_buf[2 * idx - 1]
            s = ws.cs_buf[2 * idx]
            ak = abs(k)
            ws.kept_modes[ak + 1, j] = true
            if k == 0
                ws.a_bar[1, j] += c
            elseif k > 0
                ws.a_bar[k + 1, j] += complex(0.5 * c, -0.5 * s)
            else
                ws.a_bar[ak + 1, j] += complex(0.5 * c, 0.5 * s)
            end
        end
    end

    # 2. Assemble (and optionally refine via algebraic Fourier-Newton)
    if refine
        conv = _fourier_newton_refine!(v, ws, ctx, swept_vals)
        conv || return (false, Inf, Inf)
        kept_diff_sq = 0.0
        kept_base_sq = 0.0
        @inbounds for j in 1:n
            if ws.kept_modes[1, j]
                v0 = ws.a_bar[1, j]
                v1 = ws.a_cur[1, j]
                kept_diff_sq += abs2(v1 - v0)
                kept_base_sq += abs2(v0)
            end
            for k in 1:M_cert
                ws.kept_modes[k + 1, j] || continue
                v0 = ws.a_bar[k + 1, j]
                v1 = ws.a_cur[k + 1, j]
                kept_diff_sq += 2.0 * abs2(v1 - v0)
                kept_base_sq += 2.0 * abs2(v0)
            end
        end
        shift_kept = sqrt(kept_diff_sq) / max(sqrt(kept_base_sq), 1e-12)
        shift_kept < max_shift || return (false, Inf, Inf)
    else
        copyto!(ws.a_cur, ws.a_bar)
        _assemble_fourier_system!(v, ws, ws.a_cur, ctx, swept_vals)
    end

    # 3. Invert real DF_R via zero-allocation Float64 LAPACK LU into ws.A_R
    _, _, info = LAPACK.getrf!(ws.DF_R, ws.ipiv; check=false)
    info == 0 || return (false, Inf, Inf)
    A_R = ws.A_R
    fill!(A_R, 0.0)
    @inbounds for i in 1:N_fin
        A_R[i, i] = 1.0
    end
    LAPACK.getrs!('N', ws.DF_R, ws.ipiv, A_R)
    all(isfinite, A_R) || return (false, Inf, Inf)

    has_vel = v.has_velocity_nonlinearity
    M_mat = ws.M_mat
    C_avg = ws.C_avg
    K_avg = ws.K_avg
    F_hat = ws.F_hat
    Q_x = ws.Q_x
    Q_dx = ws.Q_dx

    # Actual nonzero bandwidth of Q_x / Q_dx (all modes above max_q_nz_k are exact 0)
    max_q_nz_k = -1
    @inbounds for k in Kmax:-1:0
        found = false
        for j in 1:n, i in 1:n
            if !iszero(Q_x[k + 1, i, j]) || !iszero(Q_dx[k + 1, i, j])
                found = true
                break
            end
        end
        if found
            max_q_nz_k = k
            break
        end
    end

    # 4. Y0 = ||A F(a_cert)|| using A_R * F_R_vec directly
    AF_R = ws.mapped_vec
    mul!(AF_R, A_R, ws.F_R_vec)
    Y0_fin = 0.0
    @inbounds for i in 1:n
        Y0_fin += abs(AF_R[i])
    end
    @inbounds for k in 1:M_cert
        wk = has_vel ? max(1.0, k * ω) : 1.0
        rc = (2 * k - 1) * n
        rs = 2 * k * n
        s = 0.0
        for i in 1:n
            s += _fast_hypot(AF_R[rc + i], AF_R[rs + i])
        end
        # Both +k and -k have modulus hypot(y_c, y_s) / sqrt(2), so sum is sqrt(2) * hypot
        Y0_fin += _SQRT2 * wk * s
    end

    Y0_tail = 0.0
    if n == 1
        m11, c11, k11 = M_mat[1, 1], C_avg[1, 1], K_avg[1, 1]
        @inbounds for k in (M_cert + 1):Kmax
            fk = F_hat[k + 1, 1]
            iszero(fk) && continue
            kw = k * ω
            lk = complex(-(kw * kw) * m11 + k11, kw * c11)
            al = abs(lk)
            al < 1e-13 && return (false, Inf, Inf)
            wk = has_vel ? max(1.0, kw) : 1.0
            # Both +k and -k contribute equally by conjugate symmetry
            Y0_tail += 2.0 * wk * (abs(fk) / al)
        end
    else
        L_inv_mats = ws.tail_L_inv_mats
        @inbounds for k in (M_cert + 1):Kmax
            nz = false
            for i in 1:n
                nz |= !iszero(F_hat[k + 1, i])
            end
            nz || continue
            idx = k - M_cert
            s = 0.0
            for i in 1:n
                acc = 0.0im
                for j in 1:n
                    acc += L_inv_mats[i, j, idx] * F_hat[k + 1, j]
                end
                s += abs(acc)
            end
            wk = has_vel ? max(1.0, k * ω) : 1.0
            # Both +k and -k contribute equally by conjugate symmetry
            Y0_tail += 2.0 * wk * s
        end
    end
    Y0 = Y0_fin + Y0_tail

    # 5. Z1 = max(Z1_f2t, Z1_t2f + Z1_t2t)
    # By exact conjugate symmetry, col_norm(-l, j) == col_norm(+l, j), so only l >= 0 is needed.
    Z1_f2t = 0.0
    if max_q_nz_k >= 0
        if n == 1
            m11, c11, k11 = M_mat[1, 1], C_avg[1, 1], K_avg[1, 1]
            @inbounds for l in 0:M_cert
                k_pos_hi = min(Kmax, l + max_q_nz_k)
                k_neg_lo = max(-Kmax, l - max_q_nz_k)
                (k_pos_hi <= M_cert && k_neg_lo >= -M_cert) && continue
                col_norm = 0.0
                wl = has_vel ? max(1.0, l * ω) : 1.0
                lw = l * ω
                # Positive tail: k in (M_cert+1):k_pos_hi, dk = k - l > 0
                for k in (M_cert + 1):k_pos_hi
                    dk = k - l
                    c = Q_x[dk + 1, 1, 1] + (im * lw) * Q_dx[dk + 1, 1, 1]
                    iszero(c) && continue
                    kw = k * ω
                    lk = complex(-(kw * kw) * m11 + k11, kw * c11)
                    wk = has_vel ? max(1.0, kw) : 1.0
                    col_norm += wk * (abs(c) / abs(lk)) / wl
                end
                # Negative tail: kp = -k in (M_cert+1):(-k_neg_lo), dk = -(kp + l) < 0
                for kp in (M_cert + 1):(-k_neg_lo)
                    adk = kp + l
                    c = conj(Q_x[adk + 1, 1, 1]) + (im * lw) * conj(Q_dx[adk + 1, 1, 1])
                    iszero(c) && continue
                    kw = kp * ω
                    lk = complex(-(kw * kw) * m11 + k11, -kw * c11)
                    wk = has_vel ? max(1.0, kw) : 1.0
                    col_norm += wk * (abs(c) / abs(lk)) / wl
                end
                col_norm > Z1_f2t && (Z1_f2t = col_norm)
            end
        else
            L_inv_mats = ws.tail_L_inv_mats
            rhs_n = ws.rhs_n
            @inbounds for l in 0:M_cert
                k_pos_hi = min(Kmax, l + max_q_nz_k)
                k_neg_lo = max(-Kmax, l - max_q_nz_k)
                (k_pos_hi <= M_cert && k_neg_lo >= -M_cert) && continue
                wl = has_vel ? max(1.0, l * ω) : 1.0
                inv_wl = 1.0 / wl
                lw = l * ω
                for j in 1:n
                    col_norm = 0.0
                    # Positive tail: k in (M_cert+1):k_pos_hi
                    for k in (M_cert + 1):k_pos_hi
                        dk = k - l
                        nz = false
                        for ii in 1:n
                            val = Q_x[dk + 1, ii, j] + (im * lw) * Q_dx[dk + 1, ii, j]
                            rhs_n[ii] = val
                            nz |= !iszero(val)
                        end
                        nz || continue
                        idx = k - M_cert
                        s = 0.0
                        for ii in 1:n
                            acc = 0.0im
                            for jj in 1:n
                                acc += L_inv_mats[ii, jj, idx] * rhs_n[jj]
                            end
                            s += abs(acc)
                        end
                        wk = has_vel ? max(1.0, k * ω) : 1.0
                        col_norm += wk * s * inv_wl
                    end
                    # Negative tail: kp = -k, |L(-kp)^{-1} v| == |L(kp)^{-1} conj(v)|
                    for kp in (M_cert + 1):(-k_neg_lo)
                        adk = kp + l
                        nz = false
                        for ii in 1:n
                            val = Q_x[adk + 1, ii, j] - (im * lw) * Q_dx[adk + 1, ii, j]
                            rhs_n[ii] = val
                            nz |= !iszero(val)
                        end
                        nz || continue
                        idx = kp - M_cert
                        s = 0.0
                        for ii in 1:n
                            acc = 0.0im
                            for jj in 1:n
                                acc += L_inv_mats[ii, jj, idx] * rhs_n[jj]
                            end
                            s += abs(acc)
                        end
                        wk = has_vel ? max(1.0, kp * ω) : 1.0
                        col_norm += wk * s * inv_wl
                    end
                    col_norm > Z1_f2t && (Z1_f2t = col_norm)
                end
            end
        end
    end

    # Z1_t2f: by conjugate symmetry only l in (M_cert+1):min(M_cert+Kmax, M_cert+max_q_nz_k).
    # Pack active columns in real unitary basis U^* v = u_re + i u_im and run one real dgemm!
    Z1_t2f = 0.0
    if max_q_nz_k >= 0
        l_hi = min(M_cert + Kmax, M_cert + max_q_nz_k)
        max_active = (l_hi - M_cert) * n
        if max_active > 0
            U_t2f = ws.U_t2f
            t2f_wl = ws.t2f_wl
            ncol = 0
            @inbounds for l in (M_cert + 1):l_hi
                wl = has_vel ? max(1.0, l * ω) : 1.0
                lw = l * ω
                for j in 1:n
                    c_re = 2 * ncol + 1
                    c_im = c_re + 1
                    for r in 1:N_fin
                        U_t2f[r, c_re] = 0.0
                        U_t2f[r, c_im] = 0.0
                    end
                    has_nz = false
                    # Mode k = 0: dk = -l (adk = l)
                    if l <= max_q_nz_k
                        for i in 1:n
                            qx = Q_x[l + 1, i, j]
                            qdx = Q_dx[l + 1, i, j]
                            if !iszero(qx) || !iszero(qdx)
                                # v0 = conj(qx) + i*lw*conj(qdx)
                                U_t2f[i, c_re] = real(qx) + lw * imag(qdx)
                                U_t2f[i, c_im] = -imag(qx) + lw * real(qdx)
                                has_nz = true
                            end
                        end
                    end
                    # Modes k = 1:M_cert: +k has adk_p = l - k; -k has adk_m = l + k
                    for k in 1:M_cert
                        adk_p = l - k
                        adk_m = l + k
                        has_p = adk_p <= max_q_nz_k
                        has_m = adk_m <= max_q_nz_k
                        (has_p || has_m) || continue
                        rc = (2 * k - 1) * n
                        rs = 2 * k * n
                        for i in 1:n
                            if has_p
                                qxp = Q_x[adk_p + 1, i, j]
                                qdxp = Q_dx[adk_p + 1, i, j]
                                vpr = real(qxp) + lw * imag(qdxp)
                                vpi = -imag(qxp) + lw * real(qdxp)
                            else
                                vpr = 0.0
                                vpi = 0.0
                            end
                            if has_m
                                qxm = Q_x[adk_m + 1, i, j]
                                qdxm = Q_dx[adk_m + 1, i, j]
                                vmr = real(qxm) + lw * imag(qdxm)
                                vmi = -imag(qxm) + lw * real(qdxm)
                            else
                                vmr = 0.0
                                vmi = 0.0
                            end
                            if vpr != 0.0 || vpi != 0.0 || vmr != 0.0 || vmi != 0.0
                                has_nz = true
                                U_t2f[rc + i, c_re] = (vpr + vmr) * _INV_SQRT2
                                U_t2f[rc + i, c_im] = (vpi + vmi) * _INV_SQRT2
                                U_t2f[rs + i, c_re] = (vpi - vmi) * _INV_SQRT2
                                U_t2f[rs + i, c_im] = (vmr - vpr) * _INV_SQRT2
                            end
                        end
                    end
                    if has_nz
                        ncol += 1
                        t2f_wl[ncol] = wl
                    end
                end
            end
            if ncol > 0
                W_t2f = ws.W_t2f
                mul!(view(W_t2f, :, 1:(2 * ncol)), A_R, view(U_t2f, :, 1:(2 * ncol)))
                @inbounds for c in 1:ncol
                    c_re = 2 * c - 1
                    c_im = c_re + 1
                    s = 0.0
                    for i in 1:n
                        s += _fast_hypot(W_t2f[i, c_re], W_t2f[i, c_im])
                    end
                    for k in 1:M_cert
                        wk = has_vel ? max(1.0, k * ω) : 1.0
                        rc = (2 * k - 1) * n
                        rs = 2 * k * n
                        sk = 0.0
                        for i in 1:n
                            wcr = W_t2f[rc + i, c_re]
                            wci = W_t2f[rc + i, c_im]
                            wsr = W_t2f[rs + i, c_re]
                            wsi = W_t2f[rs + i, c_im]
                            sk +=
                                _fast_hypot(wcr - wsi, wci + wsr) +
                                _fast_hypot(wcr + wsi, wci - wsr)
                        end
                        s += wk * _INV_SQRT2 * sk
                    end
                    val = s / t2f_wl[c]
                    val > Z1_t2f && (Z1_t2f = val)
                end
            end
        end
    end

    Q_norm = 0.0
    if max_q_nz_k >= 0
        @inbounds for j in 1:n
            s = 0.0
            for i in 1:n
                s += _fast_abs(Q_x[1, i, j])
                for k in 1:max_q_nz_k
                    s += 2.0 * _fast_abs(Q_x[k + 1, i, j])
                end
                if has_vel
                    s += _fast_abs(Q_dx[1, i, j])
                    for k in 1:max_q_nz_k
                        s += 2.0 * _fast_abs(Q_dx[k + 1, i, j])
                    end
                else
                    # Check if Q_dx has any nonzero entry
                    if !iszero(Q_dx[1, i, j])
                        return (false, Inf, Inf)
                    end
                    for k in 1:max_q_nz_k
                        iszero(Q_dx[k + 1, i, j]) || return (false, Inf, Inf)
                    end
                end
            end
            s > Q_norm && (Q_norm = s)
        end
    end
    Z1_t2t = ctx.tail_L_inv * Q_norm
    Z1 = max(Z1_f2t, Z1_t2f + Z1_t2t)

    # 6. ||A|| in weighted l^1 -> unweighted l^1, directly from real A_R for l in 0:M_cert
    A_M_norm = 0.0
    # Columns l = 0
    @inbounds for j in 1:n
        s = 0.0
        for i in 1:n
            s += abs(A_R[i, j])
        end
        for k in 1:M_cert
            wk = has_vel ? max(1.0, k * ω) : 1.0
            rc = (2 * k - 1) * n
            rs = 2 * k * n
            sk = 0.0
            for i in 1:n
                sk += _fast_hypot(A_R[rc + i, j], A_R[rs + i, j])
            end
            s += _SQRT2 * wk * sk
        end
        s > A_M_norm && (A_M_norm = s)
    end
    # Columns l = 1:M_cert (by conjugate symmetry, col(-l, j) has identical norm to col(+l, j))
    @inbounds for l in 1:M_cert
        cc = (2 * l - 1) * n
        cs = 2 * l * n
        for j in 1:n
            col_c = cc + j
            col_s = cs + j
            s = 0.0
            for i in 1:n
                s += _fast_hypot(A_R[i, col_c], A_R[i, col_s])
            end
            s *= _INV_SQRT2
            for k in 1:M_cert
                wk = has_vel ? max(1.0, k * ω) : 1.0
                rc = (2 * k - 1) * n
                rs = 2 * k * n
                sk = 0.0
                for i in 1:n
                    acc_c = A_R[rc + i, col_c]
                    acs_c = A_R[rs + i, col_c]
                    acc_s = A_R[rc + i, col_s]
                    acs_s = A_R[rs + i, col_s]
                    sk +=
                        _fast_hypot(acc_c + acs_s, acs_c - acc_s) +
                        _fast_hypot(acc_c - acs_s, acs_c + acc_s)
                end
                s += 0.5 * wk * sk
            end
            s > A_M_norm && (A_M_norm = s)
        end
    end
    A_norm = max(A_M_norm, ctx.tail_L_inv)

    # 7. ||a_cert||_X and radii polynomial
    a_norm = 0.0
    @inbounds for j in 1:n
        a_norm += _fast_abs(ws.a_cur[1, j])
        for k in 1:M_cert
            wk = has_vel ? max(1.0, k * ω) : 1.0
            a_norm += 2.0 * wk * _fast_abs(ws.a_cur[k + 1, j])
        end
    end

    ok, r_ref = _solve_radii_polynomial(Y0, Z1, A_norm, a_norm, ctx.deg_coeffs)
    ok || return (false, Inf, Inf)

    refine_dist = _orbit_distance(ws.a_cur, ws.a_bar)
    return (true, refine_dist + r_ref, refine_dist)
end

function _try_build_ode_verifier(res::Result)
    (isempty(res.solutions) || branch_count(res) == 0) && return nothing
    eom = source(res)
    eom isa HarmonicEquation{DifferentialEquation} || return nothing
    # Krylov-Bogoliubov averaged equations use Lie-transformed coordinates, not raw Fourier modes
    (hasproperty(eom, :last_order) && !isempty(eom.last_order)) && return nothing
    any(hv -> hv.kind == LimitCycleFrequency, eom.variables) && return nothing
    diff_eq = source(eom)
    isempty(diff_eq.complex_variables) || return nothing
    try
        return _build_ode_verifier(res)
    catch e
        e isa ArgumentError && return nothing
        rethrow()
    end
end

function _record_certified_orbit!(
    certified_orbits::Vector{Tuple{Int,Matrix{ComplexF64},Float64}},
    ver_idx::BitVector,
    rad_idx::Union{Nothing,Vector{Float64}},
    b::Int,
    a_cur::Matrix{ComplexF64},
    r::Float64,
    ref_dist::Float64,
)
    dup = 0
    for ci in eachindex(certified_orbits)
        if _orbit_distance(certified_orbits[ci][2], a_cur) < 1e-4
            dup = ci
            break
        end
    end
    if dup == 0
        push!(certified_orbits, (b, copy(a_cur), ref_dist))
        ver_idx[b] = true
        rad_idx === nothing || (rad_idx[b] = r)
    elseif ref_dist < certified_orbits[dup][3]
        old_b = certified_orbits[dup][1]
        ver_idx[old_b] = false
        rad_idx === nothing || (rad_idx[old_b] = Inf)
        certified_orbits[dup] = (b, copy(a_cur), ref_dist)
        ver_idx[b] = true
        rad_idx === nothing || (rad_idx[b] = r)
    else
        ver_idx[b] = false
        rad_idx === nothing || (rad_idx[b] = Inf)
    end
    return nothing
end

function _filter_hb_physical_chunk!(
    verifier::_ODEVerifier,
    solutions::Array{Vector{Vector{S}},D},
    phys_class::Array{BitVector,D},
    pars::Vector{Vector{P}},
    n_vars::Int,
    n_pars::Int,
    n_branches::Int,
    lo::Int,
    hi::Int,
) where {D,S,P}
    cart = CartesianIndices(solutions)
    ws = _CertWorkspace(verifier)
    swept_vals = Vector{Float64}(undef, n_pars)
    free_vals = Vector{Float64}(undef, n_vars + n_pars)
    point_verified = BitVector(undef, n_branches)
    certified_orbits = Tuple{Int,Matrix{ComplexF64},Float64}[]

    for lin in lo:hi
        idx = cart[lin]
        phys_idx = phys_class[lin]
        any(phys_idx) || continue
        @inbounds for i in 1:n_pars
            swept_vals[i] = Float64(real(pars[i][idx[i]]))
            free_vals[n_vars + i] = swept_vals[i]
        end

        ctx = try
            _prepare_point_context(verifier, ws, swept_vals, nothing, true)
        catch e
            e isa ArgumentError && continue
            rethrow()
        end

        empty!(certified_orbits)
        fill!(point_verified, false)
        sols_idx = solutions[lin]
        for b in 1:n_branches
            phys_idx[b] || continue
            sol_b = sols_idx[b]
            @inbounds for j in 1:n_vars
                free_vals[j] = Float64(real(sol_b[j]))
            end
            ok, r, ref_dist = _certify_branch!(
                verifier, ws, ctx, free_vals, swept_vals; refine=true
            )
            if ok
                _record_certified_orbit!(
                    certified_orbits, point_verified, nothing, b, ws.a_cur, r, ref_dist
                )
            end
        end
        phys_idx .&= point_verified
    end
    return nothing
end

function _filter_hb_physical!(res::Result)
    verifier = _try_build_ode_verifier(res)
    isnothing(verifier) && return nothing

    pars = collect(values(res.swept_parameters))
    n_vars = length(get_variables(res))
    n_pars = length(pars)
    phys_class = res.classes["physical"]
    n_branches = branch_count(res)
    sols = res.solutions

    _run_chunks!(length(sols)) do lo, hi
        return _filter_hb_physical_chunk!(
            verifier, sols, phys_class, pars, n_vars, n_pars, n_branches, lo, hi
        )
    end
    return nothing
end

function _certify_solutions_chunk!(
    verifier::_ODEVerifier,
    solutions::Array{Vector{Vector{S}},D},
    verified::Array{BitVector,D},
    radii::Array{Vector{Float64},D},
    pars::Vector{Vector{P}},
    n_vars::Int,
    n_pars::Int,
    n_branches::Int,
    max_harmonic::Union{Nothing,Int},
    refine::Bool,
    im_tol::Float64,
    lo::Int,
    hi::Int,
) where {D,S,P}
    cart = CartesianIndices(solutions)
    ws = _CertWorkspace(verifier)
    swept_vals = Vector{Float64}(undef, n_pars)
    free_vals = Vector{Float64}(undef, n_vars + n_pars)
    certified_orbits = Tuple{Int,Matrix{ComplexF64},Float64}[]

    for lin in lo:hi
        idx = cart[lin]
        sols_idx = solutions[lin]
        ver_idx = verified[lin]
        rad_idx = radii[lin]

        has_physical = false
        for b in 1:n_branches
            if _is_physical(sols_idx[b]; im_tol)
                has_physical = true
                break
            end
        end
        if !has_physical
            fill!(ver_idx, false)
            fill!(rad_idx, NaN)
            continue
        end

        @inbounds for i in 1:n_pars
            swept_vals[i] = Float64(real(pars[i][idx[i]]))
            free_vals[n_vars + i] = swept_vals[i]
        end

        ctx = _prepare_point_context(verifier, ws, swept_vals, max_harmonic, refine)
        empty!(certified_orbits)

        for b in 1:n_branches
            sol = sols_idx[b]
            if !_is_physical(sol; im_tol)
                ver_idx[b] = false
                rad_idx[b] = NaN
                continue
            end
            @inbounds for j in 1:n_vars
                free_vals[j] = Float64(real(sol[j]))
            end
            ok, r, ref_dist = _certify_branch!(
                verifier, ws, ctx, free_vals, swept_vals; refine
            )
            if ok
                _record_certified_orbit!(
                    certified_orbits, ver_idx, rad_idx, b, ws.a_cur, r, ref_dist
                )
            else
                ver_idx[b] = false
                rad_idx[b] = Inf
            end
        end
    end
    return nothing
end

"""
$(TYPEDSIGNATURES)

Certify which physical steady states in `res` correspond to genuine periodic orbits of the
underlying `DifferentialEquation` using algebraic Fourier-Newton refinement followed by the
Fourier-space ``\\ell^1`` radii-polynomial (Urabe / Newton-Kantorovich) theorem.

Stores the resulting boolean classification under `res.classes["verified"]` and returns an
array of rigorous ``L^\\infty`` error bounds (in the same shape as `res.solutions`): if a
solution is certified with radius `r`, there exists a unique exact periodic orbit
``x^*(t)`` of the original ODE satisfying ``\\|x^* - \\bar{x}\\|_\\infty \\le r``.
Uncertified physical solutions receive `Inf`, and non-physical solutions receive `NaN`.

Keywords:
- `refine=true`: refine each candidate via damped Fourier-Newton on the exact ODE before
  certifying (and deduplicate multiple HB roots that converge to the same exact orbit),
  allowing low-harmonic HB branches to be certified while still rejecting spurious roots.
- `max_harmonic=nothing`: finite Fourier cutoff used for refinement and Hill-matrix
  inversion (defaults to `min(25, max(3 * M_0, ceil(Int, 8 / ω), 11))`).
"""
function certify_solutions!(
    res::Result{D,S}; max_harmonic::Union{Nothing,Int}=nothing, refine::Bool=true
) where {D,S}
    verifier = _build_ode_verifier(res)
    pars = collect(values(res.swept_parameters))
    n_vars = length(get_variables(res))
    n_pars = length(pars)
    n_branches = branch_count(res)
    n_pts = length(res.solutions)
    im_tol::Float64 = IM_TOL

    verified = _similar(BitVector, res)
    radii = [fill(NaN, n_branches) for _ in CartesianIndices(res.solutions)]
    sols = res.solutions

    _run_chunks!(length(sols)) do lo, hi
        return _certify_solutions_chunk!(
            verifier,
            sols,
            verified,
            radii,
            pars,
            n_vars,
            n_pars,
            n_branches,
            max_harmonic,
            refine,
            im_tol,
            lo,
            hi,
        )
    end

    res.classes["verified"] = verified
    return radii
end
