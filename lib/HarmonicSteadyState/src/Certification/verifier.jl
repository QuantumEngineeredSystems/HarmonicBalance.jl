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
    isempty(QuestBase.complex_variables(diff_eq)) || throw(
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
                        if QuestBase.occurs_in(sw, ucoeff)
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
                        QuestBase.occurs_in(t_unwrapped, ucoeff)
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
                push!(monomial_time_dep, QuestBase.occurs_in(t_unwrapped, unwrap(coeff)))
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
