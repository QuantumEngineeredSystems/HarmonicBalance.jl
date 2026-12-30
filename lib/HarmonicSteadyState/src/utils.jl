function build_parameter_grid(
    sweeps::OrderedDict{Num,Vector{T}},
    fixed_parameters::OrderedDict{Num,T},
    permutation::Vector{Int},
) where {T}
    swept_vecs = collect(values(sweeps))
    fixed_vals = collect(values(fixed_parameters))
    n_swept = length(swept_vecs)
    n_total = length(permutation)
    dims = Tuple(length(v) for v in swept_vecs)
    out = Array{Vector{T},length(swept_vecs)}(undef, dims)
    @inbounds for idx in CartesianIndices(out)
        p = Vector{T}(undef, n_total)
        for k in 1:n_total
            src = permutation[k]
            p[k] = src <= n_swept ? swept_vecs[src][idx[src]] : fixed_vals[src - n_swept]
        end
        out[idx] = p
    end
    return out
end

function build_parameter_grid(
    sweeps::OrderedDict, fixed_parameters::OrderedDict, permutation::Vector{Int}
)
    sw, fx = promote_types(sweeps, fixed_parameters)
    return build_parameter_grid(sw, fx, permutation)
end
@noinline function to_ordered_dict(@nospecialize(x))::OrderedDict{Num,Any}
    x isa OrderedDict{Num,Any} && return x
    d = OrderedDict{Num,Any}()
    if x isa Pair
        d[first(x)] = last(x)
    elseif x isa AbstractDict
        for (k, v) in pairs(x)
            d[k] = v
        end
    else
        for p in x
            d[first(p)] = last(p)
        end
    end
    return d
end

function parameter_type(sweeps::AbstractDict, fixed_parameters::AbstractDict)
    T = Union{}
    for range in values(sweeps), value in range
        T = promote_type(T, typeof(value))
    end
    for value in values(fixed_parameters)
        T = promote_type(T, typeof(value))
    end
    return T
end

function promote_types_typed(
    ::Type{T}, sweeps::AbstractDict, fixed_parameters::AbstractDict
) where {T}
    promoted_sweeps = OrderedDict{Num,Vector{T}}()
    for (key, range) in pairs(sweeps)
        promoted_sweeps[key] = Vector{T}(range)
    end
    promoted_fixed = OrderedDict{Num,T}()
    for (key, val) in pairs(fixed_parameters)
        promoted_fixed[key] = T(val)
    end
    return promoted_sweeps, promoted_fixed
end

function with_promoted_parameters(
    f::F, @nospecialize(swept), @nospecialize(fixed)
) where {F}
    raw_sw = to_ordered_dict(swept)
    raw_fx = to_ordered_dict(fixed)
    T = parameter_type(raw_sw, raw_fx)
    if T === Float64
        swept_p, fixed_p = promote_types_typed(Float64, raw_sw, raw_fx)
        return f(swept_p, fixed_p)
    elseif T === ComplexF64
        swept_p, fixed_p = promote_types_typed(ComplexF64, raw_sw, raw_fx)
        return f(swept_p, fixed_p)
    else
        swept_p, fixed_p = promote_types_typed(T, raw_sw, raw_fx)
        return f(swept_p, fixed_p)
    end
end

function promote_types(sweeps::AbstractDict, fixed_parameters::AbstractDict)
    return with_promoted_parameters(tuple, sweeps, fixed_parameters)
end

"Remove occurrences of `sweeps` elements from `fixed_parameters`."
function filter_duplicate_parameters(sweeps, fixed_parameters)
    new_params = copy(fixed_parameters)
    for par in keys(sweeps)
        delete!(new_params, par)
    end
    return new_params
end

""" Project the array `a` into the real axis, warning if its contents are complex. """
function realify(a::Array{T}; warning="", im_tol::Float64=DEFAULT_IM_TOL) where {T<:Number}
    warned = false
    a_real = similar(a, real(T))
    for i in eachindex(a)
        if !isnan(a[i]) && !warned && !is_real(a[i]; im_tol)
            @warn "Values with non-negligible complex parts have
            been projected on the real axis! " * warning
            warned = true
        end
        a_real[i] = real(a[i])
    end
    return a_real
end

realify(a::Array{<:Real}; warning="", im_tol::Float64=DEFAULT_IM_TOL) = a

function is_real(x; im_tol::Float64=DEFAULT_IM_TOL)
    return abs(imag(x)) / abs(real(x)) < im_tol || abs(x) < 1e-70
end

ensure_string_vector(s::Vector) = s
ensure_string_vector(s) = [s]

parse_expression(x::Expr)::Num = Symbolics.parse_expr_to_symbolic(x, @__MODULE__)
parse_expression(x::Symbol)::Num = Symbolics.parse_expr_to_symbolic(x, @__MODULE__)
parse_expression(x::String)::Num = parse_expression(Meta.parse(x))

@inline function run_chunks!(
    f::F, n_pts::Int; nt::Int=min(Threads.nthreads(), n_pts), single_thread_blas::Bool=false
) where {F}
    n_pts <= 0 && return nothing
    if nt <= 1 || n_pts == 1
        f(1, n_pts)
        return nothing
    end
    old_blas = single_thread_blas ? BLAS.get_num_threads() : 0
    single_thread_blas && BLAS.set_num_threads(1)
    try
        Threads.@threads for tid in 1:nt
            lo = div((tid - 1) * n_pts, nt) + 1
            hi = div(tid * n_pts, nt)
            lo <= hi && f(lo, hi)
        end
    finally
        single_thread_blas && BLAS.set_num_threads(old_blas)
    end
    return nothing
end
