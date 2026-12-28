"""
$(TYPEDEF)

Stores the steady states of a HarmonicEquation.

# Fields
$(TYPEDFIELDS)

"""
mutable struct Result{
    D,
    SolType<:Number,
    ParType<:Number,
    F,
    Spectrum,
    Prob<:HomotopyContinuationProblem,
    Store<:AbstractArray,
}
    "The variable values of steady-state solutions."
    solutions::Store
    "Values of all parameters for all solutions."
    swept_parameters::OrderedDict{Num,Vector{ParType}}
    "The parameters fixed throughout the solutions."
    fixed_parameters::OrderedDict{Num,ParType}
    "The `HomotopyContinuationProblem` used to generate this."
    problem::Prob
    """
    Maps strings such as \"stable\", \"physical\" etc to arrays of values,
    classifying the solutions (see method `classify_solutions!`).
    """
    classes::Dict{String,Array{BitVector,D}}
    """
    Create binary classification of the solutions, such that each solution point receives
    an identifier based on its permutation of stable branches (allows to distinguish between
    different phases, which may have the same number of stable solutions). It works by
    converting each bitstring `[is_stable(solution_1), is_stable(solution_2), ...,]` into
    unique labels.
    """
    binary_labels::Array{Int64,D}
    """
    The Jacobian function with `fixed_parameters` already substituted. Accepts a vector
    specifying the solution. If problem.jacobian is a symbolic matrix, this holds a compiled
    function.
    """
    jacobian::F
    "The spectrum that decides the stability of the solutions, see `stability_spectrum`."
    spectrum::Spectrum
    "Seed used for the solver"
    seed::UInt32
    "Imaginary-part tolerance used to classify real/physical solutions."
    im_tol::Float64
    "Machine-readable completeness audit for this solve."
    certificate::CompletenessCertificate
end

function Result(
    solutions::Store,
    swept_parameters::OrderedDict{Num,Vector{ParType}},
    fixed_parameters::OrderedDict{Num,ParType},
    problem::Prob,
    classes::Dict{String,Array{BitVector,D}},
    binary_labels::Array{Int64,D},
    jacobian::F,
    seed::UInt32,
    im_tol::Float64=DEFAULT_IM_TOL,
    cert::CompletenessCertificate=_default_certificate(),
) where {
    D,
    ParType<:Number,
    F,
    Prob<:HomotopyContinuationProblem,
    Store<:Union{
        Array{PhysicalPointSolutions,D},Array{Vector{Vector{T}},D} where {T<:Number}
    },
}
    SolType = solution_type(Store)
    spectrum = if (isdefined(problem, :jacobian) && jacobian === problem.jacobian)
        problem.spectrum
    else
        FirstOrderSpectrum(jacobian)
    end

    return Result{D,SolType,ParType,F,typeof(spectrum),Prob,Store}(
        solutions,
        swept_parameters,
        fixed_parameters,
        problem,
        classes,
        binary_labels,
        jacobian,
        spectrum,
        seed,
        im_tol,
        cert,
    )
end

function Result(
    solutions,
    swept_parameters,
    fixed_parameters,
    problem,
    classes,
    binary_labels,
    jacobian,
    seed,
    im_tol::Real=DEFAULT_IM_TOL,
    cert::CompletenessCertificate=_default_certificate(),
)
    soltype = solution_type(solutions)
    partype = parameter_type(swept_parameters, fixed_parameters)
    dim = ndims(solutions)
    spectrum = if (isdefined(problem, :jacobian) && jacobian === problem.jacobian)
        problem.spectrum
    else
        FirstOrderSpectrum(jacobian)
    end

    return Result{
        dim,
        soltype,
        partype,
        typeof(jacobian),
        typeof(spectrum),
        typeof(problem),
        typeof(solutions),
    }(
        solutions,
        swept_parameters,
        fixed_parameters,
        problem,
        classes,
        binary_labels,
        jacobian,
        spectrum,
        seed,
        Float64(im_tol),
        cert,
    )
end

"""
    certificate(res::Result) -> CompletenessCertificate

Return the [`CompletenessCertificate`](@ref) recording the solver audit for `res`.
"""
certificate(res::Result)::CompletenessCertificate = res.certificate
is_complete(res::Result)::Bool = is_complete(res.certificate)
is_box_complete(res::Result)::Bool = is_box_complete(res.certificate)

Symbolics.get_variables(res::Result) = get_variables(res.problem)

"""
$(TYPEDSIGNATURES)

Return the system the problem behind `res` was generated from, usually a `HarmonicEquation`.
Returns `nothing` if the problem was built from explicitly entered equations.
"""
QuestBase.source(res::Result) = source(res.problem)

"""
$(TYPEDSIGNATURES)

Return the type of the system the problem behind `res` was generated from, or `Nothing` if
it carries no source system.
"""
QuestBase.source_type(res::Result) = source_type(res.problem)

function _harmonic_equation(res::Result, what::AbstractString)
    return _harmonic_equation(res.problem, what)
end

function Base.show(io::IO, r::Result)
    println(io, "A steady state result for ", length(r.solutions), " parameter points")
    n_branches = branch_count(r)
    println(io, "\nSolution branches:   ", n_branches)
    if n_branches > 0 && haskey(r.classes, "physical")
        if r.solutions isa Array{PhysicalPointSolutions}
            n_phys_pts = count(any, r.classes["physical"])
            println(io, "   pts with real:    ", n_phys_pts)
        else
            println(io, "   of which real:    ", count(any, get_class(r, "physical")))
        end
    end
    if n_branches > 0 && haskey(r.classes, "stable")
        if r.solutions isa Array{PhysicalPointSolutions}
            n_stab_pts = count(any, r.classes["stable"])
            println(io, "   pts with stable:  ", n_stab_pts)
        else
            println(io, "   of which stable:  ", count(any, get_class(r, "stable")))
        end
    end
    println(io, "\nClasses: ", join(keys(r.classes), ", "))
    return println(io, "Completeness: ", r.certificate)
end

# assume this order of variables in all compiled function (transform_solutions, Jacobians)
function _free_symbols(res::Result)
    return cat(res.problem.variables, collect(keys(res.swept_parameters)); dims=1)
end

# overload to use [] for indexing
Base.getindex(r::Result, idx) = get_single_solution(r, idx)
Base.size(r::Result) = size(r.solutions)

function branch_count(r::Result)::Int
    isempty(r.solutions) && return 0
    return length(first(r.solutions))
end

function branch_count(
    r::Result{D,Float64,P,F,Sp,Pr,Array{PhysicalPointSolutions,D}}
)::Int where {D,P,F,Sp,Pr}
    isempty(r.solutions) && return 0
    m = 0
    @inbounds for ps in r.solutions
        b = _max_branch_id(ps)
        b > m && (m = b)
    end
    return m
end

get_branch(r::Result, idx) = getindex.(r.solutions, idx)

function get_branch(
    r::Result{D,Float64,P,F,Sp,Pr,Array{PhysicalPointSolutions,D}}, idx::Int
) where {D,P,F,Sp,Pr}
    nvars = length(r.problem.variables)
    out = Array{Vector{Float64},D}(undef, size(r.solutions))
    @inbounds for i in eachindex(r.solutions)
        ps = r.solutions[i]
        slot = _branch_slot(ps, idx)
        out[i] = slot == 0 ? fill(NaN, nvars) : Vector{Float64}(ps[slot])
    end
    return out
end

dimension(res::Result) = length(size(res.solutions)) # give solution dimensionality

function _resolve_class_masks(
    res::Result{D}, class, not_class
)::Tuple{Vector{Array{BitVector,D}},Vector{Array{BitVector,D}}} where {D}
    pos_cls = if class == "all"
        Array{BitVector,D}[]
    else
        Array{BitVector,D}[res.classes[c] for c in _str_to_vec(class)]
    end
    neg_cls = Array{BitVector,D}[res.classes[c] for c in _str_to_vec(not_class)]
    return pos_cls, neg_cls
end

@inline function _slot_in_classes(
    pos_cls::Vector{Array{BitVector,D}}, neg_cls::Vector{Array{BitVector,D}}, i, slot::Int
)::Bool where {D}
    @inbounds for cls in pos_cls
        cls[i][slot] || return false
    end
    @inbounds for cls in neg_cls
        cls[i][slot] && return false
    end
    return true
end

"""
    phase_diagram(res::Result{D}; class="physical", not_class=[]) where {D}

Calculate the phase diagram from a `Result` object by summing over the number of
states at each swept parameters. For `S_N` twin-clique quotient results stored under
[`PhysicalOnly`](@ref), each stored column represents one canonical permutation orbit
whose multiplicity is recorded in `res.solutions[i].orbit_sizes`.

# Keyword arguments
Class selection done by passing `String` or `Vector{String}` as kwarg:

    class::String       :   only count solutions in this class ("all" --> plot everything)
    not_class::String   :   do not count solutions in this class

# Returns
- Array{Int64,D}: Sum of states after applying the specified class masks
"""
function phase_diagram(res::Result; class="physical", not_class=[])
    return sum.(_get_mask(res, class, not_class))
end

function phase_diagram(
    res::Result{D,Float64,P,F,Sp,Pr,Array{PhysicalPointSolutions,D}};
    class="physical",
    not_class=[],
) where {D,P,F,Sp,Pr}
    out = Array{Int,D}(undef, size(res.solutions))
    if class == "all" && isempty(not_class)
        @inbounds for i in eachindex(res.solutions)
            out[i] = length(res.solutions[i])
        end
        return out
    end
    pos_cls, neg_cls = _resolve_class_masks(res, class, not_class)
    @inbounds for i in eachindex(res.solutions)
        r_k = length(res.solutions[i])
        cnt = 0
        for s in 1:r_k
            _slot_in_classes(pos_cls, neg_cls, i, s) && (cnt += 1)
        end
        out[i] = cnt
    end
    return out
end

"""
    swept_parameters(res::Result)

Return the swept parameter grid vector for a 1D [`Result`](@ref), or the vector of swept
parameter grid vectors for higher-dimensional sweeps.
"""
function swept_parameters(res::Result{D}) where {D}
    X = collect(values(res.swept_parameters))
    return D == 1 ? X[1] : X
end

"""
    swept_parameter(res::Result, x)

Return the vector of grid values for the swept parameter `x` (a symbolic variable or string
name) stored in `res`.
"""
swept_parameter(res::Result, x::Num) = res.swept_parameters[x]
swept_parameter(res::Result, x::SymbolicUtils.BasicSymbolic) = res.swept_parameters[Num(x)]
function swept_parameter(res::Result, x::String)
    is_swept_parameter(res, x)
    return res.swept_parameters[_parse_expression(x)]
end

"""
    attractors(res::Result{D}; class="stable", not_class=[]) where D

Extract attractors from a [`Result`](@ref) object. Returns an array of dictionaries, where
each dictionary maps branch identifier to the attractor. The attractors are filtered by their
corresponding class.

# Keyword arguments
Class selection done by passing `String` or `Vector{String}` as kwarg:

    class::String       :   only count solutions in this class ("all" --> plot everything)
    not_class::String   :   do not count solutions in this class


# Returns
`Array{Dict,D}`: Vector of dictionaries mapping branch indices to points satisfying
  the stability criteria at each parameter value
"""
function attractors(res::Result{D}; class="stable", not_class=[]) where {D}
    Y = _get_mask(res, class, not_class)
    return map(enumerate(Y)) do (idx, bools)
        return Dict(i => get_branch(res, i)[idx] for (i, bool) in pairs(bools) if bool)
    end
end

function attractors(
    res::Result{D,Float64,P,F,Sp,Pr,Array{PhysicalPointSolutions,D}};
    class="stable",
    not_class=[],
) where {D,P,F,Sp,Pr}
    pos_cls, neg_cls = _resolve_class_masks(res, class, not_class)
    out = Array{Dict{Int,Vector{Float64}},D}(undef, size(res.solutions))
    @inbounds for i in eachindex(res.solutions)
        ps = res.solutions[i]
        d = Dict{Int,Vector{Float64}}()
        for s in 1:length(ps)
            if _slot_in_classes(pos_cls, neg_cls, i, s)
                d[_branch_id_at_slot(ps, s)] = Vector{Float64}(ps[s])
            end
        end
        out[i] = d
    end
    return out
end

function is_variable(res::Result, x::String)
    vars = res.problem.variables
    x_index = findfirst(sym -> string(sym) == x, vars)
    isnothing(x_index) && error("The variable $x is not a defined variable.")
    return true
end

function is_swept_parameter(res::Result, z::String)
    # compare strings because type Num cannot be compared
    swept_pars = res.swept_parameters.keys
    z_index = findfirst(sym -> string(sym) == z, swept_pars)
    isnothing(z_index) && error("The variable $z was not swept over.")
    return true
end
is_swept_parameter(res::Result, z::Num) = is_swept_parameter(res::Result, string(z))
function is_swept_parameter(res::Result, z::SymbolicUtils.BasicSymbolic)
    return is_swept_parameter(res, string(z))
end
