"""
    AbstractStoragePolicy

Abstract supertype for solution storage policies passed to [`WarmUp`](@ref).
Concrete policies: [`AllSolutions`](@ref) and [`PhysicalOnly`](@ref).
"""
abstract type AbstractStoragePolicy end

"""
    AllSolutions(; max_bytes = 2 * 1024^3)

Retain all tracked complex solutions (default for [`WarmUp`](@ref), preserving full
complex branch compatibility). `max_bytes` guards against accidental dense-array OOM
when `n_points * n_paths * n_vars * 16` exceeds the limit.
"""
struct AllSolutions <: AbstractStoragePolicy
    max_bytes::Int
end
function AllSolutions(; max_bytes::Int=2 * 1024^3)
    max_bytes > 0 || throw(ArgumentError("`max_bytes` must be positive."))
    return AllSolutions(max_bytes)
end

"""
    PhysicalOnly(; verify = true)

Stream homotopy endpoints through `HomotopyContinuation.foreach_path_view`, retaining only
real physical steady states in compact [`PhysicalPointSolutions`](@ref) columns (`Float64`,
zero `NaN` padding). When `verify = true`, runs `CompactDigest` collision auditing and
Newton reality verification.

For `S_N` and `S_c x S_{N-c}` twin-clique reductions (where `N!` permutations cannot be
enumerated), each column stores one canonical representative per permutation orbit and its
multiplicity is recorded in `ps.orbit_sizes`. All other solvers (including `Z_2` and `C_N`
symmetries) expand full physical steady-state sets.
"""
struct PhysicalOnly <: AbstractStoragePolicy
    verify::Bool
end
PhysicalOnly(; verify::Bool=true) = PhysicalOnly(verify)

"""
    CompletenessLevel

Scoped enum indicating the epistemic completeness status recorded in a
[`HarmonicSteadyState.CompletenessCertificate`](@ref):
- `CompletenessLevel.CERTIFIED_CAP`: unconditional global ``\\mathbb{R}^n`` computer-assisted
  proof via outward-rounded interval arithmetic and contraction.
- `CompletenessLevel.CERTIFIED_BOX`: rigorous computer-assisted proof on a specified finite
  physical domain `B` (not global ``\\mathbb{R}^n``).
- `CompletenessLevel.PROVEN_HOMOTOPY`: complete algebraic homotopy tracking with zero
  failed paths and zero unresolved collisions.
- `CompletenessLevel.INCOMPLETE`: solver hit a certified complexity ceiling, unverified
  boxes, failed paths, or unresolved collisions.
- `CompletenessLevel.HEURISTIC`: non-exhaustive method (for example,
  [`HarmonicSteadyState.Monodromy`](@ref) without a proven root count).
"""
module CompletenessLevel
@enum T::UInt8 begin
    CERTIFIED_CAP = 0
    CERTIFIED_BOX = 1
    PROVEN_HOMOTOPY = 2
    INCOMPLETE = 3
    HEURISTIC = 4
end
end

"""
    CompletenessCertificate

Machine-readable audit record attached to every [`Result`](@ref), summarizing the solver
method, tracking/box counts, and epistemic completeness status. Check with
[`is_complete`](@ref) and inspect with [`certificate`](@ref).

# Fields
$(TYPEDFIELDS)
"""
struct CompletenessCertificate
    """Epistemic completeness level."""
    level::CompletenessLevel.T
    """Diagnostic label describing the solver path executed (never dispatched on)."""
    method::String
    """Total homotopy paths tracked (0 for non-homotopy solvers)."""
    paths_tracked::Int64
    """Unique finite solutions recovered (or certified real roots for `ContractiveReduction`)."""
    unique_finite::Int64
    """Paths classified as diverging to infinity."""
    at_infinity::Int64
    """Number of failed homotopy paths."""
    failed::Int64
    """Number of unresolved path collisions after extended-precision verification."""
    unresolved_collisions::Int64
    """Number of unverified interval boxes remaining at termination."""
    boxes_unverified::Int64
    """Certified LMI contraction margin `mu_cert` for `ContractiveReduction`, or `NaN` for `WarmUp`."""
    margin::Float64
end

function CompletenessCertificate(;
    level::CompletenessLevel.T=CompletenessLevel.PROVEN_HOMOTOPY,
    method::String="homotopy",
    paths_tracked::Integer=0,
    unique_finite::Integer=0,
    at_infinity::Integer=0,
    failed::Integer=0,
    unresolved_collisions::Integer=0,
    boxes_unverified::Integer=0,
    margin::Real=NaN,
)
    return CompletenessCertificate(
        level,
        method,
        Int64(paths_tracked),
        Int64(unique_finite),
        Int64(at_infinity),
        Int64(failed),
        Int64(unresolved_collisions),
        Int64(boxes_unverified),
        Float64(margin),
    )
end

function default_certificate()::CompletenessCertificate
    return CompletenessCertificate(;
        level=CompletenessLevel.PROVEN_HOMOTOPY, method="homotopy"
    )
end

@inline function homotopy_completeness_level(
    failed::Integer, collisions::Integer; heuristic::Bool=false
)::CompletenessLevel.T
    heuristic && return CompletenessLevel.HEURISTIC
    return if (failed == 0 && collisions == 0)
        CompletenessLevel.PROVEN_HOMOTOPY
    else
        CompletenessLevel.INCOMPLETE
    end
end

"""
    is_complete(c::CompletenessCertificate) -> Bool
    is_complete(res::Result) -> Bool

Return `true` if `c` (or `certificate(res)`) records a proven complete solve
(`CERTIFIED_CAP` or `PROVEN_HOMOTOPY`) with zero failed paths, zero unresolved collisions,
and zero unverified boxes.
"""
function is_complete(c::CompletenessCertificate)::Bool
    ok_level =
        c.level == CompletenessLevel.CERTIFIED_CAP ||
        c.level == CompletenessLevel.PROVEN_HOMOTOPY
    return ok_level &&
           c.failed == 0 &&
           c.unresolved_collisions == 0 &&
           c.boxes_unverified == 0
end

"""
    is_box_complete(c::CompletenessCertificate) -> Bool
    is_box_complete(res::Result) -> Bool

Return `true` if `c` (or `certificate(res)`) records a rigorous computer-assisted proof on a
bounded domain (`CERTIFIED_BOX`) or globally (`CERTIFIED_CAP`) with zero unverified boxes.
"""
function is_box_complete(c::CompletenessCertificate)::Bool
    ok_level =
        c.level == CompletenessLevel.CERTIFIED_CAP ||
        c.level == CompletenessLevel.CERTIFIED_BOX
    return ok_level &&
           c.failed == 0 &&
           c.unresolved_collisions == 0 &&
           c.boxes_unverified == 0
end

function Base.show(io::IO, c::CompletenessCertificate)
    print(
        io,
        "CompletenessCertificate(",
        c.level,
        ", method=",
        repr(c.method),
        ", complete=",
        is_complete(c),
    )
    is_cap =
        c.level == CompletenessLevel.CERTIFIED_CAP ||
        c.level == CompletenessLevel.CERTIFIED_BOX ||
        c.boxes_unverified > 0 ||
        isfinite(c.margin)
    if !is_cap
        print(
            io,
            ", paths=",
            c.paths_tracked,
            ", finite=",
            c.unique_finite,
            ", inf=",
            c.at_infinity,
            ", failed=",
            c.failed,
            ", collisions=",
            c.unresolved_collisions,
        )
    else
        print(io, ", unique=", c.unique_finite, ", unverified=", c.boxes_unverified)
        isfinite(c.margin) && print(io, ", margin=", round(c.margin; sigdigits=4))
    end
    return print(io, ")")
end

const ColumnView = SubArray{
    Float64,1,Matrix{Float64},Tuple{Base.Slice{Base.OneTo{Int}},Int},true
}

"""
    PhysicalPointSolutions

Compact column-major real solution store for a single parameter grid point.
Each column of `data` is one real steady state of length `nvars`, with zero `NaN` padding.
Persistent branch identifiers are stored in sorted `branch_ids` (empty means `1:size(data, 2)`),
and optional symmetry orbit multiplicities in `orbit_sizes` (empty means all `1`).
"""
struct PhysicalPointSolutions <: AbstractVector{ColumnView}
    data::Matrix{Float64}
    branch_ids::Vector{Int}
    orbit_sizes::Vector{Int}
end

function PhysicalPointSolutions(data::Matrix{Float64})
    return PhysicalPointSolutions(data, Int[], Int[])
end

function PhysicalPointSolutions(nvars::Int)
    return PhysicalPointSolutions(Matrix{Float64}(undef, nvars, 0), Int[], Int[])
end

function PhysicalPointSolutions(
    cols::Vector{Vector{Float64}},
    nvars::Int;
    branch_ids::Vector{Int}=Int[],
    orbit_sizes::Vector{Int}=Int[],
)
    k = length(cols)
    mat = Matrix{Float64}(undef, nvars, k)
    @inbounds for j in 1:k
        c = cols[j]
        for i in 1:nvars
            mat[i, j] = c[i]
        end
    end
    return PhysicalPointSolutions(mat, branch_ids, orbit_sizes)
end

Base.size(ps::PhysicalPointSolutions) = (size(ps.data, 2),)
Base.IndexStyle(::Type{PhysicalPointSolutions}) = IndexLinear()
@inline function Base.getindex(ps::PhysicalPointSolutions, i::Int)::ColumnView
    return @view ps.data[:, i]
end

solution_type(::Type{<:AbstractArray{PhysicalPointSolutions}}) = Float64

@inline function branch_slot(ps::PhysicalPointSolutions, branch::Int)::Int
    if isempty(ps.branch_ids)
        return (1 <= branch <= size(ps.data, 2)) ? branch : 0
    end
    idx = searchsortedfirst(ps.branch_ids, branch)
    if idx <= length(ps.branch_ids) && @inbounds(ps.branch_ids[idx]) == branch
        return idx
    end
    return 0
end

@inline function branch_slot(v::AbstractVector, branch::Int)::Int
    return (1 <= branch <= length(v)) ? branch : 0
end

@inline function branch_id_at_slot(ps::PhysicalPointSolutions, slot::Int)::Int
    return isempty(ps.branch_ids) ? slot : @inbounds(ps.branch_ids[slot])
end

@inline function max_branch_id(ps::PhysicalPointSolutions)::Int
    isempty(ps.branch_ids) && return size(ps.data, 2)
    return @inbounds ps.branch_ids[end]
end

function empty_solutions(::PhysicalOnly, parameter_values, nvars::Int)
    return [PhysicalPointSolutions(nvars) for _ in CartesianIndices(parameter_values)]
end
function empty_solutions(::AllSolutions, parameter_values, ::Int)
    return [Vector{ComplexF64}[] for _ in CartesianIndices(parameter_values)]
end

check_all_solutions_budget(::PhysicalOnly, ::Int, ::Int, ::Int) = nothing
function check_all_solutions_budget(
    storage::AllSolutions, n_pts::Int, n_sols::Int, nvars::Int
)
    est_bytes = Int64(n_pts) * Int64(n_sols) * Int64(nvars) * 16
    if est_bytes > storage.max_bytes
        throw(
            ArgumentError(
                "AllSolutions storage would allocate ~$(round(est_bytes / 1e9; digits=2)) GB " *
                "(exceeds max_bytes=$(storage.max_bytes)). Pass `storage=PhysicalOnly()` " *
                "to `WarmUp` or raise `AllSolutions(; max_bytes=...)`.",
            ),
        )
    end
    return nothing
end
