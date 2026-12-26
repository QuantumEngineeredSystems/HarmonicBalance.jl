"""
    SteadyStateMethod

Abstract type for steady state methods.
"""
abstract type SteadyStateMethod end

"""
    HomotopyContinuationMethod

Abstract type for steady state sweep methods using HomotopyContinuation.jl.
"""
abstract type HomotopyContinuationMethod <: SteadyStateMethod end

const TotalDegree = HC.TotalDegree
const Polyhedral = HC.Polyhedral
const DEFAULT_SEED = UInt32(0xd8e5d8df)

"""
    CoordinateMode

Coordinate formulation used internally by `Polyhedral` fiber solves:
- `AUTO_COORDINATES`: transform `(u, v)` and `(Re, Im)` harmonic pairs into Wirtinger
  `(z, w)` coordinates when doing so does not increase total monomial count, otherwise keep
  canonical `(u, v)` / `(Re, Im)` coordinates.
- `WIRTINGER_COORDINATES`: always transform paired harmonic variables into `(z, w)`.
- `QUADRATURE_COORDINATES`: always keep canonical `(u, v)` / `(Re, Im)` coordinates.
"""
@enum CoordinateMode::UInt8 begin
    AUTO_COORDINATES
    WIRTINGER_COORDINATES
    QUADRATURE_COORDINATES
end

struct WirtingerTransform
    pairs::Vector{Tuple{Int,Int}}
end

const _SteadyStateSolver = Union{SteadyStateMethod,HC.AbstractStartSystemAlgorithm}

_normalize_actions(::Tuple{}) = ()
_normalize_actions(actions::Tuple) = actions
_normalize_actions(action) = (action,)

"""
    Monodromy(; group_actions=(), equivalence_classes=true,
                target_solutions_count=typemax(Int), max_loops_no_progress=...,
                parameter_sampler=HC.weighted_normal,
                monodromy_options=HC.MonodromyOptions(),
                tracker_options=HC.TrackerOptions(),
                duplicate_check=HC.HeuristicDuplicates())
    Monodromy(start_solutions, start_parameters; ...)

Heuristic fiber solver using `HomotopyContinuation.jl` v3 parameter monodromy loops. Can be
passed standalone to [`get_steady_states`](@ref) (which forwards to `WarmUp(method)`) or as
the `warm_up_method` of [`WarmUp`](@ref).

Because monodromy explores the fiber via closed loops in parameter space, it is not
guaranteed complete on reducible varieties (for example, an undriven KPO `x = 0` component
or invariant subspaces). When `equivalence_classes=true` with non-empty `group_actions`,
`target_solutions_count` counts equivalence classes modulo `group_actions`, not expanded
solutions.

# Fields
$(TYPEDFIELDS)
"""
struct Monodromy{GA<:Tuple,PS,DC} <: HomotopyContinuationMethod
    """Optional seed solutions at `start_parameters`."""
    start_solutions::Vector{Vector{ComplexF64}}
    """Optional base parameters for monodromy loops."""
    start_parameters::Vector{ComplexF64}
    """Symmetry group generators (normalized to a tuple of callables)."""
    group_actions::GA
    """When `group_actions` is non-empty, track one representative per equivalence class."""
    equivalence_classes::Bool
    """Known generic root (or class) count to stop early (`typemax(Int)` for auto)."""
    target_solutions_count::Int
    """Maximum loop generations without progress (`100` without target, `typemax(Int)` with target)."""
    max_loops_no_progress::Int
    """Parameter sampler `(rng, p) -> q` for monodromy loops."""
    parameter_sampler::PS
    """Options passed to `HomotopyContinuation.Monodromy`."""
    monodromy_options::HC.MonodromyOptions
    """Tracker options for monodromy path tracking."""
    tracker_options::HC.TrackerOptions
    """Duplicate-check strategy (`HC.HeuristicDuplicates()` by default)."""
    duplicate_check::DC
end

function Monodromy(;
    group_actions=(),
    equivalence_classes::Bool=true,
    target_solutions_count::Int=typemax(Int),
    max_loops_no_progress::Int=(
        target_solutions_count == typemax(Int) ? 100 : typemax(Int)
    ),
    parameter_sampler::PS=HC.weighted_normal,
    monodromy_options::HC.MonodromyOptions=HC.MonodromyOptions(),
    tracker_options::HC.TrackerOptions=HC.TrackerOptions(),
    duplicate_check::DC=HC.HeuristicDuplicates(),
) where {PS,DC}
    ga = _normalize_actions(group_actions)
    target_solutions_count >= 1 ||
        throw(ArgumentError("`target_solutions_count` must be >= 1."))
    max_loops_no_progress >= 0 ||
        throw(ArgumentError("`max_loops_no_progress` must be >= 0."))
    return Monodromy{typeof(ga),PS,DC}(
        Vector{ComplexF64}[],
        ComplexF64[],
        ga,
        equivalence_classes & !isempty(ga),
        target_solutions_count,
        max_loops_no_progress,
        parameter_sampler,
        monodromy_options,
        tracker_options,
        duplicate_check,
    )
end

function Monodromy(
    start_solutions::AbstractVector{<:AbstractVector{<:Number}},
    start_parameters::AbstractVector{<:Number};
    group_actions=(),
    equivalence_classes::Bool=true,
    target_solutions_count::Int=typemax(Int),
    max_loops_no_progress::Int=(
        target_solutions_count == typemax(Int) ? 100 : typemax(Int)
    ),
    parameter_sampler::PS=HC.weighted_normal,
    monodromy_options::HC.MonodromyOptions=HC.MonodromyOptions(),
    tracker_options::HC.TrackerOptions=HC.TrackerOptions(),
    duplicate_check::DC=HC.HeuristicDuplicates(),
) where {PS,DC}
    isempty(start_solutions) &&
        throw(ArgumentError("`start_solutions` must be non-empty when supplied."))
    isempty(start_parameters) &&
        throw(ArgumentError("`start_parameters` must be non-empty when supplied."))
    ga = _normalize_actions(group_actions)
    target_solutions_count >= 1 ||
        throw(ArgumentError("`target_solutions_count` must be >= 1."))
    max_loops_no_progress >= 0 ||
        throw(ArgumentError("`max_loops_no_progress` must be >= 0."))
    return Monodromy{typeof(ga),PS,DC}(
        Vector{ComplexF64}[ComplexF64.(s) for s in start_solutions],
        ComplexF64[ComplexF64(p) for p in start_parameters],
        ga,
        equivalence_classes & !isempty(ga),
        target_solutions_count,
        max_loops_no_progress,
        parameter_sampler,
        monodromy_options,
        tracker_options,
        duplicate_check,
    )
end

_check_warmup_method(::HC.AbstractStartSystemAlgorithm) = nothing
_check_warmup_method(::Monodromy) = nothing
@noinline function _check_warmup_method(x)
    return throw(
        ArgumentError(
            "Unsupported warm-up fiber solver of type $(typeof(x)); " *
            "expected `TotalDegree`, `Polyhedral`, or `Monodromy`.",
        ),
    )
end

_check_start_params(::Any, ::Vector{ComplexF64}) = nothing
function _check_start_params(m::Monodromy, p::Vector{ComplexF64})
    if !isempty(m.start_parameters) && !isempty(p)
        throw(
            ArgumentError(
                "Do not pass `start_parameters` to both `Monodromy(starts, p0)` and `WarmUp`.",
            ),
        )
    end
    return nothing
end

"""
    WarmUp(warm_up_method=Polyhedral(); start_parameters=ComplexF64[], check_zero=true,
           tracker_options=HC.TrackerOptions(), endgame_options=HC.EndgameOptions())
    WarmUp(; warm_up_method=Polyhedral(), ...)

Solve one generic fiber with `warm_up_method` (`Polyhedral()` or `TotalDegree()`), then
track all target sweep points via `HomotopyContinuation.ParameterSweep`.

Without explicit `start_parameters`, each non-zero parameter is drawn as a random complex
number scaled to the largest magnitude it takes across the sweep, while parameters that are
identically zero across the sweep stay at zero.

Execution settings (`executor`, `seed`, `compile`, `coordinates`, `show_progress`) are
passed directly to [`get_steady_states`](@ref) or [`get_limit_cycles`](@ref).

# Fields
$(TYPEDFIELDS)
"""
struct WarmUp{M} <: HomotopyContinuationMethod
    """Fiber solver used for the warmup system."""
    warm_up_method::M
    """Optional start parameters for the warmup fiber."""
    start_parameters::Vector{ComplexF64}
    """Check whether the origin is an isolated root at each sweep point."""
    check_zero::Bool
    """Tracker options for the parameter sweep."""
    tracker_options::HC.TrackerOptions
    """Endgame options for the parameter sweep."""
    endgame_options::HC.EndgameOptions

    function WarmUp(
        warm_up_method::M;
        start_parameters::AbstractVector{<:Number}=ComplexF64[],
        check_zero::Bool=true,
        tracker_options::HC.TrackerOptions=HC.TrackerOptions(),
        endgame_options::HC.EndgameOptions=HC.EndgameOptions(),
    ) where {M}
        _check_warmup_method(warm_up_method)
        params = ComplexF64[ComplexF64(x) for x in start_parameters]
        _check_start_params(warm_up_method, params)
        return new{M}(warm_up_method, params, check_zero, tracker_options, endgame_options)
    end
end

WarmUp(; warm_up_method=Polyhedral(), kwargs...) = WarmUp(warm_up_method; kwargs...)

"""
    tracker(method::WarmUp) -> HomotopyContinuation.TrackerOptions

Returns the tracker options for the parameter sweep of `method`.
"""
tracker(method::WarmUp) = method.tracker_options

"""
    endgame(method::WarmUp) -> HomotopyContinuation.EndgameOptions

Returns the endgame options for the parameter sweep of `method`.
"""
endgame(method::WarmUp) = method.endgame_options

function _compile_system(
    sys::HC.System, compile::HC.CompileMode.T, exec::HC.AbstractExecutor
)::HC.System
    if compile == HC.CompileMode.INTERPRETED || exec isa HC.GPUExecutor
        return sys
    end
    return HC.System(
        collect(HC.expressions(sys));
        variables=collect(HC.variables(sys)),
        parameters=collect(HC.parameters(sys)),
        compile=compile,
    )
end

function Base.show(io::IO, m::WarmUp)
    println(io, "$(typeof(m)) method:")
    println(io, "Warm-up method: ", m.warm_up_method)
    return println(io, "Check zero:     ", m.check_zero)
end

function Base.show(io::IO, m::Monodromy)
    println(io, "$(typeof(m)) method:")
    println(
        io,
        "Target count:   ",
        m.target_solutions_count == typemax(Int) ? "auto" : m.target_solutions_count,
    )
    println(io, "Max no-prog:    ", m.max_loops_no_progress)
    return println(io, "Group actions:  ", !isempty(m.group_actions))
end
