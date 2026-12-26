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

_check_warmup_method(::HC.AbstractStartSystemAlgorithm) = nothing
@noinline function _check_warmup_method(x)
    return throw(
        ArgumentError(
            "Unsupported warm-up fiber solver of type $(typeof(x)); " *
            "expected `TotalDegree` or `Polyhedral`.",
        ),
    )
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
