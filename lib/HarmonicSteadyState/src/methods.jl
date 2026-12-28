"""
    SteadyStateMethod

Abstract type for steady state sweep methods.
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
const DEFAULT_IM_TOL = 1e-6

"""
    AbstractCoordinates

Abstract supertype for coordinate formulations used internally by `Polyhedral` solves.
Concrete strategies: [`AutoCoordinates`](@ref), [`WirtingerCoordinates`](@ref), and
[`QuadratureCoordinates`](@ref).
"""
abstract type AbstractCoordinates end

"""
    AutoCoordinates()

Transform `(u, v)` and `(Re, Im)` harmonic pairs into Wirtinger `(z, w)` coordinates when
doing so does not increase total monomial count, otherwise keep canonical coordinates.
"""
struct AutoCoordinates <: AbstractCoordinates end

"""
    WirtingerCoordinates()

Always transform paired `(u, v)` and `(Re, Im)` harmonic variables into Wirtinger `(z, w)`
coordinates for `Polyhedral` solves.
"""
struct WirtingerCoordinates <: AbstractCoordinates end

"""
    QuadratureCoordinates()

Always keep canonical `(u, v)` / `(Re, Im)` coordinates for `Polyhedral` solves.
"""
struct QuadratureCoordinates <: AbstractCoordinates end

struct WirtingerTransform
    pairs::Vector{Tuple{Int,Int}}
end

"""
    AbstractJacobianMethod

Abstract supertype for Jacobian evaluation strategies passed to
[`HomotopyContinuationProblem`](@ref). Concrete strategies: [`ImplicitJacobian`](@ref) and
[`ADJacobian`](@ref).
"""
abstract type AbstractJacobianMethod end

"""
    ImplicitJacobian()

Default Jacobian strategy: evaluate the implicit mass-matrix Jacobian `-J1(u) \\ J0(u)` via
a zero-LLVM-compile `StraightLinePrograms` evaluator.
"""
struct ImplicitJacobian <: AbstractJacobianMethod end

"""
    ADJacobian(backend)

Differentiate the harmonic equations numerically using an `ADTypes` backend such as
`AutoForwardDiff()` (load the corresponding differentiation package first).
"""
struct ADJacobian{B} <: AbstractJacobianMethod
    backend::B
end

"""
    AbstractSorting

Abstract supertype for branch-sorting strategies used by [`sort_solutions`](@ref),
[`sort_solutions!`](@ref), and [`get_steady_states`](@ref). Concrete strategies:
[`NearestSorting`](@ref), [`HilbertSorting`](@ref), and [`NoSorting`](@ref).
"""
abstract type AbstractSorting end

"""
    NearestSorting()

Match neighboring solutions across the parameter sweep by smallest Euclidean distance.
"""
struct NearestSorting <: AbstractSorting end

"""
    HilbertSorting()

Sort 2D parameter sweeps along a space-filling Hilbert curve (for 1D sweeps, equivalent to
[`NearestSorting`](@ref)).
"""
struct HilbertSorting <: AbstractSorting end

"""
    NoSorting()

Skip branch sorting and return raw solution order.
"""
struct NoSorting <: AbstractSorting end

"""
    AbstractClassification

Abstract supertype for solution-classification strategies used by
[`classify_solutions!`](@ref) and [`get_steady_states`](@ref). Concrete strategies:
[`DefaultClassification`](@ref) and [`NoClassification`](@ref).
"""
abstract type AbstractClassification end

"""
    DefaultClassification(; im_tol=1e-6)

Classify solutions into `"physical"`, `"stable"`, `"Hopf"`, and binary stability labels,
treating numbers with `abs(imag(x)) < im_tol` as real.
"""
struct DefaultClassification <: AbstractClassification
    im_tol::Float64
end
function DefaultClassification(; im_tol::Real=DEFAULT_IM_TOL)
    return DefaultClassification(Float64(im_tol))
end

"""
    NoClassification()

Skip automatic solution classification.
"""
struct NoClassification <: AbstractClassification end

"""
    AbstractCertifier

Abstract supertype for rigorous certification strategies passed to
[`certify_solutions!`](@ref). Concrete strategies: [`RadiiPolynomial`](@ref) and
[`AlgebraicKrawczyk`](@ref).
"""
abstract type AbstractCertifier end

"""
    AlgebraicKrawczyk(; im_tol=NaN, verify_complex=false,
                        executor=HomotopyContinuation.ThreadedExecutor())

Zero-Arblib outward-rounded Float64 Krawczyk certifier for algebraic steady-state roots
discovered by any solver ([`WarmUp`](@ref), [`Pointwise`](@ref), [`Monodromy`](@ref)).

Pass to [`certify_solutions!`](@ref) (`certify_solutions!(res, AlgebraicKrawczyk())`) to
rigorously prove existence, local uniqueness, reality, and pairwise disjointness via
sound `(I, U)` uniqueness boxes. Stores boolean flags in `res.classes["algebraically_verified"]`
and returns `L_inf` enclosure radii (`Inf` if uncertified, `NaN` if skipped). When `im_tol`
is `NaN`, inherits `res.im_tol`.
"""
struct AlgebraicKrawczyk{E<:HC.AbstractExecutor} <: AbstractCertifier
    im_tol::Float64
    verify_complex::Bool
    executor::E
end
function AlgebraicKrawczyk(;
    im_tol::Real=NaN, verify_complex::Bool=false, executor::E=HC.ThreadedExecutor()
) where {E<:HC.AbstractExecutor}
    return AlgebraicKrawczyk{E}(Float64(im_tol), verify_complex, executor)
end

"""
    RadiiPolynomial(; max_harmonic=0, refine=true, im_tol=NaN)

Certify physical steady states against the underlying ODE using damped Fourier-Newton
refinement followed by the Fourier-space ``\\ell^1`` radii-polynomial (Urabe /
Newton-Kantorovich) theorem.

- `max_harmonic`: finite Fourier cutoff (`0` selects an adaptive cutoff based on the ansatz).
- `refine`: refine each candidate via Fourier-Newton before certifying and deduplicate
  multiple HB roots converging to the same periodic orbit.
- `im_tol`: imaginary-part tolerance for physicality (`NaN` inherits `res.im_tol`).
"""
struct RadiiPolynomial <: AbstractCertifier
    max_harmonic::Int
    refine::Bool
    im_tol::Float64
    function RadiiPolynomial(max_harmonic::Int, refine::Bool, im_tol::Real)
        max_harmonic >= 0 ||
            throw(ArgumentError("`max_harmonic` must be >= 0 (`0` for adaptive cutoff)."))
        return new(max_harmonic, refine, Float64(im_tol))
    end
end
function RadiiPolynomial(; max_harmonic::Int=0, refine::Bool=true, im_tol::Real=NaN)
    return RadiiPolynomial(max_harmonic, refine, im_tol)
end

normalize_group_actions(::Tuple{}) = ()
normalize_group_actions(actions::Tuple) = actions
normalize_group_actions(action) = (action,)

"""
    Monodromy(; group_actions=(), equivalence_classes=true,
                target_solutions_count=typemax(Int), max_loops_no_progress=...,
                parameter_sampler=HC.weighted_normal,
                monodromy_options=HC.MonodromyOptions(),
                tracker_options=HC.TrackerOptions(),
                duplicate_check=HC.HeuristicDuplicates())
    Monodromy(start_solutions, start_parameters; ...)

Heuristic start-system solver using `HomotopyContinuation.jl` v3 parameter monodromy loops.
Pass inside [`WarmUp`](@ref) as `WarmUp(Monodromy(...))`.

Because monodromy explores solutions via closed loops in parameter space, it is not
guaranteed complete on reducible varieties (for example, an undriven KPO `x = 0` component
or invariant subspaces). When `equivalence_classes=true` with non-empty `group_actions`,
`target_solutions_count` counts equivalence classes modulo `group_actions`, not expanded
solutions.

# Fields
$(TYPEDFIELDS)
"""
struct Monodromy{GA<:Tuple,PS,DC}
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

function build_monodromy(
    start_solutions::Vector{Vector{ComplexF64}},
    start_parameters::Vector{ComplexF64},
    group_actions,
    equivalence_classes::Bool,
    target_solutions_count::Int,
    max_loops_no_progress::Int,
    parameter_sampler::PS,
    monodromy_options::HC.MonodromyOptions,
    tracker_options::HC.TrackerOptions,
    duplicate_check::DC,
) where {PS,DC}
    ga = normalize_group_actions(group_actions)
    target_solutions_count >= 1 ||
        throw(ArgumentError("`target_solutions_count` must be >= 1."))
    max_loops_no_progress >= 0 ||
        throw(ArgumentError("`max_loops_no_progress` must be >= 0."))
    return Monodromy{typeof(ga),PS,DC}(
        start_solutions,
        start_parameters,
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

function Monodromy(;
    group_actions=(),
    equivalence_classes::Bool=true,
    target_solutions_count::Int=typemax(Int),
    max_loops_no_progress::Int=(
        target_solutions_count == typemax(Int) ? 100 : typemax(Int)
    ),
    parameter_sampler=HC.weighted_normal,
    monodromy_options::HC.MonodromyOptions=HC.MonodromyOptions(),
    tracker_options::HC.TrackerOptions=HC.TrackerOptions(),
    duplicate_check=HC.HeuristicDuplicates(),
)
    return build_monodromy(
        Vector{ComplexF64}[],
        ComplexF64[],
        group_actions,
        equivalence_classes,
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
    parameter_sampler=HC.weighted_normal,
    monodromy_options::HC.MonodromyOptions=HC.MonodromyOptions(),
    tracker_options::HC.TrackerOptions=HC.TrackerOptions(),
    duplicate_check=HC.HeuristicDuplicates(),
)
    isempty(start_solutions) &&
        throw(ArgumentError("`start_solutions` must be non-empty when supplied."))
    isempty(start_parameters) &&
        throw(ArgumentError("`start_parameters` must be non-empty when supplied."))
    return build_monodromy(
        Vector{ComplexF64}[ComplexF64.(s) for s in start_solutions],
        ComplexF64[ComplexF64(p) for p in start_parameters],
        group_actions,
        equivalence_classes,
        target_solutions_count,
        max_loops_no_progress,
        parameter_sampler,
        monodromy_options,
        tracker_options,
        duplicate_check,
    )
end

"""
    AutoStart(; max_paths = 20_000_000, max_block_size = 5)

Structure-aware start-system strategy for [`WarmUp`](@ref). Automatically inspects the
polynomial system in partial Wirtinger coordinates and selects the sharpest proven-complete
start homotopy:

1. Exact sweep-invariant `S_N` and `S_c x S_{N-c}` twin-clique cluster collapse (with
   exact damping guard; stores one canonical representative per permutation orbit in
   `PhysicalOnly()` with multiplicities in `orbit_sizes`).
2. Atom-contracted Dulmage-Mendelsohn / Tarjan SCC DAG decomposition (with exact real
   pruning across chiral/cascaded DAGs when storing physical solutions over real sweeps).
3. Fill-safe interface-checked Linear Schur pre-elimination of linear bath/cavity modes.
4. Lazy `HomotopyContinuation.ProductStart` (`CartesianProductStarts`) for generalized
   odd-degree balanced oscillators (`5^N` KPO, `9^N` quintic), pure non-resonant cross-Kerr
   (`3^(N*M)`), unconditional tree-cut DP Boundary-Pump on sparse unpumped Duffing
   chains/trees, and exact `Z_2` half-range / `C_N` cyclic-necklace reductions (expanded
   back to full physical solutions).
5. Wirtinger `Polyhedral` with an `O(nnz)` coordinate-zero `only_torus` screen for general
   nonlinear, multi-harmonic, limit-cycle, and `QuantumCumulants` systems.

# Fields
$(TYPEDFIELDS)
"""
struct AutoStart
    """Maximum homotopy path budget before declining with an `INCOMPLETE` certificate."""
    max_paths::Int
    """Maximum oscillator block size for Tree-Cut DP Boundary-Pump."""
    max_block_size::Int
end

function AutoStart(; max_paths::Int=20_000_000, max_block_size::Int=5)
    max_paths >= 1 || throw(ArgumentError("`max_paths` must be >= 1."))
    max_block_size >= 1 || throw(ArgumentError("`max_block_size` must be >= 1."))
    return AutoStart(max_paths, max_block_size)
end

validate_start_method(::HC.AbstractStartSystemAlgorithm) = nothing
validate_start_method(::Monodromy) = nothing
validate_start_method(::AutoStart) = nothing
@noinline function validate_start_method(x)
    return throw(
        ArgumentError(
            "Unsupported start-system solver of type $(typeof(x)); " *
            "expected `AutoStart`, `TotalDegree`, `Polyhedral`, or `Monodromy`.",
        ),
    )
end

validate_start_parameters(::Any, ::Vector{ComplexF64}) = nothing
function validate_start_parameters(m::Monodromy, p::Vector{ComplexF64})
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
    WarmUp(start_method=AutoStart();
           start_parameters=ComplexF64[],
           check_zero=true,
           coordinates=AutoCoordinates(),
           executor=HomotopyContinuation.ThreadedExecutor(),
           seed=DEFAULT_SEED,
           show_progress=true,
           compile=HomotopyContinuation.CompileMode.INTERPRETED,
           verbose=false,
           tracker_options=HomotopyContinuation.TrackerOptions(),
           endgame_options=HomotopyContinuation.EndgameOptions(),
           storage=AllSolutions())

Universal smart homotopy sweep solver. Solves one generic start system using `start_method`
([`AutoStart()`](@ref), `Polyhedral()`, `TotalDegree()`, or `Monodromy(...)`), then tracks
all target sweep points via `HomotopyContinuation.ParameterSweep` (or streaming
`foreach_path_view` when `storage=PhysicalOnly()`).

Without explicit `start_parameters`, each non-zero parameter is drawn as a random complex
number scaled to the largest magnitude it takes across the sweep, while parameters that are
identically zero across the sweep stay at zero.

# Fields
$(TYPEDFIELDS)
"""
struct WarmUp{M,C<:AbstractCoordinates,E<:HC.AbstractExecutor,S<:AbstractStoragePolicy} <:
       HomotopyContinuationMethod
    """Start-system solver used for the warm-up solve."""
    start_method::M
    """Optional start parameters for the warm-up solve."""
    start_parameters::Vector{ComplexF64}
    """Check whether the origin is an isolated root at each sweep point."""
    check_zero::Bool
    """Coordinate formulation consulted by `Polyhedral` and `AutoStart` solves."""
    coordinates::C
    """Execution settings (`executor`, `seed`, `show_progress`) for HomotopyContinuation."""
    run::HC.RunSettings{E}
    """Compilation mode for HomotopyContinuation system evaluation."""
    compile::HC.CompileMode.T
    """Emit informational progress messages during the solve pipeline."""
    verbose::Bool
    """Tracker options for the parameter sweep."""
    tracker_options::HC.TrackerOptions
    """Endgame options for the parameter sweep."""
    endgame_options::HC.EndgameOptions
    """Solution storage policy (`AllSolutions()` or `PhysicalOnly()`)."""
    storage::S

    function WarmUp(
        start_method::M;
        start_parameters::AbstractVector{<:Number}=ComplexF64[],
        check_zero::Bool=true,
        coordinates::C=AutoCoordinates(),
        executor::E=HC.ThreadedExecutor(),
        seed::Integer=DEFAULT_SEED,
        show_progress::Bool=true,
        compile::HC.CompileMode.T=HC.CompileMode.INTERPRETED,
        verbose::Bool=false,
        tracker_options::HC.TrackerOptions=HC.TrackerOptions(),
        endgame_options::HC.EndgameOptions=HC.EndgameOptions(),
        storage::S=AllSolutions(),
    ) where {M,C<:AbstractCoordinates,E<:HC.AbstractExecutor,S<:AbstractStoragePolicy}
        validate_start_method(start_method)
        params = ComplexF64[ComplexF64(x) for x in start_parameters]
        validate_start_parameters(start_method, params)
        run = HC.RunSettings(; executor, seed, show_progress)
        return new{M,C,E,S}(
            start_method,
            params,
            check_zero,
            coordinates,
            run,
            compile,
            verbose,
            tracker_options,
            endgame_options,
            storage,
        )
    end
end

WarmUp(; start_method=AutoStart(), kwargs...) = WarmUp(start_method; kwargs...)

"""
    ContractiveReduction(; max_active = 4, max_boxes = 200_000, tol = 1e-10,
                           radius = Inf, bounds = Pair{Num,Tuple{Float64,Float64}}[],
                           executor = HomotopyContinuation.ThreadedExecutor(),
                           seed = DEFAULT_SEED, show_progress = true, verbose = false)

Graph-agnostic, computer-assisted proof (CAP) steady-state solver for large real nonlinear
oscillator networks (`N = 20..1000`) and general polynomial/smooth steady-state systems.
Partitions variables into a small active set `A` (`|A| <= max_active`) and a contractive
passive bath `U` certified via outward-rounded weighted rotated LMI (Sinkhorn + Lanczos +
Rump Cholesky), eliminates `U` via the exact nonlinear Schur complement, and proves every
real steady state in `A` using outward-rounded Krawczyk branch-and-bound.

- With finite `radius` or explicit `bounds` (any iterable of `var => (lo, hi)` pairs, such
  as a `Dict`, `OrderedDict`, or `Vector{Pair}`), certifies completeness over the requested
  finite box and reports `CompletenessLevel.CERTIFIED_BOX` (`is_box_complete(res) == true`)
  for any polynomial/smooth system (including multi-harmonic, cross-Kerr, or optomechanics).
- Without user bounds (`radius = Inf`) on Tier A monotone-cone networks, derives a
  rigorous global a priori box and reports `CompletenessLevel.CERTIFIED_CAP`
  (`is_complete(res) == true`).
- Compose with [`AdaptiveSweep`](@ref) (`AdaptiveSweep(ContractiveReduction(...))`) for
  continuous-slab-skipping continuation along 1D/2D sweeps.

# Fields
$(TYPEDFIELDS)
"""
struct ContractiveReduction{E<:HC.AbstractExecutor} <: SteadyStateMethod
    """Maximum number of active variable blocks (`2 * max_active`-D Krawczyk ceiling; 0 for pure LMI)."""
    max_active::Int
    """Maximum Krawczyk branch-and-bound boxes before returning `INCOMPLETE`."""
    max_boxes::Int
    """Tolerance for Newton polishing and Krawczyk box separation."""
    tol::Float64
    """Finite uniform domain `[-radius, radius]^n` when finite (`Inf` triggers global box certification)."""
    radius::Float64
    """Optional per-variable physical bounds (`var => (lo, hi)`); emits `CompletenessLevel.CERTIFIED_BOX`."""
    bounds::Vector{Pair{Num,Tuple{Float64,Float64}}}
    """Execution settings (`executor`, `seed`, `show_progress`)."""
    run::HC.RunSettings{E}
    """Emit informational progress messages during the solve pipeline."""
    verbose::Bool

    function ContractiveReduction(;
        max_active::Int=4,
        max_boxes::Int=200_000,
        tol::Real=1e-10,
        radius::Real=Inf,
        bounds=Pair{Num,Tuple{Float64,Float64}}[],
        executor::E=HC.ThreadedExecutor(),
        seed::Integer=DEFAULT_SEED,
        show_progress::Bool=true,
        verbose::Bool=false,
    ) where {E<:HC.AbstractExecutor}
        max_active >= 0 || throw(ArgumentError("`max_active` must be >= 0."))
        max_boxes >= 1 || throw(ArgumentError("`max_boxes` must be >= 1."))
        tol > 0 || throw(ArgumentError("`tol` must be positive."))
        rad_f = Float64(radius)
        (isnan(rad_f) || rad_f > 0) ||
            throw(ArgumentError("`radius` must be positive or `Inf`."))
        parsed_bounds = Pair{Num,Tuple{Float64,Float64}}[]
        for pair in bounds
            k, v = pair
            lo, hi = Float64(v[1]), Float64(v[2])
            (isfinite(lo) && isfinite(hi) && lo <= hi) ||
                throw(ArgumentError("Invalid bound ($lo, $hi) for variable $k."))
            push!(parsed_bounds, Num(k) => (lo, hi))
        end
        run = HC.RunSettings(; executor, seed, show_progress)
        return new{E}(
            max_active, max_boxes, Float64(tol), rad_f, parsed_bounds, run, verbose
        )
    end
end

"""
    AdaptiveSweep(method=WarmUp(AutoStart()); param_tol=1e-3, check_stability=false)

Adaptive 1D binary-tree / 2D quadtree slab-skipping continuation wrapper around any
[`SteadyStateMethod`](@ref). Evaluates `method` at coarse anchor points, certifies smooth
parameter slabs with 1st-order Mean-Value Parametric Krawczyk, fills interior grid points
via linear prediction plus 2-step Newton, and bisects only around bifurcation loci down to
`param_tol`.

# Fields
$(TYPEDFIELDS)
"""
struct AdaptiveSweep{M<:SteadyStateMethod} <: SteadyStateMethod
    """Anchor and bifurcation-leaf solver (e.g. `WarmUp(AutoStart())` or `ContractiveReduction()`)."""
    method::M
    """Minimum relative/absolute parameter slab width before falling back at bifurcation brackets."""
    param_tol::Float64
    """Also bisect slabs where outward-rounded interval Lyapunov cannot rule out a Hopf crossing."""
    check_stability::Bool

    function AdaptiveSweep(
        method::M=WarmUp(AutoStart()); param_tol::Real=1e-3, check_stability::Bool=false
    ) where {M<:SteadyStateMethod}
        param_tol > 0 || throw(ArgumentError("`param_tol` must be positive."))
        return new{M}(method, Float64(param_tol), check_stability)
    end
end

"""
    Pointwise(start_method=TotalDegree();
              coordinates=AutoCoordinates(),
              executor=HomotopyContinuation.ThreadedExecutor(),
              seed=DEFAULT_SEED,
              show_progress=true,
              compile=HomotopyContinuation.CompileMode.INTERPRETED,
              verbose=false)

Solve each parameter grid point independently using `start_method` (`TotalDegree()` or
`Polyhedral()`).

# Fields
$(TYPEDFIELDS)
"""
struct Pointwise{
    M<:HC.AbstractStartSystemAlgorithm,C<:AbstractCoordinates,E<:HC.AbstractExecutor
} <: HomotopyContinuationMethod
    """Start-system algorithm used at every parameter point."""
    start_method::M
    """Coordinate formulation consulted by `Polyhedral` solves."""
    coordinates::C
    """Execution settings (`executor`, `seed`, `show_progress`) for HomotopyContinuation."""
    run::HC.RunSettings{E}
    """Compilation mode for HomotopyContinuation system evaluation."""
    compile::HC.CompileMode.T
    """Emit informational progress messages during the solve pipeline."""
    verbose::Bool

    function Pointwise(
        start_method::M=TotalDegree();
        coordinates::C=AutoCoordinates(),
        executor::E=HC.ThreadedExecutor(),
        seed::Integer=DEFAULT_SEED,
        show_progress::Bool=true,
        compile::HC.CompileMode.T=HC.CompileMode.INTERPRETED,
        verbose::Bool=false,
    ) where {
        M<:HC.AbstractStartSystemAlgorithm,C<:AbstractCoordinates,E<:HC.AbstractExecutor
    }
        run = HC.RunSettings(; executor, seed, show_progress)
        return new{M,C,E}(start_method, coordinates, run, compile, verbose)
    end
end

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

function compile_homotopy_system(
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
    println(io, "Start method:   ", m.start_method)
    println(io, "Coordinates:    ", m.coordinates)
    println(io, "Storage:        ", m.storage)
    return println(io, "Check zero:     ", m.check_zero)
end

function Base.show(io::IO, m::ContractiveReduction)
    println(io, "$(typeof(m)) method:")
    println(io, "Max active:     ", m.max_active)
    println(io, "Max boxes:      ", m.max_boxes)
    if isfinite(m.radius) || !isempty(m.bounds)
        println(io, "Domain:         bounded (CERTIFIED_BOX)")
    end
    return println(io, "Tolerance:      ", m.tol)
end

function Base.show(io::IO, m::AdaptiveSweep)
    println(io, "$(typeof(m)) method:")
    println(io, "Base method:    ", typeof(m.method))
    println(io, "Param tol:      ", m.param_tol)
    return println(io, "Check stability: ", m.check_stability)
end

function Base.show(io::IO, m::Pointwise)
    println(io, "$(typeof(m)) method:")
    println(io, "Start method:   ", m.start_method)
    return println(io, "Coordinates:    ", m.coordinates)
end

function Base.show(io::IO, m::Monodromy)
    println(io, "$(typeof(m)) start-system solver:")
    println(
        io,
        "Target count:   ",
        m.target_solutions_count == typemax(Int) ? "auto" : m.target_solutions_count,
    )
    println(io, "Max no-prog:    ", m.max_loops_no_progress)
    return println(io, "Group actions:  ", !isempty(m.group_actions))
end
