module HarmonicSteadyState

using QuestBase:
    QuestBase,
    DifferentialEquation,
    HarmonicEquation,
    var_name,
    declare_variables,
    declare_variable,
    substitute_all,
    get_independent_variables,
    d,
    remove_brackets,
    CosineQuadrature,
    ZeroHarmonic,
    RealPart,
    imaginary_partner,
    harmonic_partner,
    LimitCycleFrequency,
    get_Jacobian,
    NoSource,
    source,
    source_type

using DocStringExtensions: TYPEDSIGNATURES, TYPEDEF, TYPEDFIELDS
using OrderedCollections: OrderedDict
using PrecompileTools: @setup_workload, @compile_workload
using ProgressMeter: ProgressMeter, Progress
using LinearAlgebra:
    LinearAlgebra,
    BLAS,
    BlasInt,
    LAPACK,
    cond,
    eigen,
    eigvals!,
    ldiv!,
    lu!,
    mul!,
    opnorm,
    svdvals
using Random: Random # for setting seed

using DifferentiationInterface: DifferentiationInterface, Constant
using NearestNeighbors: KDTree, nn
using BijectiveHilbert: Simple2D, encode_hilbert
using HomotopyContinuation: HomotopyContinuation
using StraightLinePrograms: StraightLinePrograms
using CertifiedIntervals:
    IntervalF64,
    IComplexF64,
    round_up,
    round_down,
    mid,
    diam,
    rad,
    mag,
    sqr,
    isinterior,
    isbounded,
    inf_norm_bound,
    RumpRealWorkspace,
    RumpComplexWorkspace,
    sqr_mul!,
    sqr_mul_rump!,
    SolutionRelation,
    KrawczykStatus,
    hull,
    box_overlaps,
    box_relation
using Symbolics: Symbolics, wrap, Num, get_variables
using SymbolicUtils: SymbolicUtils, unwrap

const HC = HomotopyContinuation
import FunctionWrappers: FunctionWrapper

include("extension_functions.jl")

include("slp_eval.jl")
include("types.jl")
include("storage.jl")
include("utils.jl")
include("methods.jl")
include("Problem.jl")
include("Jacobian.jl")
include("Result.jl")
include("spectrum.jl")

include("homotopy/wirtinger.jl")
include("homotopy/structure.jl")
include("homotopy/monodromy.jl")
include("homotopy/sweep.jl")
include("Certification/verifier.jl")
include("Certification/radii_polynomial.jl")
include("Certification/fourier_newton.jl")
include("Certification/api.jl")
include("Certification/algebraic_krawczyk.jl")
include("Certification/sweep_cert.jl")
include("homotopy/adaptive_sweep.jl")
include("contractive/model.jl")
include("contractive/lmi.jl")
include("contractive/solver.jl")
include("homotopy/solve.jl")
include("sorting.jl")
include("classification.jl")
include("transform_solutions.jl")

include("LinearResponse/LinearResponse.jl")
using .LinearResponse

include("LimitCycles/LimitCycles.jl")
using .LimitCycles

# Equation
export DifferentialEquation # for Meanfield equations
export HarmonicEquation # for Meanfield equations

# methods and strategies
export WarmUp
export Pointwise
export AutoStart
export ContractiveReduction
export AdaptiveSweep
export AllSolutions, PhysicalOnly
export TotalDegree
export Polyhedral
export Monodromy
export AutoCoordinates, WirtingerCoordinates, QuadratureCoordinates
export ImplicitJacobian, ADJacobian
export NearestSorting, HilbertSorting, NoSorting
export DefaultClassification, NoClassification
export RadiiPolynomial
export AlgebraicKrawczyk

# handle solutions
export get_steady_states
export is_complete
export is_box_complete
export classify_solutions!
export certify_solutions!
export certify_sweep!
export get_class
export filter_result!
export get_single_solution
export get_solutions
export get_branches
export transform_solutions

# Result
export swept_parameter, swept_parameters
export attractors
export phase_diagram

# Limit cycles
export get_cycle_variables, get_limit_cycles, add_pairs!

# LinearResponse
export eigenvalues, eigenmodes
public stability_spectrum, FirstOrderSpectrum, PolynomialSpectrum
export HarmonicFrame, LabFrame, Harmonic
public ResponseFrame
export get_susceptibility, get_noise_spectrum

# Public unexported core types and utilities
public SteadyStateMethod,
    HomotopyContinuationMethod,
    AbstractStoragePolicy,
    CompletenessLevel,
    CompletenessCertificate,
    SlabStatus,
    SweepCertificate,
    PhysicalPointSolutions,
    certificate,
    AbstractCoordinates,
    AbstractJacobianMethod,
    AbstractSorting,
    AbstractClassification,
    AbstractCertifier,
    SteadyStateProblem,
    HomotopyContinuationProblem,
    Result,
    CompiledImplicitJacobian,
    CompiledDirectJacobian,
    CompiledMatrix,
    to_lab_frame,
    sort_solutions,
    sort_solutions!,
    newton

# plotting
export plot_linear_response
export plot_phase_diagram
export plot_eigenvalues
export plot_spaghetti

# extension functions
export AdiabaticSweep
export steady_state_sweep
export plot_1D_solutions_branch
export follow_branch

const EXTENSION_ERROR_HINTS = ExtensionErrorHint[
    ExtensionErrorHint(
        "OrdinaryDiffEqTsit5.jl",
        "using OrdinaryDiffEqTsit5",
        "package",
        :TimeEvolution,
        :follow_branch,
    ),
    ExtensionErrorHint(
        "SteadyStateDiffEq.jl",
        "using SteadyStateDiffEq",
        "package",
        :SteadyStateDiffEqExt,
        :steady_state_sweep,
    ),
    ExtensionErrorHint(
        "Plots.jl and Latexify.jl",
        "using Plots, Latexify",
        "packages",
        :PlotsExt,
        :plot_spaghetti,
    ),
    ExtensionErrorHint(
        "Plots.jl and Latexify.jl",
        "using Plots, Latexify",
        "packages",
        :PlotsExt,
        :plot_eigenvalues,
    ),
    ExtensionErrorHint(
        "Plots.jl and Latexify.jl",
        "using Plots, Latexify",
        "packages",
        :PlotsExt,
        :plot_phase_diagram,
    ),
    ExtensionErrorHint(
        "Plots.jl and Latexify.jl",
        "using Plots, Latexify",
        "packages",
        :PlotsExt,
        :plot_linear_response,
    ),
    ExtensionErrorHint(
        "Plots.jl and Latexify.jl",
        "using Plots, Latexify",
        "packages",
        :PlotsExt,
        :plot_1D_solutions_branch,
    ),
]

# Error hint for extensions stubs
function __init__()
    for hint in EXTENSION_ERROR_HINTS
        Base.Experimental.register_error_hint(hint, MethodError)
    end
    return nothing
end

include("precompile.jl")

end
