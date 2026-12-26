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
    SineQuadrature,
    ZeroHarmonic,
    RealPart,
    ImaginaryPart,
    imaginary_partner,
    LimitCycleFrequency,
    source,
    source_type

# default global settings
IM_TOL::Float64 = 1e-6
function set_imaginary_tolerance(x::Float64)
    global IM_TOL = x
    return x
end

using DocStringExtensions: TYPEDSIGNATURES, TYPEDEF, TYPEDFIELDS
using OrderedCollections: OrderedDict
using PrecompileTools: @compile_workload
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
using BijectiveHilbert: BijectiveHilbert, Simple2D, encode_hilbert
using HomotopyContinuation: HomotopyContinuation
using StraightLinePrograms: StraightLinePrograms
using Symbolics: Symbolics, wrap, Num, get_variables
using SymbolicUtils: SymbolicUtils, unwrap

const HC = HomotopyContinuation
import FunctionWrappers: FunctionWrapper

include("extension_functions.jl")

include("slp_eval.jl")

include("HC_wrapper.jl")
using .HC_wrapper

include("types.jl")
include("utils.jl")
include("Problem.jl")
include("Jacobian.jl")
include("Result.jl")
include("methods.jl")

include("solve_homotopy.jl")
include("sorting.jl")
include("classification.jl")
include("certify.jl")
include("transform_solutions.jl")

include("LinearResponse/LinearResponse.jl")
using .LinearResponse

include("LimitCycles/LimitCycles.jl")
using .LimitCycles

# Equation
export DifferentialEquation # for Meanfield equations
export HarmonicEquation # for Meanfield equations

# methods
export WarmUp
export TotalDegree
export Polyhedral
export Monodromy
export CoordinateMode, AUTO_COORDINATES, WIRTINGER_COORDINATES, QUADRATURE_COORDINATES

# handle solutions
export get_steady_states
export classify_solutions!
export certify_solutions!
export get_class
export filter_result!
export get_single_solution
export get_solutions
export get_branches
export transform_solutions
export IM_TOL
export set_imaginary_tolerance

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

# Error hint for extensions stubs
function __init__()
    Base.Experimental.register_error_hint(
        _error_hinter("OrdinaryDiffEq", :TimeEvolution, follow_branch), MethodError
    )
    Base.Experimental.register_error_hint(
        _error_hinter("OrdinaryDiffEq", :TimeEvolution, plot_1D_solutions_branch),
        MethodError,
    )
    Base.Experimental.register_error_hint(
        _error_hinter("SteadyStateDiffEq", :SteadyStateDiffEqExt, steady_state_sweep),
        MethodError,
    )
    for func in [plot_spaghetti, plot_eigenvalues, plot_phase_diagram, plot_linear_response]
        Base.Experimental.register_error_hint(
            _error_hinter("Plots", :PlotsExt, func), MethodError
        )
    end
    return nothing
end

include("precompile.jl")

end
