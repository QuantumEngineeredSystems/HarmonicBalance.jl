module HarmonicBalance

using DocStringExtensions: TYPEDSIGNATURES, SIGNATURES

using OrderedCollections: OrderedDict, OrderedSet

using QuestBase:
    DifferentialEquation,
    HarmonicEquation,
    HarmonicVariable,
    create_harmonic_variable,
    CosineQuadrature,
    SineQuadrature,
    ZeroHarmonic,
    RealPart,
    ImaginaryPart,
    HarmonicKind,
    declare_variable,
    imaginary_partner,
    var_name,
    get_independent_variables,
    get_equations,
    add_harmonic!,
    remove_brackets,
    is_rearranged,
    is_rearranged_standard,
    QuestBase,
    d,
    rearrange!,
    substitute_all,
    is_harmonic,
    rearrange_standard,
    rearrange_standard!,
    fourier_series,
    FourierComponent,
    drop_powers

using Symbolics:
    Symbolics,
    Num,
    Equation,
    @variables,
    expand_derivatives,
    get_variables,
    Differential,
    lower_varname

using SymbolicUtils: SymbolicUtils, BasicSymbolic, SymReal, add_worker, mul_worker, unwrap

# src code
include("DifferentialEquation.jl")
include("Jacobian.jl")
include("HarmonicEquation.jl")
include("lie/monomials.jl")
include("lie/reconstruction.jl")
include("lie/spectrum.jl")
include("lie/averaging.jl")
include("krylov-bogoliubov.jl")

# Precompilation setup
using PrecompileTools: @compile_workload
include("precompilation.jl")

# symbolics equations
export @variables
export d
export DifferentialEquation
export HarmonicEquation

export rearrange_standard
export rearrange_standard!
export first_order_transform!
export is_rearranged_standard
export get_equations

export get_harmonic_equations
export get_krylov_equations
export add_harmonic!

export get_independent_variables
export get_variables

public add_jacobian!,
    get_Jacobian,
    harmonic_ansatz,
    slow_flow,
    slow_flow!,
    slow_flow_ansatz,
    fourier_transform,
    fourier_transform!,
    lie_transform,
    lie_transform_average

end # module
