module LinearResponse

using DocStringExtensions: TYPEDSIGNATURES, TYPEDEF, TYPEDFIELDS

using Symbolics: Symbolics, Num
using LinearAlgebra: Eigen, ldiv!, lu!, mul!

using HarmonicSteadyState:
    HarmonicSteadyState,
    Result,
    get_variable_solutions,
    class_mask,
    swept_parameters,
    stability_spectrum,
    eigenmodes

using QuestBase:
    QuestBase,
    HarmonicVariable,
    remove_brackets,
    CosineQuadrature,
    SineQuadrature,
    ZeroHarmonic,
    RealPart,
    ImaginaryPart,
    LimitCycleFrequency

include("response.jl")
include("susceptibility.jl")

export eigenvalues,
    eigenmodes,
    ResponseFrame,
    HarmonicFrame,
    LabFrame,
    Harmonic,
    get_susceptibility,
    get_noise_spectrum

end
