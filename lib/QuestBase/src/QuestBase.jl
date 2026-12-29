module QuestBase

using DocStringExtensions: TYPEDSIGNATURES, TYPEDEF, TYPEDFIELDS, SIGNATURES
using OrderedCollections: OrderedCollections, OrderedDict, OrderedSet
using LinearAlgebra: LinearAlgebra
using Moshi.Match: @match
using PrecompileTools: @compile_workload

using SymbolicUtils:
    SymbolicUtils,
    AddMulVariant,
    BSImpl,
    BasicSymbolic,
    isadd,
    ismul,
    issym,
    unwrap_const,
    unwrap,
    vartype,
    add_worker,
    mul_worker,
    Const,
    isconst,
    iscall

using Symbolics:
    Symbolics,
    Num,
    wrap,
    get_variables,
    Equation,
    Differential,
    arguments,
    term,
    operation,
    expand_derivatives,
    is_derivative,
    lower_varname

include("utils.jl")
include("Symbolics/Symbolics_utils.jl")
include("Symbolics/expansion.jl")
include("Symbolics/pythagorean.jl")
include("Symbolics/fourier.jl")
include("Symbolics/harmonic_projection.jl")
include("Symbolics/drop_powers.jl")
include("Symbolics/sparse_poly.jl")
include("Symbolics/ring_conversion.jl")
include("Symbolics/linear_solve.jl")
include("DifferentialEquation.jl")
include("Variables.jl")
include("HarmonicVariable.jl")
include("HarmonicEquation.jl")
include("Jacobian.jl")
include("precompile.jl")

# Classical harmonic domain API
public DifferentialEquation,
    has_probe,
    HarmonicEquation,
    InferParameters,
    NoSource,
    HarmonicVariable,
    HarmonicKind,
    CosineQuadrature,
    SineQuadrature,
    ZeroHarmonic,
    RealPart,
    ImaginaryPart,
    LimitCycleFrequency,
    Unassigned,
    kind_label,
    is_in_phase,
    harmonic_partner,
    imaginary_partner,
    coordinate_transform,
    create_harmonic_variable,
    add_harmonic!,
    add_pairs!,
    first_order_transform!,
    get_Jacobian,
    add_jacobian!,
    lower_slow_derivatives,
    get_equations,
    get_independent_variables,
    natural_variables,
    natural_variable,
    parts,
    complex_variables,
    derivative_order,
    derivative_orders,
    rearrange,
    rearrange!,
    rearrange_standard,
    rearrange_standard!,
    is_rearranged,
    is_rearranged_standard,
    source,
    source_type,
    remove_brackets,
    declare_variable,
    declare_variables,
    var_name,
    d,
    substitute_all,
    drop_powers,
    is_harmonic,
    is_polynomial,
    nonpolynomial_terms,
    trig_reduce,
    is_trig,
    fourier_terms,
    fourier_series,
    FourierComponent,
    BareissTooLarge

# Symbolic AST ecosystem API (used by HarmonicBalance.jl and HarmonicSteadyState.jl)
public ExpandedTerm,
    expanded_terms,
    occurs_in,
    contains_variable,
    count_derivatives,
    get_all_terms,
    numerator_denominator,
    base_exponent,
    is_plain_atom,
    is_negative_real,
    number_value,
    with_const,
    build_sorted_acdict!

end
