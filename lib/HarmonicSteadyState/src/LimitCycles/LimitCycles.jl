module LimitCycles

using QuestBase:
    LimitCycleFrequency,
    add_pairs!,
    is_in_phase,
    FourierComponent,
    get_all_terms,
    substitute_all,
    HarmonicEquation,
    HarmonicVariable,
    get_independent_variables,
    declare_variable,
    declare_variables,
    remove_brackets

using DocStringExtensions: TYPEDSIGNATURES

using HomotopyContinuation: HomotopyContinuation
using Symbolics: Num, expand_derivatives

using HarmonicSteadyState:
    HarmonicSteadyState,
    WarmUp,
    SteadyStateMethod,
    AbstractSorting,
    NearestSorting,
    AbstractClassification,
    DefaultClassification,
    NoClassification,
    HomotopyContinuationProblem,
    Result,
    get_steady_states,
    order_branches!,
    find_branch_order,
    classify_solutions,
    is_physical_solution,
    var_name,
    get_implicit_Jacobian,
    free_symbols,
    OrderedDict,
    promote_types,
    filter_duplicate_parameters,
    stability_spectrum

include("gauge_fixing.jl")
include("analysis.jl")

export get_cycle_variables, get_limit_cycles, add_pairs!

end
