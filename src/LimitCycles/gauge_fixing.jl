function add_pairs!(eom::DifferentialEquation, ω_lc::Num)
    for (var, harmonics) in eom.harmonics, ω in collect(harmonics)
        QuestBase.add_harmonic!(eom, var, ω + ω_lc)
        QuestBase.add_harmonic!(eom, var, ω - ω_lc)
    end
    return nothing
end

"""
    add_pairs!(eom::DifferentialEquation; ω_lc::Num, n=1)

Add a limit cycle harmonic `ω_lc` to the system
Equivalent to adding `n` pairs of harmonics ω +- ω_lc for each existing ω.
"""
function add_pairs!(eom::DifferentialEquation; ω_lc::Num, n::Int=1)
    foreach(1:n) do k
        return add_pairs!(eom, ω_lc)
    end
    return nothing
end

"""
$(TYPEDSIGNATURES)

Return the harmonic variables which participate in the limit cycle labelled by `ω_lc`.
"""
function get_cycle_variables(eom::HarmonicEquation, ω_lc::Num)
    return vars = filter(x -> any(isequal.(ω_lc, get_all_terms(x.ω))), eom.variables)
end

"""
    Obtain the Jacobian of `eom` with a gauge-fixed variable `fixed_var`.
    `fixed_var` marks the variable which is fixed to zero due to U(1) symmetry.
    This leaves behind a finite degeneracy of solutions (see Chapter 6 of Jan's thesis).

    For limit cycles, we always use an 'implicit' Jacobian - a function which only returns the numerical Jacobian when a numerical solution
    is inserted. Finding the analytical Jacobian is usually extremely time-consuming.
"""
function _gaugefixed_Jacobian(
    eom::HarmonicEquation, fixed_var::HarmonicVariable, soltype::DataType; sym_order, rules
)
    rules = Dict{Num,Any}(rules)
    rules[remove_brackets(fixed_var)] = 0
    return get_implicit_Jacobian(eom; rules, sym_order=sym_order)
end

function _choose_fixed(eom, ω_lc)
    vars = get_cycle_variables(eom, ω_lc)
    # any variable fixes the phase; fixing a cosine quadrature or real part to zero leaves the
    # ansatz `v sin(ωt)` or `i v e^{-iωt}`
    i = findfirst(hv -> is_in_phase(hv.kind), vars)
    return isnothing(i) ? first(vars) : vars[i]
end

"""
$(TYPEDSIGNATURES)

Construct a `HomotopyContinuationProblem` from `eom` in the case where U(1) symmetry is present
due to having added a limit cycle frequency `ω_lc`.
"""
function limit_cycle_problem(
    eom::HarmonicEquation, swept::OrderedDict, fixed::OrderedDict, ω_lc
)
    swept, fixed = promote_types(swept, fixed)
    isempty(get_cycle_variables(eom, ω_lc)) && error("No Hopf variables found!")
    any(isequal.(eom.parameters, ω_lc)) ||
        error(ω_lc, " is not a parameter of the harmonic equation!")

    fixed_var = _choose_fixed(eom, ω_lc)
    gauge_fixed_eom = copy(eom)
    _fix_gauge!(gauge_fixed_eom, ω_lc, _choose_fixed(gauge_fixed_eom, ω_lc))

    system = HomotopyContinuation.System(gauge_fixed_eom)
    vars_new = HarmonicSteadyState._declare_eom_variables(gauge_fixed_eom)
    sym_order = Num[vars_new; collect(keys(swept))]
    jacobian = _gaugefixed_Jacobian(
        eom, # this is not gauge_fixed
        fixed_var,
        ComplexF64; # HC.jl only supports F64
        sym_order,
        rules=fixed,
    )
    # the stability comes from the harmonic equations before gauge fixing, which keep the
    # perturbations of the fixed variable, at its value zero; the solved `ω_lc` takes the
    # place of the parameter of the same name
    rules = filter_duplicate_parameters(swept, fixed)
    rules[remove_brackets(fixed_var)] = 0
    spectrum = stability_spectrum(eom, jacobian, sym_order, rules)
    return HomotopyContinuationProblem(
        vars_new,
        gauge_fixed_eom.parameters,
        swept,
        fixed,
        system,
        jacobian,
        gauge_fixed_eom,
        spectrum,
    )
end
function limit_cycle_problem(eom::HarmonicEquation, swept, fixed, ω_lc)
    return limit_cycle_problem(eom, OrderedDict(swept), OrderedDict(fixed), ω_lc)
end

"""
    get_limit_cycles(
        eom::HarmonicEquation,
        [method::SteadyStateMethod=WarmUp()],
        swept,
        fixed,
        ω_lc;
        sorting::AbstractSorting=NearestSorting(),
        classification::AbstractClassification=DefaultClassification(),
    )

Variant of [`get_steady_states`](@ref) for a limit cycle problem characterised by a Hopf
frequency (usually called `ω_lc`).

Solutions with `ω_lc = 0` are labelled unphysical since this contradicts the assumption of
distinct harmonic variables corresponding to distinct harmonics.
"""
function get_limit_cycles(
    eom::HarmonicEquation,
    swept,
    fixed,
    ω_lc;
    sorting::AbstractSorting=NearestSorting(),
    classification::AbstractClassification=DefaultClassification(),
)
    prob = limit_cycle_problem(eom, swept, fixed, ω_lc)
    return get_limit_cycles(prob, WarmUp(), ω_lc; sorting, classification)
end
function get_limit_cycles(
    eom::HarmonicEquation,
    method::SteadyStateMethod,
    swept,
    fixed,
    ω_lc;
    sorting::AbstractSorting=NearestSorting(),
    classification::AbstractClassification=DefaultClassification(),
)
    prob = limit_cycle_problem(eom, swept, fixed, ω_lc)
    return get_limit_cycles(prob, method, ω_lc; sorting, classification)
end
function get_limit_cycles(
    eom::HarmonicEquation,
    pairs::Union{Dict,OrderedDict},
    ω_lc;
    sorting::AbstractSorting=NearestSorting(),
    classification::AbstractClassification=DefaultClassification(),
)
    swept = filter(x -> length(x[2]) > 1, pairs)
    fixed = filter(x -> length(x[2]) == 1, pairs)
    return get_limit_cycles(eom, swept, fixed, ω_lc; sorting, classification)
end
function get_limit_cycles(
    eom::HarmonicEquation,
    method::SteadyStateMethod,
    pairs::Union{Dict,OrderedDict},
    ω_lc;
    sorting::AbstractSorting=NearestSorting(),
    classification::AbstractClassification=DefaultClassification(),
)
    swept = filter(x -> length(x[2]) > 1, pairs)
    fixed = filter(x -> length(x[2]) == 1, pairs)
    return get_limit_cycles(eom, method, swept, fixed, ω_lc; sorting, classification)
end
function get_limit_cycles(
    prob::HomotopyContinuationProblem,
    method::SteadyStateMethod,
    swept,
    fixed,
    ω_lc;
    sorting::AbstractSorting=NearestSorting(),
    classification::AbstractClassification=DefaultClassification(),
)
    return get_limit_cycles(prob, method, ω_lc; sorting, classification)
end
function get_limit_cycles(
    prob::HomotopyContinuationProblem,
    ω_lc::Num;
    sorting::AbstractSorting=NearestSorting(),
    classification::AbstractClassification=DefaultClassification(),
)
    return get_limit_cycles(prob, WarmUp(), ω_lc; sorting, classification)
end
function get_limit_cycles(
    prob::HomotopyContinuationProblem,
    method::SteadyStateMethod,
    ω_lc::Num;
    sorting::AbstractSorting=NearestSorting(),
    classification::AbstractClassification=DefaultClassification(),
)
    result = get_steady_states(prob, method; sorting, classification)
    classification isa NoClassification || _classify_limit_cycles!(result, ω_lc)
    return result
end

"""
$(TYPEDSIGNATURES)

Fix the gauge in `eom` where `ω_lc` is the limit cycle frequency by constraining `fixed_var` to zero and promoting `ω_lc` to a variable.
"""
function _fix_gauge!(eom::HarmonicEquation, ω_lc::Num, fixed_var::HarmonicVariable)
    new_symbol = declare_variable(string(ω_lc), first(get_independent_variables(eom)))
    rules = Dict(ω_lc => new_symbol, fixed_var.symbol => Num(0))
    eom.equations = expand_derivatives.(substitute_all(eom.equations, rules))
    # the ansatz rotates at the limit cycle frequency the solution gives
    eom.ansatz = Dict(
        x => FourierComponent[substitute_all(c, rules) for c in series] for
        (x, series) in eom.ansatz
    )
    eom.parameters = setdiff(eom.parameters, [ω_lc]) # ω_lc is now NOT a parameter anymore

    fixed_var.kind = LimitCycleFrequency
    fixed_var.ω = Num(0) # not associated with any harmonic
    fixed_var.symbol = new_symbol
    return fixed_var.name = var_name(new_symbol)
end

_fix_gauge!(x::Num, fixed_var) = substitute_all(x, remove_brackets(fixed_var) => 0)
