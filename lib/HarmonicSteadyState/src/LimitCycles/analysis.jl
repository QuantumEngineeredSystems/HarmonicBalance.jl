function classify_unique!(res::Result, Δω; class_name="unique_cycle")

    # 1st degeneracy: arbitrary sign of Δω
    im_tol = res.im_tol
    i1 = symbol_index(Δω, res)
    c1 = classify_solutions(
        res, soln -> is_physical_solution(soln; im_tol) && real(soln[i1]) >= 0
    )

    # 2nd degeneracy: ambiguity in the fixed phase, manifests as the sign of var
    eom = HarmonicSteadyState.require_harmonic_equation(res, "classify unique limit cycles")
    var = remove_brackets(get_cycle_variables(eom, Δω)[1])
    i2 = symbol_index(var, res)
    c2 = classify_solutions(
        res, soln -> is_physical_solution(soln; im_tol) && real(soln[i2]) >= 0
    )

    return res.classes[class_name] = map(.*, c1, c2)
end

symbol_index(sym::Num, args...) = findfirst(x -> isequal(x, sym), free_symbols(args...))

# if abs(ω_lc) < tol, set all classifications to false
# TOLERANCE HARDCODED FOR NOW
function classify_limit_cycles!(res::Result, ω_lc::Num)
    ω_lc_idx = findfirst(x -> isequal(x, ω_lc), res.problem.variables)
    for idx in CartesianIndices(res.solutions),
        c in filter(x -> x != "binary_labels", keys(res.classes))

        res.classes[c][idx] .*= abs.(getindex.(res.solutions[idx], ω_lc_idx)) .> 1e-10
    end

    classify_unique!(res, ω_lc)

    # PhysicalPointSolutions stores variable-length columns per point; skip uniform-width reordering.
    res.solutions isa Array{HarmonicSteadyState.PhysicalPointSolutions} && return res

    unique_stable = find_branch_order(
        map(.*, res.classes["stable"], res.classes["unique_cycle"])
    )

    # branches which are unique but never stable
    unique_unstable = setdiff(
        find_branch_order(map(.*, res.classes["unique_cycle"], res.classes["physical"])),
        unique_stable,
    )
    return order_branches!(res, vcat(unique_stable, unique_unstable)) # shuffle to have relevant branches first
end
