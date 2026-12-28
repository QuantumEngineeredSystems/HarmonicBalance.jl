"""
    eigenmodes(res::Result, branch; class=["physical"])

The eigenvalues that decide stability, with their eigenvectors, at each point of `branch` in
a one-dimensional sweep, as one `LinearAlgebra.Eigen` per point. These are the eigenvalues of
the slow-flow Jacobian, or the Floquet exponents of the polynomial eigenvalue problem if the
harmonic equations keep higher slow-time derivatives. Each eigenvector is a unit
perturbation of the harmonic variables. Points outside `class` are `NaN`.

# Example
```julia
λs, vectors = eigenmodes(result, 1)[10]
```

See also [`eigenvalues`](@ref).
"""
function HarmonicSteadyState.eigenmodes(
    res::Result{D}, branch; class=["physical"]
) where {D}
    D != 1 && error("For the moment only 1 dimension sweep are supported.")
    filter = class_mask(res, class)
    filter_branch = map(x -> getindex(x, branch), replace.(filter, 0 => NaN))
    spectrum = stability_spectrum(res)
    states = [
        get_variable_solutions(res; branch=branch, index=i) for
        i in eachindex(swept_parameters(res))
    ]
    # where the branch has no solution, the modes are `NaN` in the shape of a solved point
    solved = findfirst(state -> !any(isnan, state), states)
    isnothing(solved) && error("Branch $branch has no solution in the sweep.")
    template = eigenmodes(spectrum, states[solved])
    absent = Eigen(template.values .* NaN, template.vectors .* NaN)
    return map(eachindex(states)) do i
        any(isnan, states[i]) && return absent
        modes = eigenmodes(spectrum, states[i])
        return Eigen(modes.values .* filter_branch[i], modes.vectors .* filter_branch[i])
    end
end

"""
    eigenvalues(res::Result, branch; class=["physical"])

The eigenvalues of [`eigenmodes`](@ref HarmonicSteadyState.eigenmodes) at each point of
`branch`, `NaN` outside `class`.
"""
function eigenvalues(res::Result, branch; class=["physical"])
    return [modes.values for modes in eigenmodes(res, branch; class)]
end
