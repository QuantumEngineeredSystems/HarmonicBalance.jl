module PlotsTimeEvolutionExt

using Plots: Plots, plot, plot!
using Latexify: latexify
using SciMLBase: SciMLBase
using QuestBase: QuestBase
using HarmonicSteadyState: transform_solutions

const DEFAULT_PLOT_OPTIONS = Dict{Symbol,Any}([
    :fontfamily => "computer modern",
    :titlefont => "computer modern",
    :tickfont => "computer modern",
    :linewidth => 2,
    :legend_position => :outerright,
])

"""
    plot(soln::ODESolution, f::String, harm_eq::HarmonicEquation; kwargs...)

Plot a function `f` of a time-dependent solution `soln` of `harm_eq`.

## As a function of time

    plot(soln::ODESolution, f::String, harm_eq::HarmonicEquation; kwargs...)

`f` is parsed by Symbolics.jl

## parametric plots

    plot(soln::ODESolution, f::Vector{String}, harm_eq::HarmonicEquation; kwargs...)

Parametric plot of f[1] against f[2]

Also callable as plot!
"""
function Plots.plot(
    soln::SciMLBase.ODESolution,
    funcs,
    harm_eq::QuestBase.HarmonicEquation;
    add=false,
    kwargs...,
)
    p = add ? plot!() : plot()

    if funcs isa String || length(funcs) == 1
        return plot!(
            p,
            soln.t,
            transform_solutions(soln, funcs, harm_eq);
            DEFAULT_PLOT_OPTIONS...,
            xlabel="time",
            ylabel=latexify(funcs),
            legend=false,
            kwargs...,
        )
    elseif length(funcs) == 2
        return plot!(
            p,
            transform_solutions(soln, funcs, harm_eq)...;
            DEFAULT_PLOT_OPTIONS...,
            xlabel=latexify(funcs[1]),
            ylabel=latexify(funcs[2]),
            legend=false,
            kwargs...,
        )
    else
        error("Invalid plotting argument: ", funcs)
    end
end

function Plots.plot!(soln::SciMLBase.ODESolution, varargs...; kwargs...)
    return plot(soln, varargs...; add=true, kwargs...)
end

end
