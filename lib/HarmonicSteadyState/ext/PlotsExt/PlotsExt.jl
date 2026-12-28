module PlotsExt

using DocStringExtensions: TYPEDSIGNATURES
using Plots: Plots, plot, plot!, heatmap, theme_palette, scatter, RGB, cgrad
using HarmonicSteadyState:
    HarmonicSteadyState,
    Result,
    branch_count,
    transform_solutions,
    get_solutions,
    realify,
    get_variable_solutions,
    phase_diagram,
    plot_phase_diagram,
    is_variable,
    is_swept_parameter,
    swept_parameter,
    swept_parameters,
    class_mask

using Symbolics: get_variables

using HarmonicSteadyState.LinearResponse: ResponseFrame, get_noise_spectrum

using Latexify: latexify
using Latexify.LaTeXStrings: @L_str

const DEFAULT_PLOT_OPTIONS = Dict{Symbol,Any}([
    :fontfamily => "computer modern",
    :titlefont => "computer modern",
    :tickfont => "computer modern",
    :linewidth => 2,
    :legend_position => :outerright,
])

function get_labels(res::Result{D}) where {D}
    if D == 1
        return latexify(string(first(keys(res.swept_parameters))))
    elseif D == 2
        return latexify.(string.(keys(res.swept_parameters)))
    else
        error("Getting the labels is only supported for 1D and 2D results.")
    end
end

include("steady_states.jl")
include("linear_response.jl")
include("time_evolution.jl")

end #module
