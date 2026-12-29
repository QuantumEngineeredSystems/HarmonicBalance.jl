"""
$(TYPEDSIGNATURES)

Plot the [`get_noise_spectrum`](@ref) of the variable `var` on `branch` of the one dimensional
[`Result`](@ref HarmonicSteadyState.Result) `res` as a heatmap over the swept parameter and
the probe frequency, in `frame`, [`LabFrame`](@ref) or [`HarmonicFrame`](@ref). Points
outside `class` stay blank.

# Keyword arguments
- `Ω_range`: the probe frequencies.
- `transform=identity`: a function applied to the spectrum before plotting, e.g. `log10`.
- `class="stable"`: the class of steady states to evaluate.
- `kwargs...`: passed on to `Plots.heatmap`.

# Example
```julia
plot_linear_response(result, x, 1, LabFrame(); Ω_range=range(0.9, 1.1, 300), transform=log10)
```
"""
function HarmonicSteadyState.plot_linear_response(
    res::Result{D},
    var,
    branch,
    frame::ResponseFrame;
    Ω_range,
    transform=identity,
    class::String="stable",
    kwargs...,
) where {D}
    D != 1 && error("The results are two dimensional. Consider using the `cut` keyword.")
    C = get_noise_spectrum(res, var, branch, frame; Ω_range, class)
    return heatmap(
        swept_parameters(res),
        Ω_range,
        transform.(C);
        color=:viridis,
        xlabel=get_labels(res),
        ylabel=latexify("Ω"),
        DEFAULT_PLOT_OPTIONS...,
        kwargs...,
    )
end

"""
$(TYPEDSIGNATURES)

Visualize the eigenvalues of [`eigenmodes`](@ref HarmonicSteadyState.eigenmodes) in the
rotating frame for `branch` identifier in the [`Result`](@ref HarmonicSteadyState.Result)
`res`. These are the
eigenvalues of the slow-flow Jacobian, or of the polynomial eigenvalue problem if the harmonic
equations keep higher slow-time derivatives.

# Keyword arguments
- `class`: Array of solution classes to include (default: ["physical"])
- `type`: Which part of eigenvalues to plot (`:real` or `:imag`, default: `:imag`)
- `projection`: Function mapping eigenvectors to real color weights (default: v->1)
- `cscheme`: Color scheme for plotting (`:default` or custom scheme)
- `kwargs...`: Additional arguments passed to Plots.scatter

# Returns
A scatter plot of eigenvalues colored by the projection of their eigenvectors.
Excluded points and absent branches remain aligned gaps in the sweep. Only included,
available states are diagonalized or passed to `projection`.

# Example
```julia
# Plot imaginary parts of eigenvalues
plot_eigenvalues(result, 1)

# Plot real parts with custom coloring based on the norm of eigenvectors of the first harmonic
plot_eigenvalues(result, 1; type=:real, projection=v->sqrt(abs2(v[1])+abs2(v[2])))
```
"""
function HarmonicSteadyState.plot_eigenvalues(
    res::Result{D,S,P},
    branch::Int;
    class=["physical"],
    type::Symbol=:imag,
    projection::Function=v -> 1,
    cscheme=:default,
    kwargs...,
) where {D,S,P}
    D == 1 || throw(ArgumentError("Eigenvalue plotting requires a one-dimensional sweep."))
    selected = class_mask(res, class)
    varied = Vector{P}(swept_parameters(res))
    spectrum = HarmonicSteadyState.stability_spectrum(res)
    points = Tuple{Int,Vector{ComplexF64},Vector{Float64}}[]

    for index in eachindex(varied)
        selected[index][branch] || continue
        state = get_variable_solutions(res; branch=branch, index=index)
        any(isnan, state) && continue # absent branches retain aligned plot gaps
        decomposition = HarmonicSteadyState.eigenmodes(spectrum, state)
        any(isnan, decomposition.values) &&
            error("The stability spectrum contains NaN at sweep point $index.")
        weight = map(projection, eachcol(decomposition.vectors))
        push!(points, (index, decomposition.values, weight))
    end

    # a polynomial spectrum holds one eigenvalue per Floquet exponent, more than variables
    count = maximum(p -> length(p[2]), points; init=length(get_variables(res)))
    eigenvalues = fill(ComplexF64(NaN), count, length(varied))
    weights = fill(NaN, count, length(varied))
    for (index, values, weight) in points
        eigenvalues[eachindex(values), index] .= values
        weights[eachindex(weight), index] .= weight
    end

    if type == :imag
        eigval = imag.(eigenvalues)'
        ylab = L"\Im\{\epsilon\}"
    else
        eigval = real.(eigenvalues)'
        ylab = L"\Re\{\epsilon\}"
    end
    xlab = get_labels(res)

    if cscheme == :default
        colors = theme_palette(cscheme)
        myscheme = cgrad([RGB(1.0, 1.0, 1.0), colors[branch]])
    else
        myscheme = cscheme
    end

    return scatter(
        varied,
        eigval;
        legend=false,
        ms=2,
        markerstrokewidth=0,
        xlab,
        ylab,
        zcolor=weights',
        c=myscheme,
        colorbar=false,
        kwargs...,
    )
end
