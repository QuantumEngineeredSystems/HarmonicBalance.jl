function follow_branch end
function plot_1D_solutions_branch end
function steady_state_sweep end

function plot_spaghetti end
function plot_eigenvalues end
function plot_phase_diagram end
function plot_linear_response end

const DEFAULT_PLOT_OPTIONS = (
    fontfamily="computer modern",
    titlefont="computer modern",
    tickfont="computer modern",
    linewidth=2,
    legend_position=:outerright,
)

# ## Method error handling
# We also inject a method error handler, which
# prints a suggestion if the Proj extension is not loaded.
function extension_error_hinter(packages::Tuple{Vararg{String}}, extension, func)
    pkg_list = join((p * ".jl" for p in packages), " and ")
    using_expr = "using " * join(packages, ", ")
    noun = length(packages) == 1 ? "package" : "packages"
    return function print_extension_hint(io, exc, argtypes, kwargs)
        if isnothing(Base.get_extension(HarmonicSteadyState, extension)) && exc.f == func
            print(
                io,
                "\n\nThe `$(string(func))` method requires the $pkg_list $noun to be explicitly loaded.\n",
            )
            print(io, "You can do this by simply typing ")
            printstyled(io, using_expr; color=:cyan, bold=true)
            println(
                io, " in your REPL, \nor otherwise loading $pkg_list via using or import."
            )
        end
        return nothing
    end
end
function extension_error_hinter(package::String, extension, func)
    return extension_error_hinter((package,), extension, func)
end
