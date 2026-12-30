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
# Concrete callable struct avoids generating one anonymous closure type per hint
# inside `__init__`, keeping load-time compilation at zero.
struct ExtensionErrorHint
    pkg_list::String
    using_expr::String
    noun::String
    extension::Symbol
    func_name::Symbol
end

function (hint::ExtensionErrorHint)(io, exc, argtypes, kwargs)
    if isnothing(Base.get_extension(HarmonicSteadyState, hint.extension)) &&
        exc.f === getfield(HarmonicSteadyState, hint.func_name)
        print(
            io,
            "\n\nThe `$(hint.func_name)` method requires the $(hint.pkg_list) $(hint.noun) to be explicitly loaded.\n",
        )
        print(io, "You can do this by simply typing ")
        printstyled(io, hint.using_expr; color=:cyan, bold=true)
        println(
            io,
            " in your REPL, \nor otherwise loading $(hint.pkg_list) via using or import.",
        )
    end
    return nothing
end

function extension_error_hinter(packages::Tuple{Vararg{String}}, extension::Symbol, func)
    pkg_list = join((p * ".jl" for p in packages), " and ")
    using_expr = "using " * join(packages, ", ")
    noun = length(packages) == 1 ? "package" : "packages"
    return ExtensionErrorHint(pkg_list, using_expr, noun, extension, nameof(func))
end
function extension_error_hinter(package::String, extension::Symbol, func)
    return extension_error_hinter((package,), extension, func)
end
