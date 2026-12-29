using Literate: Literate

length(ARGS) == 2 || error("usage: julia run_literate_example.jl INPUT.jl OUTPUT_DIR")

input_file = abspath(ARGS[1])
output_dir = abspath(ARGS[2])
repo_root = normpath(joinpath(@__DIR__, ".."))

extra_literate_config = if isempty(get(ENV, "CI", ""))
    Dict("repo_root_path" => repo_root, "repo_root_url" => "file://" * repo_root)
else
    Dict()
end

function postprocess(content)
    # Remove any remaining `# hide` / `#hide` lines from pre-executed Markdown code fences.
    return replace(content, r"(?m)^[^\n]*#\s*hide[ \t]*(?:\n|$)" => "")
end

function preprocess(content)
    # Normalize Documenter's `# hide` to Literate's `#hide` so chunks containing
    # only hidden lines are omitted without leaving empty code fences.
    normalized = replace(content, r"(?m)#\s+hide([ \t]*)$" => s"#hide\1")
    # Run the plotting setup once inside the Literate sandbox for examples that
    # use Plots. Load Latexify alongside Plots so HarmonicSteadyState's PlotsExt
    # package extension is triggered. The `#hide` markers keep this prelude out
    # of the generated Markdown.
    occursin(r"(?m)^using .*Plots", normalized) || return normalized
    return """
    using Plots, Latexify #hide
    gr() #hide
    default(; fmt=:png) #hide
    nothing #hide

    $normalized
    """
end

Literate.markdown(
    input_file,
    output_dir;
    flavor=Literate.DefaultFlavor(),
    config=extra_literate_config,
    image_formats=[(MIME("image/png"), ".png")],
    execute=true,
    preprocess=preprocess,
    postprocess=postprocess,
)
