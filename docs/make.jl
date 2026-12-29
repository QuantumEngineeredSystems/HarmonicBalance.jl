CI = get(ENV, "CI", nothing) == "true" || get(ENV, "GITHUB_TOKEN", nothing) !== nothing
# DOCS_DRAFT=true skips Literate example execution for fast local previews.
DRAFT = get(ENV, "DOCS_DRAFT", CI ? "false" : "true") == "true"

if CI
    ENV["JULIA_DEBUG"] = "Documenter,Literate"
end

# Plots/GR must use its headless workstation before Literate launches workers.
get!(ENV, "GKSwstype", "100")

# Generate and execute the Literate example pages in parallel before loading the
# heavy packages needed for the remaining documentation pages and docstrings.
DRAFT || include("make_md_examples.jl")

using HarmonicBalance
using HarmonicSteadyState
using QuestBase

using Documenter
using DocumenterVitepress
using DocumenterCitations

# extensions
using ModelingToolkit
using OrdinaryDiffEqTsit5
using QuantumCumulants
using SteadyStateDiffEq

TimeEvolution = Base.get_extension(HarmonicSteadyState, :TimeEvolution)
ModelingToolkitBaseExt = Base.get_extension(QuestBase, :ModelingToolkitBaseExt)
QuestBaseQuantumCumulantsExt = Base.get_extension(QuestBase, :QuantumCumulantsExt)
HSSQuantumCumulantsExt = Base.get_extension(HarmonicSteadyState, :QuantumCumulantsExt)
SteadyStateDiffEqExt = Base.get_extension(HarmonicSteadyState, :SteadyStateDiffEqExt)

bib = CitationBibliography(
    joinpath(@__DIR__, "src", "refs.bib");
    style=:numeric,  # default
)

using Plots, Latexify
PlotsExt = Base.get_extension(HarmonicSteadyState, :PlotsExt)
PlotsTimeEvolutionExt = Base.get_extension(HarmonicSteadyState, :PlotsTimeEvolutionExt)
default(; fmt=:png)
# Gotta set this environment variable when using the GR run-time on CI machines.
# This happens as examples will use Plots.jl to make plots and movies.
# See: https://github.com/jheinen/GR.jl/issues/278
ENV["GKSwstype"] = "100"

include("pages.jl")

function filter_existing_pages(entries::AbstractVector)
    kept = Pair{String,Any}[]
    for (title, target) in entries
        if target isa AbstractVector
            sub = filter_existing_pages(target)
            isempty(sub) || push!(kept, title => sub)
        elseif isfile(joinpath(@__DIR__, "src", target))
            push!(kept, title => target)
        end
    end
    return kept
end

if DRAFT
    pages = filter_existing_pages(pages)
end

makedocs(;
    sitename="HarmonicBalance.jl",
    authors="Quest group",
    modules=Module[
        m for m in [
            HarmonicBalance,
            QuestBase,
            HarmonicSteadyState,
            TimeEvolution,
            ModelingToolkitBaseExt,
            QuestBaseQuantumCumulantsExt,
            HSSQuantumCumulantsExt,
            SteadyStateDiffEqExt,
            HarmonicSteadyState.LinearResponse,
            PlotsExt,
            PlotsTimeEvolutionExt,
        ] if !isnothing(m)
    ],
    format=DocumenterVitepress.MarkdownVitepress(;
        repo="github.com/QuantumEngineeredSystems/HarmonicBalance.jl",
        devbranch="main",
        devurl="dev",
    ),
    checkdocs=:exports,
    pages=pages,
    source="src",
    build="build",
    draft=DRAFT,
    warnonly=if CI
        [:linkcheck, :cross_references]
    else
        [:linkcheck, :cross_references, :missing_docs, :docs_block]
    end,
    doctest=false, # We test it in the CI, no need to run it here
    plugins=[bib],
)

if CI
    # `DocumenterVitepress.deploydocs`, not `Documenter.deploydocs`: Vitepress bakes the
    # base URL into the site, so one build per base alias (`stable`, `v0.18`, ...) lands in
    # `build/1`, `build/2`, ... and only this wrapper knows how to deploy each to its folder.
    DocumenterVitepress.deploydocs(;
        repo="github.com/QuantumEngineeredSystems/HarmonicBalance.jl",
        devbranch="main",
        target="build",
        branch="gh-pages",
        push_preview=true,
    )
end
