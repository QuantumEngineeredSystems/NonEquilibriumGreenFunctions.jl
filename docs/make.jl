CI = get(ENV, "CI", "") == "true"
DRAFT = get(ENV, "DOCS_DRAFT", "") == "true"

if CI
    ENV["JULIA_DEBUG"] = "Documenter,Literate"
end

DRAFT || include("make_md_examples.jl")

using NonEquilibriumGreenFunctions
using Documenter
using DocumenterCitations
using DocumenterCodeBlocks
using DocumenterInterLinks
using DocumenterLandingPage

DocMeta.setdocmeta!(
    NonEquilibriumGreenFunctions,
    :DocTestSetup,
    :(using NonEquilibriumGreenFunctions);
    recursive = true,
)

include("pages.jl")

function existing_pages(page::Pair)
    if page.second isa AbstractVector
        return page.first => filter(!isnothing, map(existing_pages, page.second))
    end
    return isfile(joinpath(@__DIR__, "src", page.second)) ? page : nothing
end
DRAFT && (pages = filter(!isnothing, map(existing_pages, pages)))

bib = CitationBibliography(joinpath(@__DIR__, "src", "refs.bib"); style = :authoryear)
links = InterLinks(
    "Julia" => "https://docs.julialang.org/en/v1/",
)

cp(
    normpath(@__FILE__, "../../Changelog.md"),
    normpath(@__FILE__, "../src/changelog.md");
    force = true,
)

makedocs(;
    sitename = "NonEquilibriumGreenFunctions.jl",
    authors = "Orjan Ameye, Oded Zilberberg, and contributors",
    modules = [NonEquilibriumGreenFunctions],
    format = Documenter.HTML(;
        canonical = "https://quantumengineeredsystems.github.io/NonEquilibriumGreenFunctions.jl",
    ),
    pages = pages,
    plugins = [bib, CodeBlocks(), LandingPage(), links],
    clean = true,
    linkcheck = !DRAFT,
    linkcheck_timeout = 30,
    warnonly = [:linkcheck],
    draft = DRAFT,
    doctest = true,
    checkdocs = :public,
)

if CI
    deploydocs(;
        repo = "github.com/QuantumEngineeredSystems/NonEquilibriumGreenFunctions.jl",
        devbranch = "main",
        target = "build",
        branch = "gh-pages",
        push_preview = true,
    )
end
