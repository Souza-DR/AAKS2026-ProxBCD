# Build the documentation (HTML in docs/build):
#
#   julia --project=docs -e 'using Pkg; Pkg.instantiate()'
#   julia --project=docs docs/make.jl
#
# Local preview with automatic rebuild: see docs/serve.jl.
#
# The pages that report results read the files written by experiments/analysis.jl in results/;
# no number of the experiments is typed in the pages.

using Documenter, DocumenterCitations, ProxBCD

include(joinpath(@__DIR__, "results_pages.jl"))
write_results_pages(joinpath(@__DIR__, "..", "results"), joinpath(@__DIR__, "src"))
include(joinpath(@__DIR__, "figures.jl"))
mkpath(joinpath(@__DIR__, "src", "assets"))
write_trajectories_svg(joinpath(@__DIR__, "..", "results"), joinpath(@__DIR__, "src", "assets", "trajectories.svg"))

bib = CitationBibliography(joinpath(@__DIR__, "src", "refs.bib"); style=:numeric)

makedocs(
    root = @__DIR__,
    sitename = "ProxBCD",
    modules = [ProxBCD],
    plugins = [bib],
    checkdocs = :exports,
    clean = false,
    remotes = nothing,
    format = Documenter.HTML(prettyurls=false, edit_link=nothing, mathengine=Documenter.KaTeX(), lang="en",
                             repolink="https://github.com/Souza-DR/AAKS2026-ProxBCD"),
    pages = [
        "Home" => "index.md",
        "Theory" => [
            "The problem" => "theory/problem.md",
            "Blocks of variables" => "theory/blocks.md",
            "The method" => "theory/method.md",
            "Guarantees" => "theory/guarantees.md",
            "Subproblems" => "theory/subproblems.md",
        ],
        "Experiments" => [
            "Test problems" => "experiments/test-problems.md",
            "Design of the experiments" => "experiments/design.md",
            "Numbers of the article" => "experiments/paper.md",
            "Results" => "results.md",
        ],
        "Usage and reproduction" => [
            "Quick start" => "usage/quickstart.md",
            "Algorithm 1 and the code" => "usage/code.md",
            "Running the experiments" => "usage/running.md",
            "Result files" => "usage/files.md",
        ],
        "API reference" => "api.md",
        "References" => "references.md",
    ],
)
