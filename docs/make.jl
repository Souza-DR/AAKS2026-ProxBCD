# Build the documentation (HTML in docs/build):
#
#   julia --project=docs -e 'using Pkg; Pkg.instantiate()'
#   julia --project=docs docs/make.jl
#
# The pages that report results read the files written by experiments/analysis.jl in results/;
# no number of the experiments is typed in the pages.

using Documenter, DocumenterCitations, ProxBCD

include(joinpath(@__DIR__, "results_pages.jl"))
write_results_pages(joinpath(@__DIR__, "..", "results"), joinpath(@__DIR__, "src"))

bib = CitationBibliography(joinpath(@__DIR__, "src", "refs.bib"); style=:numeric)

makedocs(
    root = @__DIR__,
    sitename = "ProxBCD",
    modules = [ProxBCD],
    plugins = [bib],
    checkdocs = :exports,
    clean = false,
    remotes = nothing,
    format = Documenter.HTML(prettyurls=false, edit_link=nothing, mathengine=Documenter.KaTeX(), lang="pt",
                             repolink="https://github.com/Souza-DR/AAKS2026-ProxBCD"),
    pages = [
        "Início" => "index.md",
        "Instalação e uso" => "instalacao.md",
        "Método" => [
            "Algoritmo 1 e o código" => "metodo/algoritmo.md",
            "Subproblemas" => "metodo/subproblema.md",
            "Problemas de teste" => "metodo/problemas.md",
            "Trabalho, parada e status" => "metodo/custo.md",
        ],
        "Experimentos" => [
            "Como rodar" => "experimentos/rodar.md",
            "Arquivos de resultados" => "experimentos/arquivos.md",
            "Números do artigo" => "experimentos/artigo.md",
        ],
        "Resultados" => "resultados.md",
        "Referência da API" => "api.md",
        "Referências" => "referencias.md",
    ],
)
