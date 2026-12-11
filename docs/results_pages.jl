# Writes docs/src/resultados.md from the outputs of experiments/analysis.jl in results/ (the summary of
# the record round, or of the pilot when the record round is not there), so that the page shows the
# numbers of the files and none is typed by hand.
function write_results_pages(resdir, srcdir)
    name = isfile(joinpath(resdir, "record.summary.md")) ? "record" :
           isfile(joinpath(resdir, "pilot.summary.md")) ? "pilot" : nothing
    open(joinpath(srcdir, "resultados.md"), "w") do io
        println(io, "# Resultados\n")
        if name === nothing
            println(io, "Ainda não há resumo em `results/`. Rode `experiments/analysis.jl` ",
                    "(ver [Como rodar](experimentos/rodar.md)).")
            return
        end
        if name == "pilot"
            println(io, "!!! warning \"Piloto\"\n    Esta página mostra o piloto (`results/pilot.summary.md`), ",
                    "não a rodada de registro do artigo.\n")
        end
        println(io, "Conteúdo de `results/", name, ".summary.md`, escrito por `experiments/analysis.jl` ",
                "a partir dos arquivos `results/", name, "_part*.csv`. O significado de cada tabela está em ",
                "[Números do artigo](experimentos/artigo.md). Os perfis de desempenho estão em ",
                "`results/", name, "_pp.tex` (comandos `\\addplot` do pgfplots).\n")
        for l in eachline(joinpath(resdir, name * ".summary.md"))
            startswith(l, "# ") && continue                      # the page has its own title
            println(io, startswith(l, "## ") ? "#" * l : l)
        end
    end
end
