# Writes docs/src/results.md from the outputs of experiments/analysis.jl in results/ (the summary of
# the record round, or of the pilot when the record round is not there), so that the page shows the
# numbers of the files and none is typed by hand.
function write_results_pages(resdir, srcdir)
    name = isfile(joinpath(resdir, "record.summary.md")) ? "record" :
           isfile(joinpath(resdir, "pilot.summary.md")) ? "pilot" : nothing
    open(joinpath(srcdir, "results.md"), "w") do io
        println(io, "# Results\n")
        if name === nothing
            println(io, "There is no summary in `results/` yet. Run `experiments/analysis.jl` ",
                    "(see [Running the experiments](usage/running.md)).")
            return
        end
        if name == "pilot"
            println(io, "!!! warning \"Pilot\"\n    This page shows the pilot (`results/pilot.summary.md`), ",
                    "not the record round of the article.\n")
        end
        println(io, "Contents of `results/", name, ".summary.md`, written by `experiments/analysis.jl` ",
                "from the files `results/", name, "_part*.csv`. The meaning of each table is in ",
                "[Numbers of the article](experiments/paper.md). The performance profiles are in ",
                "`results/", name, "_pp.tex` (pgfplots `\\addplot` commands).\n")
        for l in eachline(joinpath(resdir, name * ".summary.md"))
            startswith(l, "# ") && continue                      # the page has its own title
            l = replace(l, r"host [^;]*; " => "")              # the machine name is not shown
            println(io, startswith(l, "## ") ? "#" * l : l)
        end
    end
end
