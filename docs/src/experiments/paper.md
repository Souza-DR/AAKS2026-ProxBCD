# [Numbers of the article](@id paper)

Every number in the experiments section of the article comes from four files, written by the
scripts in `experiments/` from the CSV files of the record round:

- `results/record.summary.md` (`experiments/analysis.jl`): tables in Markdown;
- `results/record_pp.tex` (`experiments/analysis.jl`): performance profiles;
- `results/illustration_remark.tex` (`experiments/illustration.jl`): the illustration in ``\mathbb{R}^2``;
- `results/record_fronts.tex` (`experiments/fronts.jl`): the final points on the Pareto fronts.

The [Results](../results.md) page shows the summary of the round that is in the repository; what
each measure means is in [Design of the experiments](@ref design).

## Where each number is

| In the article | In the file |
| :--- | :--- |
| runs that stopped at Step 6, that reached the work limit and that failed in the line search, per method | `record.summary.md`, section *Checks*, lines `statuses of ProxBCD` and `statuses of ProxGrad` |
| confirmation of ``\rho\|d_\rho(x)\|\le\varepsilon`` recomputed at the final point | *Checks*, `solved runs whose recomputed criticality exceeds ε` (must be 0) |
| evaluations of ``F`` per iteration (median, 95th percentile, maximum) | section *Points where F is evaluated per iteration* |
| visits to Step 6 at a point that is not ``\varepsilon``-critical, visits with ``\rho\|d^k\|\ge\sqrt q\,\varepsilon``, fraction of iterations along ``d^k`` | section *Steps along d^k (Step 6) of ProxBCD* |
| table of work ratios by class and version of ``h`` (with the rows ``p = 1.5`` and ``p = 2``) | sections *By class and version of h* (column `work ratio` and `instances below / above 1`) and *Coupled lp by exponent p* |
| solved runs by class and version, per method | the same sections, column `solved ProxBCD / ProxGrad` |
| table of work ratios by family and version (mean, smallest and largest) | section *By family and version*, columns `work ratio` and `min – max over instances` |
| ratio over all instances, number of instances below and above 1 | row `all` of section *By class and version of h* |
| performance profiles [Dolan2002Benchmarking](@cite) (fraction cheapest, within a factor of two, solved) | `record_pp.tex`: comments `% ProxBCD: cheapest …, tau 2 …, solved …` of each group (`all`, `V1`, `V2box`, `V2l1`) and the `\addplot` commands of the curves |
| problems on which the two methods tie for the smallest work | `record_pp.tex`: `ties for the cheapest` in the comment `% group …` of each group |
| ratio of the gradients only, ratio of the points where ``F`` is evaluated, ratio of the CPU times | columns `gradient work ratio`, `F evaluations ratio` and `CPU time ratio` of the tables |
| effect of reusing gradients in the separable class | section *Gradient cache on separable f* |
| final points: pairs solved by both, nondominated, dominated, relative difference of the ``F_j`` | section *Final points, same starting point, solved by both* |
| runs of version V2box with a bound of the box active at the final point (none in `ff1`) | section *Version V2box: solved runs with a bound of the box active at the final point* |
| CPU hours of the round | *Checks*, `CPU hours` |
| machine, *commit* and Julia version | header of the summary (read from the `.meta.txt` files) |
| figure of the final points of the two methods on the Pareto front of four instances | `record_fronts.tex` (the figure is this file compiled with `pdflatex`) |
| illustration of the remark on blockwise criticality | `illustration_remark.tex` |

## Reproducibility

The budgets are deterministic (`max_work` in passes over the data), so that a run does not depend
on the machine load; `max_time` is only a safeguard. On the same machine and at the same
*commit*, the runs repeat exactly (except for the time). On different processors, rounding may
change the trajectory in some runs, above all in the `holder3` family; the numbers of the article
are those of the round recorded in `results/`.
