# [Running the experiments](@id running)

All commands start from the root of the repository, with the environment instantiated
(`julia --project=. -e 'using Pkg; Pkg.instantiate()'`).

## The record round of the article

The record round compares `ProxBCD` (``q = 20``) and `ProxGrad` (``q = 1``)
([Design of the experiments](@ref design)) on the collection of
[`record_tasks`](@ref): 16 configurations with ``h\equiv 0``, each in the versions V1, V2box and
V2l1, in two sizes, with five data seeds and 40 starting points per seed (`ff1`, with no random
data: one instance and 200 starting points). There are 456 instances and 19 200 tasks; each task
(instance and starting point) runs both methods, in the same process, in 38 400 runs.

Configurations (``n`` of the two sizes in parentheses):

| Family | Parameters | ``n`` |
| ---: | :--- | :---: |
| `holder3` | — | 5000, 1000 |
| `linpow` | `overlap` ∈ {0, 0.5} | 5000, 1000 |
| `ff1` | — | 5000, 1000 |
| `lp_sparse` | `c` ∈ {0, 1}, `p` ∈ {1.5, 2} | 5000, 1000 |
| `lp_dense` | `p` ∈ {1.5, 2}, `param` ∈ {1, 10} | 1000, 300 |
| `lp_blockdiag` | `spread` ∈ {2, 4}, `p` ∈ {1.5, 2} | 5000, 1000 |

Parameters: ``\rho = 1``, ``\alpha = 10^{-4}``, ``\varepsilon = 10^{-4}\rho\|d_\rho(x^0)\|``,
`max_work = 5e4`, `max_backtracks = 80` (`experiments/run.jl`).

The round is split into independent parts: part `i` of `N` runs the tasks at position ``j``
with `mod1(j, N) == i` and writes `results/<name>_part<i>.csv` and `.meta.txt`. On Linux, the
script `experiments/run_parts.sh` launches one part per physical core, each in a single-thread
process pinned to its core:

```
PLAN=record NAME=record bash experiments/run_parts.sh
```

or, for a single part:

```
julia --startup-file=no --project=. experiments/run.jl record record 1 64
```

An interrupted part can be resumed with the same command: the runs already recorded in the CSV
are skipped. The total cost is a few hundred CPU hours; the CPU times of the runs are in the
`elapsed` column of the result files.

The `pilot` plan (one starting point per configuration and version of the smaller size: 48 tasks,
96 runs) uses the same parameters and
runs in a few minutes with one process per core.

## The analysis

```
julia --startup-file=no --project=. experiments/analysis.jl record
```

reads `results/record_part*.csv` and writes `results/record.summary.md` (tables) and
`results/record_pp.tex` (performance profiles in pgfplots). What each table measures is in
[Numbers of the article](@ref paper).

## The illustration in ``\mathbb{R}^2``

```
julia --startup-file=no --project=. experiments/illustration.jl
```

writes `results/illustration_remark.tex`, the two `tikzpicture` (pgfplots) of the figure of the
article on the problem of [Blocks of variables](@ref blocks): the trajectories of `ProxBCD` (blocks
``\{1\}`` and ``\{2\}``, with the block steps and the steps along ``d^k`` in different colors)
and of `ProxGrad` from eight starting points, the level curves of ``F_1`` and ``F_2``, the box
``[-1, 1]^2`` and the Pareto critical set. It runs in seconds.

## The final points on the Pareto fronts

```
julia --startup-file=no --project=. experiments/fronts.jl record
```

reads `results/record_part*.csv` and writes `results/record_fronts.tex`, a standalone document
(pgfplots) with the figure of the article that shows the final points of `ProxBCD` and of `ProxGrad`
on four convex instances of version V1 with two objectives (`lp_sparse`, `lp_dense`, `lp_blockdiag`
and `linpow`, first instance of the larger size), together with the Pareto front and a region of
values of ``F``. No run of the solver is made. The front joins the values of ``F`` at the minimizers
of ``\lambda F_1 + (1-\lambda)F_2`` for 25 values of ``\lambda\in[0,1]``, computed in the script
(the instances, the weights and the region are described in its header). It runs in one to two
minutes and prints, for each instance, the part of the front covered by the final points of each
method.

## Tests

```
julia --project=. -e 'using Pkg; Pkg.test()'
```
