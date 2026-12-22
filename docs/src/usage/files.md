# [Result files](@id files)

Each part of a round writes two files in `results/`, with the prefix `<name>_part<i>`
(`<name>` without a part when the round is not split).

## CSV: one row per run

Written by [`run_plan`](@ref), one row per run (method, instance, starting point), in the order
of the columns below. Real numbers with 10 significant digits (`%.10g`); `NaN` when the value
does not exist. [`read_rows`](@ref) reads the file.

| Column | Meaning |
| ---: | :--- |
| `instance` | label of the instance ([`instance_label`](@ref)): `key=value` pairs separated by `;` |
| `family`, `version`, `n`, `m` | family, version of ``h`` (`V1`, `V2box`, `V2l1`), number of variables and of objectives |
| `q` | number of blocks: 20 in `ProxBCD`, 1 in `ProxGrad` |
| `start` | index ``k`` of the starting point (seed `1000 + k`) |
| `method` | `ProxBCD` or `ProxGrad` |
| `rho`, `alpha`, `epsilon` | ``\rho``, ``\alpha`` and the tolerance ``\varepsilon`` of the run |
| `crit0` | ``\rho\|d_\rho(x^0)\|`` |
| `status` | stopping status ([Algorithm 1 and the code](@ref code)) |
| `success` | `true` if `status = critical` and `crit_final ≤ ε(1 + 10⁻⁹)` |
| `crit_last` | ``\rho\|d^k\|`` at the last visit to Step 6 (`NaN` if there was none) |
| `crit_final` | ``\rho\|d_\rho(x)\|`` recomputed from scratch at the final point |
| `iterations`, `block_steps`, `full_steps` | accepted steps, block steps and steps along ``d^k`` |
| `evals`, `trials`, `backtracks` | points where ``F`` was evaluated, trial points, rejected trial points |
| `grad_calls`, `grad_coords` | partial gradient computations and coordinates computed |
| `sub_block`, `sub_full`, `sub_coords`, `sub_dual_iters` | block and full-space subproblems, sum of the dimensions, iterations of the dual solvers |
| `sub_max_gap`, `sub_inexact` | largest relative *gap* and number of inexact subproblems ([Subproblems](@ref subproblems)) |
| `repartitions` | redefinitions of the partition after a step along ``d^k`` |
| `refreshes` | recomputations of ``f`` from scratch |
| `grad_cost`, `eval_cost`, `work` | work of the gradients, of the evaluations and total |
| `grad_cost_all`, `work_all` | the same without the reuse of gradients of the separable class |
| `s6_noncrit`, `s6_big`, `s6_ratio_med`, `s6_ratio_max` | visits to Step 6 at a point that is not ``\varepsilon``-critical ([Design of the experiments](@ref design)) |
| `active_bounds` | coordinates of the final point at a bound of the box (0 without a box) |
| `F_drift` | largest relative difference between ``F`` updated incrementally and ``F`` recomputed at the final point |
| `F1`, `F2`, `F3` | ``F_j`` at the final point, recomputed from scratch (`NaN` beyond ``m``) |
| `elapsed` | wall-clock time of the run, in seconds (with one single-thread process per core, it is the CPU time of the run) |

## `.meta.txt`: provenance

One line when the part starts and another when it finishes (the lines accumulate if the part is
resumed):

```
part <i>/<N> started <date and time> commit <hash> dirty <no|yes> julia <version> cpu <architecture> threads <n> blas <n> host <machine> eps_rel <value> base <ProxBCDOptions(...)>
part <i>/<N> finished <date and time> wall <seconds> s
```

`dirty` is `yes` if there were uncommitted changes in `src/` or `experiments/` when the part
started. The analysis lists in the summary the machines, the *commits*, the `dirty` values and the
Julia versions found in the `.meta.txt` files of the round. In the files of the record round published
here, the fields `cpu`, `threads` and `host` were removed.
