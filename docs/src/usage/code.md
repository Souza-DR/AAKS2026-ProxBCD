# [Algorithm 1 and the code](@id code)

[Algorithm 1](@ref method) is in [`proxbcd`](@ref) (`src/solver.jl`); the subproblems, in
[`solve_subproblem`](@ref) ([Subproblems](@ref subproblems)). This page says where each step is
in the code and which choices the implementation makes where the algorithm leaves freedom.

## The steps

| Step of the article | What it does | In the code |
| :---: | :--- | :--- |
| Data | ``x^0 \in \operatorname{dom} F``, ``\varepsilon``, ``\alpha``, ``\rho``, partition; ``t_{-1} = 1/2`` | arguments `x0`, `blocks` and `options` of `proxbcd`; `tprev = 1.0`, so that the first step tried is ``\min\{1, 2t_{-1}\} = 1`` |
| 1 and 2 | ``\Omega = \{1,\dots,q\}``; choice of ``i \in \Omega`` | `cyclic_order()`: cyclic order of the blocks, starting from the block after the one of the last accepted step (the blocks are ordered by their smallest coordinate) |
| 3 | ``s^k_{(i)} = s_i(x^k;\rho)``; if ``\rho\|s^k_{(i)}\| \ge \varepsilon``, go to Step 5 | `subproblem(idx, false)` and the test `ρ * norm(sol.s) >= ε` in the main loop |
| 4 | ``\Omega \leftarrow \Omega\setminus\{i\}``; if empty, Step 6 | the loop `for i in cyclic_order()` moves on to the next block; if none passes the test, it leaves the loop |
| 5 | Armijo search from ``\bar t_k = \min\{1, 2t_{k-1}\}``, dividing by 2, with the test ``F_j(x^k + tv^k) \le F_j(x^k) + \alpha t\theta_k`` for all ``j`` | `armijo!` and `first_trial()`; ``\theta_k`` is `sol.theta`, returned by the subproblem; after the step, `after_accept!` |
| 6 | ``d^k = d_\rho(x^k)``; stop if ``\rho\|d^k\| \le \varepsilon``; otherwise, step along ``d^k`` (Step 5) and the partition may be redefined | `subproblem(collect(1:n), true)`, the test `crit <= ε`, `armijo!` over all coordinates and `repartition!` |

``t_{k-1}`` is the last accepted step, whether a block step or a step along ``d^k``.

## The partition

The initial partition is given by the user; in the experiments, ``q = 20`` contiguous blocks of
equal size ([`even_partition`](@ref)). After each step along ``d^k``, `repartition!` redefines
the blocks keeping ``q``: the indices ``l`` are sorted by decreasing ``|d^k_l|`` (ties by index)
and the list is cut into ``q`` consecutive groups with ``\lceil n/q\rceil`` or
``\lfloor n/q\rfloor`` indices; the cyclic order restarts at the block that contains the index of
the largest ``|d^k_l|``. With ``q = 1`` nothing changes.

## With one block

With `blocks = [collect(1:n)]` (``q = 1``) the method is the multiobjective proximal gradient
method, the `ProxGrad` of the experiments. The tests check that the iterates coincide with a
direct implementation of that method (`test/runtests.jl`).

## What the implementation adds

None of this changes the iterates:

- **Stored gradients.** The partial gradient of each coordinate is stored while it is valid at
  the current point; Step 6 reuses the gradients computed in the blocks. With ``f`` separable
  ([`separable`](@ref)), a step invalidates only the gradients of the coordinates that moved
  (option `grad_cache`).
- **Incremental evaluation.** ``F(x^k + tU_is) - F(x^k)`` is computed only over the data that the
  block touches ([`trial!`](@ref)); every `refresh_every = 1000` accepted steps, ``f`` is
  recomputed from scratch, to control rounding.
- **Trial point in the box.** The trial point is projected onto the box of ``h``, which only
  removes rounding outside ``\operatorname{dom} h``.

## Parameters

[`ProxBCDOptions`](@ref): `epsilon` (``\varepsilon``), `alpha` (``\alpha``), `rho` (``\rho``) and
the limits `max_iter`, `max_evals`, `max_work`, `max_time`, `max_backtracks`. The values of the
experiments are in [Design of the experiments](@ref design) and in
[Running the experiments](@ref running).

## Stopping and status

| `status` | When |
| ---: | :--- |
| `:critical` | Step 6 with ``\rho\|d_\rho(x^k)\| \le \varepsilon`` |
| `:max_work` | `work ≥ max_work` |
| `:max_iter`, `:max_evals`, `:max_time` | the other limits of [`ProxBCDOptions`](@ref) |
| `:linesearch` | the search of Step 5 did not accept a step within `max_backtracks` reductions |

The limits are tested before each iteration and before each trial point. By the
[line search lemma](@ref guarantees), `:linesearch` can only occur because of rounding errors.
[`criticality`](@ref) recomputes ``\rho\|d_\rho(x)\|`` from scratch at any point.

## Counters

[`ProxBCDResult`](@ref) holds, besides the final point and the status:

- work ([Design of the experiments](@ref design)): `grad_cost` (sum, over the partial gradients
  computed, of [`cost`](@ref)`(P, idx)`), `eval_cost` (1 per evaluation at ``x^0`` and per full
  recomputation of ``f``, `cost(P, idx)` per trial point in a block `idx`),
  `work = grad_cost + eval_cost`, and `grad_cost_all`, the cost of the gradients without reuse
  (equal to `grad_cost` in the non-separable families);
- steps and evaluations: `iterations`, `block_steps`, `full_steps`, `evals = 1 + trials + refreshes`,
  `trials = iterations + backtracks`, `grad_calls`, `grad_coords`;
- subproblems: `sub_block`, `sub_full`, `sub_coords`, `sub_dual_iters`, `sub_max_gap`,
  `sub_inexact`;
- Step 6: `s6_noncrit`, `s6_big`, `s6_ratio_med`, `s6_ratio_max`.


## A new problem

The smooth part ``f = (f_1,\dots,f_m)`` is a subtype of [`SmoothPart`](@ref ProxBCD.SmoothPart)
that stores the data of its current point (residuals, sums), so that a partial gradient and a
trial point in a block cost only the part of the data that the block touches. A new problem
implements [`nobj`](@ref), [`nvar`](@ref), [`reset!`](@ref), [`jac`](@ref), [`trial!`](@ref),
[`accept!`](@ref), [`fvalues`](@ref) and [`holder`](@ref), and, optionally, [`cost`](@ref) and
[`separable`](@ref). The convex part is an [`HTerm`](@ref):
``h_j(x) = \mu_j\|x\|_1 + \delta_{[l,u]}(x)``.
