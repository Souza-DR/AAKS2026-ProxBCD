# [Design of the experiments](@id design)

## The questions

The experiments answer four questions:

1. is the stopping test of Step 6 reached in practice, and with how many evaluations of ``F`` per
   iteration, as the [theorems](@ref guarantees) predict?
2. how often is Step 6 reached at a point that is not ``\varepsilon``-Pareto critical, and is
   this due to the situation described in [Blocks of variables](@ref blocks)?
3. how does the cost of ProxBCD compare with that of the same method without blocks, in each class
   of problems and for each version of ``h``?
4. does one of the methods systematically stop at points dominated by the final points of the other?

## The methods

- **`ProxBCD`**: Algorithm 1 with ``q = 20`` contiguous blocks of equal size. The number of blocks
  stays fixed; the blocks are visited in cyclic order, starting from the block following that of
  the last accepted step, and after each step along ``d^k`` the partition is redefined by the
  components of ``d^k`` ([Algorithm 1 and the code](@ref code)).
- **`ProxGrad`**: the same method with ``q = 1``, that is, the multiobjective proximal gradient
  method with the line search of Step 5 ([The method](@ref method)).

Both use the same parameters and the same implementation, so that the comparison isolates the effect
of the blocks: ``\rho = 1``, ``\alpha = 10^{-4}`` and the tolerance relative to the starting point

```math
\varepsilon = \min\bigl\{10^{-4}\,\rho\|d_\rho(x^0)\|,\ 0.999\bigr\}.
```

## The cost measure

The cost of a run is the **work**, in passes over the data: a full gradient of ``f`` and a full
evaluation of ``F`` count 1 each.

- A partial gradient in block ``\mathcal{B}_i`` counts the fraction of the data it uses: ``n_i/n``
  by default; in the ``\ell_p`` families, the fraction of the nonzero entries of the matrices
  ``A_j`` in the columns of the block.
- A trial point ``x^k + tU_is`` counts the same fraction, because the evaluation is incremental:
  only the data that the block touches are recomputed. The evaluation at ``x^0`` and each full
  recomputation of ``f`` (every 1000 accepted steps, to control rounding) count 1.

An iteration of the method with one block and unit step costs 2. The measure does not depend on the
machine, which makes the work limit (``5\cdot 10^4``) deterministic. CPU times are also
recorded.

In the separable class, a block step invalidates only the gradients of the coordinates that moved,
and the others are reused. The effect of this reuse is measured separately: the work without it
(`work_all` in the [result files](@ref files)) counts the gradient as if all of them were
recomputed after each step.

## Visits to Step 6

A visit to Step 6 at a point that is not ``\varepsilon``-Pareto critical is the case in which all
blocks fail the test of Step 3 without the point being approximately critical. With one objective
and separable ``h``, ``\|d^k\|^2 = \sum_i\|s_i\|^2``, and Step 6 is reached only with
``\rho\|d^k\| < \sqrt q\,\varepsilon``. Visits with ``\rho\|d^k\|\ge\sqrt q\,\varepsilon`` are
possible only with several objectives, and they are the signature of the phenomenon of
[Blocks of variables](@ref blocks). For each run, the number of these visits and the median and
maximum of the ratio ``\|d^k\|^2/\sum_i\|s_i\|^2`` over them are recorded.

## The comparison

A run is **solved** when it stops at Step 6 and ``\rho\|d_\rho(x)\|``, recomputed from scratch at
the final point, is at most ``\varepsilon(1 + 10^{-9})``. The unit of comparison is the
**instance** (configuration, size and data seed). The ratio of an instance is the geometric mean,
over the starting points solved by both methods, of ``\text{work}(\text{ProxBCD}) /
\text{work}(\text{ProxGrad})``. A group of instances reports the geometric mean of the ratios of its
instances, the smallest and the largest, and how many lie below and above 1 (below 1: ProxBCD
cheaper). Instances without a starting point solved by both methods are left out of the ratios and
appear only in the counts of solved runs. In the performance profiles [Dolan2002Benchmarking](@cite),
each pair (instance, starting point) is a problem, the cost is the work, and an unsolved run has
infinite cost.

The final points of the two methods from the same starting point are compared by Pareto
dominance.
