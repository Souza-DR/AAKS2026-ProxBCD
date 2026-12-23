# ProxBCD

ProxBCD is a block coordinate descent method for the composite multiobjective problem

```math
\min_{x\in\mathbb{R}^n} F(x) = \bigl(f_1(x) + h_1(x),\ \dots,\ f_m(x) + h_m(x)\bigr),
```

where each ``f_j`` is differentiable with Hölder continuous gradient and each ``h_j`` is convex,
possibly nonsmooth and extended-valued; convex constraints enter ``h_j`` as the indicator function
of a set. The method takes steps in blocks of variables, each of which decreases all the objectives
simultaneously. Since, with several objectives, a point that is critical in every block is not
necessarily Pareto critical, stopping is decided by a full-space step, which also serves as a
search direction. The method finds an ``\varepsilon``-Pareto critical point in
``O(\varepsilon^{-(1+\beta)/\beta})`` iterations and evaluations of ``F``, where ``\beta`` is the
smallest Hölder exponent of the gradients.

This repository contains the Julia implementation of the method, the test problems, the scripts of
the numerical experiments of the article and the results of all runs.

!!! tip "In a hurry?"
    The [Quick start](@ref quickstart) sets up the environment and solves a problem in a few lines.
    To reproduce the numbers of the article, go to [Running the experiments](@ref running).

## Contents

**Theory**

- [The problem](@ref problem): formulation, Pareto optimality and criticality, the Hölder
  assumption and one source of the nonsmooth part (robust optimization).
- [Blocks of variables](@ref blocks): why blocks, and why blockwise criticality does not imply
  Pareto criticality.
- [The method](@ref method): the subproblems, approximate criticality and Algorithm 1.
- [Guarantees](@ref guarantees): well-definedness and complexity in iterations and in evaluations
  of ``F``.
- [Subproblems](@ref subproblems): the dual formulation and the solvers.

**Experiments**

- [Test problems](@ref test-problems): the families and the versions of ``h``.
- [Design of the experiments](@ref design): the questions, the methods compared and the cost
  measure.
- [Numbers of the article](@ref paper) and [Results](results.md).

**Usage and reproduction**

- [Quick start](@ref quickstart), [Algorithm 1 and the code](@ref code),
  [Running the experiments](@ref running), [Result files](@ref files).
- [API reference](api.md) and [References](references.md).

## Repository contents

| Folder | What it holds |
| ---: | :--- |
| `src/` | the `ProxBCD` module: convex term ``h``, subproblems, test problems, the algorithm and the experiment runner |
| `test/` | tests of the code in `src/` |
| `experiments/` | scripts that run the record round of the article, analyze the results and generate the illustration in ``\mathbb{R}^2`` and the figure of the final points on the Pareto fronts |
| `results/` | the files produced by these scripts |
| `docs/` | this documentation |

## Citation

If you use this code or its results, please cite the article (also in `CITATION.cff` at the root of
the repository):

V. S. Amaral, P. B. Assunção, E. H. M. Krulikovski and D. R. Souza. *A Proximal Block Coordinate
Descent Method for Composite Multiobjective Optimization in the Hölder Setting*. arXiv:2612.21058,
2026. [doi:10.48550/arXiv.2612.21058](https://doi.org/10.48550/arXiv.2612.21058)

```bibtex
@misc{Amaral2026Proximal,
  title         = {A Proximal Block Coordinate Descent Method for Composite Multiobjective
                   Optimization in the H{\"o}lder Setting},
  author        = {Amaral, V. S. and Assun{\c{c}}{\~a}o, P. B. and Krulikovski, E. H. M. and
                   Souza, D. R.},
  year          = {2026},
  eprint        = {2612.21058},
  archivePrefix = {arXiv},
  primaryClass  = {math.OC},
  doi           = {10.48550/arXiv.2612.21058},
}
```
