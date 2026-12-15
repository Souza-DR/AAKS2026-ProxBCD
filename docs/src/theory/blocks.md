# [Blocks of variables](@id blocks)

## Why blocks

Block coordinate descent methods update, at each iteration, only one block of the variables. When
computing the partial gradient of a block costs a fraction of the full gradient, an iteration costs
a fraction of an iteration of the full-space method. For this reason these methods are used in
large-scale problems [Wright2015Coordinate, Beck2013Convergence](@cite), including with Hölder
continuous gradients [Maia2025Randomized, Amaral2026Flexible](@cite). In multiobjective
optimization, [Calderon2026Block](@citet) propose a block method for smooth unconstrained problems
with Hölder continuous gradients, and [Tran2026Stochastic](@citet), a stochastic method that
alternates between objectives and blocks. ProxBCD handles the composite problem ``f + h``.

## Notation

``\mathcal{P} = \{\mathcal{B}_1,\dots,\mathcal{B}_q\}`` is a partition of ``\{1,\dots,n\}`` into
nonempty blocks, not necessarily of consecutive indices, with ``n_i = |\mathcal{B}_i|``.
``U_i\in\mathbb{R}^{n\times n_i}`` is formed by the columns of ``I_n`` indexed by
``\mathcal{B}_i``; thus ``U_i^\top U_i = I_{n_i}`` and ``\sum_i U_iU_i^\top = I_n``. For
``v\in\mathbb{R}^n``, ``v_{(i)} = U_i^\top v``, and the partial gradient of ``g`` in block ``i`` is
``\nabla_{(i)}g(x) = U_i^\top\nabla g(x)``.

!!! note "Definition (blockwise criticality)"
    ``x^*\in\operatorname{dom}F`` is **Pareto critical with respect to the block** ``\mathcal{B}_i``
    if
    ```math
    \max_{j\in\mathcal{J}} F_j'(x^*; U_is) \ge 0 \qquad\text{for all } s\in\mathbb{R}^{n_i},
    ```
    and **blockwise Pareto critical** if this holds for every block of the partition.

## Blockwise criticality does not imply Pareto criticality

With a single smooth objective and no constraints, a point that is critical in all blocks is
critical: the gradient vanishes in each block, hence it vanishes. With several objectives this no
longer holds, because each block may be critical with a different convex combination of the
objectives.

Let ``n = m = 2``, ``h\equiv 0``, the blocks ``\mathcal{B}_1 = \{1\}`` and ``\mathcal{B}_2 = \{2\}``,
and

```math
F_1(x) = \tfrac12(x_1+1)^2 + \tfrac12(x_2+1)^2, \qquad F_2(x) = \tfrac12(x_1-1)^2 + (x_2-1)^2 .
```

At ``x = 0``, ``\nabla F_1(0) = (1, 1)`` and ``\nabla F_2(0) = (-1, -2)``. Along
``d = se_1``, the directional derivatives of ``F_1`` and ``F_2`` are ``s`` and ``-s``; along
``d = se_2``, ``s`` and ``-2s``. In both cases one of them is nonnegative for every ``s``, and
``x = 0`` is blockwise Pareto critical. But ``d = (-3, 2)`` gives ``F_1'(0; d) = F_2'(0; d) = -1``,
and ``x = 0`` is not Pareto critical.

In this problem, every point of the box ``[-1, 1]^2`` is blockwise Pareto critical, because there
the partial derivatives of ``F_1`` and ``F_2`` with respect to each variable do not have the same
sign. The Pareto critical points form only the curve joining ``(-1,-1)`` to ``(1,1)``, the
minimizers of ``F_1`` and ``F_2``. A method that stops when all block steps are small may stop at
any point of the box.

For this reason [ProxBCD](@ref method) decides stopping with a step computed in the full space, and
uses this step as the search direction when it is not small.

The figure shows the iterates of ProxBCD with the blocks ``\{1\}`` and ``\{2\}`` (left) and of the
same method with a single block, in which every step is a full-space step (right), from the same
eight starting points to the final iterates, with ``\rho = 1``, ``\alpha = 10^{-4}`` and
``\varepsilon = 10^{-6}``. From outside the box, one or two block steps, parallel to the axes,
bring the iterate to the box. There the block steps are small, and all subsequent steps, up to 14
per run, are full-space steps.

```@raw html
<figure style="margin: 1.5em auto; max-width: 620px;">
  <img src="../assets/trajectories.svg" alt="Trajectories of ProxBCD with two blocks and with one block on the problem of this section" style="width: 100%;">
</figure>
```

The figure is drawn from `results/illustration_remark.tex`, written by
`experiments/illustration.jl` ([Running the experiments](@ref running)).
