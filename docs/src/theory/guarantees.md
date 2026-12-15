# [Guarantees](@id guarantees)

The results on this page assume the [Hölder assumption](@ref problem) and are proved in the
article. None of them requires the method to know the constants ``L_j`` or the exponents
``\beta_j``: the step length comes from the Armijo line search.

## The step and the line search

!!! note "Lemma (Armijo line search)"
    If ``v^k`` is defined in Step 3 or in Step 6, so that ``\rho\|v^k\|\ge\varepsilon``, then
    ``\theta_k\le-\rho\|v^k\|^2 < 0``, and the Armijo test of Step 5 holds for every
    ``t\in(0,1]`` such that
    ```math
    t^{\beta_j}\le\frac{(1-\alpha)(1+\beta_j)\,\rho\,\|v^k\|^{1-\beta_j}}{L_j}, \qquad j\in\mathcal{J}.
    ```
    In particular, Step 5 terminates after a finite number of reductions of ``t``, and
    ```math
    t_k\ge\min\Bigl\{\bar t_k,\ \frac12\min_{j\in\mathcal{J}}\Bigl(\frac{(1-\alpha)(1+\beta_j)\,\rho\,\|v^k\|^{1-\beta_j}}{L_j}\Bigr)^{1/\beta_j}\Bigr\}.
    ```

!!! note "Theorem (well-definedness)"
    Algorithm 1 is well defined and:
    1. every iterate belongs to ``\operatorname{dom}F``, and the subproblems of Steps 3 and 6 have
       a unique solution;
    2. Step 5 terminates after a finite number of reductions of ``t``, and
       ``F_j(x^{k+1}) < F_j(x^k)`` for every ``j``;
    3. from each iterate, the algorithm stops or computes ``x^{k+1}`` after solving at most
       ``q`` subproblems in Step 3 and at most one in Step 6;
    4. if the algorithm stops at ``x^k``, then ``x^k`` is ``\varepsilon``-Pareto critical.

## Complexity

To bound the number of iterations, it suffices that one of the objectives be bounded below.

!!! note "Assumption (lower boundedness)"
    There exist ``j_0\in\mathcal{J}`` and ``F^{\mathrm{low}}_{j_0}\in\mathbb{R}`` such that
    ``F_{j_0}(x)\ge F^{\mathrm{low}}_{j_0}`` for every ``x\in\operatorname{dom}F``.

Let ``\beta = \min_j\beta_j``, ``c_j = (1-\alpha)(1+\beta_j)/L_j`` and

```math
c = \alpha\min\Bigl\{\frac1\rho,\ \frac12\min_{j\in\mathcal{J}}c_j^{1/\beta_j}\Bigr\}.
```

Every accepted step decreases each objective by at least ``c\,\varepsilon^{(1+\beta)/\beta}``.

!!! note "Theorem (iterations)"
    Under both assumptions, Algorithm 1 stops at an ``\varepsilon``-Pareto critical point after at
    most
    ```math
    \Bigl\lfloor\frac{F_{j_0}(x^0) - F^{\mathrm{low}}_{j_0}}{c}\,\varepsilon^{-(1+\beta)/\beta}\Bigr\rfloor
    ```
    iterations.

!!! note "Theorem (evaluations of F)"
    Under the same assumptions, let ``N_e = \bigl(F_{j_0}(x^0) - F^{\mathrm{low}}_{j_0}\bigr)\varepsilon^{-(1+\beta)/\beta}/c`` and
    ```math
    t_{\min} = \min\Bigl\{1,\ \frac12\min_{j\in\mathcal{J}}\Bigl(\frac{(1-\alpha)(1+\beta_j)\,\rho^{\beta_j}\,\varepsilon^{1-\beta_j}}{L_j}\Bigr)^{1/\beta_j}\Bigr\}.
    ```
    Algorithm 1 evaluates ``F`` at most ``2N_e + \log_2(1/t_{\min}) + 1`` times, including the
    evaluation at ``x^0``. An evaluation of ``F`` is the computation of ``F_1(x),\dots,F_m(x)`` at a
    point.

In the Lipschitz case (``\beta_j = 1`` for every ``j``), ``t_{\min}`` does not depend on
``\varepsilon``; in the other cases, ``\log_2(1/t_{\min})`` is of the order of
``\log(1/\varepsilon)``. In both cases this term is added to ``2N_e``, and the number of evaluations
is of the order of ``\varepsilon^{-(1+\beta)/\beta}``, like that of iterations. This follows from
the line search starting at ``\bar t_k = \min\{1, 2t_{k-1}\}``: if it started at 1 at each
iteration, each iteration could require up to ``\lfloor\log_2(1/t_{\min})\rfloor + 1``
evaluations, and this factor would multiply ``N_e``.

The order ``\varepsilon^{-(1+\beta)/\beta}`` is that of first-order methods under Hölder continuous
gradients, scalar and multiobjective [Amaral2026Flexible, Calderon2022HighOrder, Amaral2025PartiallyDerivativeFree](@cite).
In the Lipschitz case it is ``\varepsilon^{-2}``, the one that follows from the rate of the
multiobjective proximal gradient method [Tanabe2023Rates](@cite).

## What the blocks change

Both theorems hold for every partition, including ``q = 1``: the blocks do not change the
worst-case order. The difference lies in the constants. The proof of the lemma uses the Hölder
assumption only along ``v^k``; in a block step, it suffices that, for each ``j``,

```math
f_j(x + U_is)\le f_j(x) + \langle\nabla_{(i)}f_j(x), s\rangle + \frac{L_{j,i}}{1+\beta_{j,i}}\|s\|^{1+\beta_{j,i}}, \qquad x\in\mathbb{R}^n,\ s\in\mathbb{R}^{n_i}.
```

The global assumption implies this one with ``L_{j,i} = L_j`` and ``\beta_{j,i} = \beta_j``, but the
block constants ``L_{j,i}`` can be much smaller than ``L_j``, and the lower bound on the step of a
block depends only on them. Moreover, a block step uses only the partial gradients
``\nabla_{(i)}f_j(x^k)``, whose cost is typically the fraction ``n_i/n`` of the full gradient. These
facts suggest that block steps may be advantageous when the smoothness of the objectives varies
greatly across blocks, but they do not prove it: since the choice of the block in Step 2 is
arbitrary, the bound of the theorem must account for the worst block. The
[experiments](@ref design) measure this difference.
