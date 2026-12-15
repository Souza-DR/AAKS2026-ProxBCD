# [The problem](@id problem)

## Formulation

The problem is

```math
\min_{x\in\mathbb{R}^n} F(x), \qquad F(x) = \bigl(F_1(x),\dots,F_m(x)\bigr), \qquad F_j = f_j + h_j,\quad j\in\mathcal{J} = \{1,\dots,m\},
```

where each ``f_j:\mathbb{R}^n\to\mathbb{R}`` is continuously differentiable and

```math
h_j = \tilde h_j + \delta_{\mathcal{C}}, \qquad j\in\mathcal{J},
```

with ``\tilde h_j:\mathbb{R}^n\to\mathbb{R}`` convex and finite, ``\mathcal{C}\subseteq\mathbb{R}^n``
nonempty, closed and convex, the same for all objectives, and ``\delta_{\mathcal{C}}`` its indicator
function (``0`` on ``\mathcal{C}``, ``+\infty`` outside). Each ``h_j`` is proper, convex and lower
semicontinuous, but not necessarily differentiable, and

```math
\operatorname{dom}F = \{x\in\mathbb{R}^n : F_j(x) < +\infty \text{ for all } j\in\mathcal{J}\} = \mathcal{C}.
```

With ``\mathcal{C} = \mathbb{R}^n`` the problem is unconstrained; with ``\tilde h_j \equiv 0`` it is
the problem with convex constraints

```math
\min_{x\in\mathcal{C}} \bigl(f_1(x),\dots,f_m(x)\bigr).
```

## Where the nonsmooth part comes from

One example is robust optimization [Tanabe2019Proximal; Section 5.2](@cite), [Chen2019Optimality](@cite).

### The problem under uncertainty

Suppose that each objective depends on a parameter ``z_j\in\mathbb{R}^n`` that is not known
exactly, but that belongs to a known nonempty set ``\mathcal{Z}_j``, the **uncertainty set**:

```math
\min_{x\in\mathcal{C}}\ \bigl(f_1(x) + \hat h_1(x, z_1),\ \dots,\ f_m(x) + \hat h_m(x, z_m)\bigr).
```

Since ``z_j`` is unknown, this problem is not well defined. The **robust counterpart** evaluates
each objective in the worst case, that is, at the ``z_j\in\mathcal{Z}_j`` that increases it the
most:

```math
\min_{x\in\mathcal{C}}\ \Bigl(f_1(x) + \sup_{z\in\mathcal{Z}_1}\hat h_1(x, z),\ \dots,\ f_m(x) + \sup_{z\in\mathcal{Z}_m}\hat h_m(x, z)\Bigr).
```

With

```math
h_j(x) = \sup_{z\in\mathcal{Z}_j}\hat h_j(x, z) + \delta_{\mathcal{C}}(x),
```

the robust counterpart has the form ``F = f + h``.

### Why ``h_j`` is convex

Suppose that ``\hat h_j(\cdot, z)`` is convex for each ``z\in\mathcal{Z}_j``, and let
``g(x) = \sup_{z\in\mathcal{Z}_j}\hat h_j(x, z)``. For ``x, y\in\mathbb{R}^n``,
``\lambda\in[0,1]`` and ``z\in\mathcal{Z}_j``,

```math
\hat h_j\bigl(\lambda x + (1-\lambda)y, z\bigr) \le \lambda\hat h_j(x, z) + (1-\lambda)\hat h_j(y, z) \le \lambda g(x) + (1-\lambda)g(y).
```

The right-hand side does not depend on ``z``; taking the supremum over ``z`` on the left-hand side,
``g(\lambda x + (1-\lambda)y)\le\lambda g(x) + (1-\lambda)g(y)``. Hence ``g`` is convex: the
supremum of a family of convex functions is convex. The smooth part ``f_j`` does not change, and
the uncertainty only adds a convex, possibly nonsmooth, term to each objective.

### An uncertain linear cost with box uncertainty

A simple case is that of a linear term with uncertain coefficients,

```math
\hat h_j(x, z) = \langle x, z\rangle = \sum_{l=1}^n x_lz_l ,
```

where ``z_j`` is the perturbation of a cost vector; the nominal part of the cost stays in ``f_j``.
Under **box uncertainty**, each coefficient may deviate from its nominal value by up to
``\delta_j > 0``, independently of the others:

```math
\mathcal{Z}_j = \{z\in\mathbb{R}^n : \lvert z_l\rvert\le\delta_j,\ l = 1,\dots,n\} = \{z : \|z\|_\infty\le\delta_j\}.
```

Since the constraint on ``z`` is coordinatewise, the supremum splits into a sum of ``n``
one-variable problems:

```math
\sup_{\|z\|_\infty\le\delta_j}\ \sum_{l=1}^n x_lz_l = \sum_{l=1}^n\ \sup_{\lvert z_l\rvert\le\delta_j} x_lz_l .
```

In each term, ``z_l\mapsto x_lz_l`` is linear on the interval ``[-\delta_j, \delta_j]`` and attains
its maximum at an endpoint: at ``z_l = \delta_j`` if ``x_l > 0``, at ``z_l = -\delta_j`` if
``x_l < 0``, and at any point if ``x_l = 0``. The maximum value is ``\delta_j\lvert x_l\rvert``.
Summing,

```math
\sup_{\|z\|_\infty\le\delta_j}\langle x, z\rangle = \delta_j\sum_{l=1}^n\lvert x_l\rvert = \delta_j\|x\|_1 ,
```

and the worst case is ``z = \delta_j\operatorname{sign}(x)``: each coefficient moves in the
direction that increases the cost. This computation is a particular case of a general fact: for a
norm ``\|\cdot\|`` and its dual norm ``\|\cdot\|_*``,
``\sup_{\|z\|\le\delta}\langle x, z\rangle = \delta\|x\|_*``, and the dual norm of ``\ell_\infty``
is ``\ell_1``. With uncertainty in a Euclidean ball, for example, the term would be
``\delta_j\|x\|_2``.

### What results

The robust counterpart is the composite problem with

```math
h_j(x) = \delta_j\|x\|_1 + \delta_{\mathcal{C}}(x),
```

an ``\ell_1`` term with a different weight in each objective, because each objective has its own
uncertainty level ``\delta_j``. ``h_j`` is not differentiable at points with some zero coordinate.
When ``\mathcal{C}`` is ``\mathbb{R}^n`` or a box, ``h_j`` is separable: ``h_j(x + U_is) - h_j(x)``
depends only on the coordinates of the block ``\mathcal{B}_i``, and the subproblem of a block
involves only the variables of the block ([Blocks of variables](@ref blocks)). This is the version
V2l1 of the [test problems](@ref test-problems), with ``\delta_j = \mu_j``.

## Solution

In general no point minimizes all the objectives simultaneously. For ``u, v\in\mathbb{R}^m``,
``v\le u`` means ``v_j\le u_j`` for all ``j``, and ``v < u``, ``v_j < u_j`` for all ``j``.

!!! note "Definition (Pareto optimality)"
    ``x^*\in\operatorname{dom}F`` is **Pareto optimal** if there is no ``x\in\operatorname{dom}F``
    with ``F(x)\le F(x^*)`` and ``F(x)\ne F(x^*)``, and **weakly Pareto optimal** if there is no
    ``x\in\operatorname{dom}F`` with ``F(x) < F(x^*)``.

Descent methods seek a first-order necessary condition. With
``F_j'(x;d) = \lim_{t\searrow 0}\bigl(F_j(x+td) - F_j(x)\bigr)/t`` the directional derivative:

!!! note "Definition (Pareto criticality)"
    ``x^*\in\operatorname{dom}F`` is **Pareto critical** if
    ```math
    \max_{j\in\mathcal{J}} F_j'(x^*; d) \ge 0 \qquad\text{for all } d\in\mathbb{R}^n,
    ```
    that is, if no direction decreases all the objectives simultaneously.

Every weakly Pareto optimal point is Pareto critical. If every ``F_j`` is convex, every Pareto
critical point is weakly Pareto optimal, and if every ``F_j`` is strictly convex, it is Pareto
optimal [Tanabe2019Proximal; Lemma 2.2](@cite).

## The smoothness assumption

The analysis of the method assumes that the gradients of the smooth parts are Hölder continuous,
which includes the Lipschitz case (``\beta_j = 1``).

!!! note "Assumption (Hölder)"
    For each ``j\in\mathcal{J}`` there exist ``L_j > 0`` and ``\beta_j\in(0,1]`` such that
    ```math
    f_j(y) \le f_j(x) + \langle\nabla f_j(x), y - x\rangle + \frac{L_j}{1+\beta_j}\|y - x\|^{1+\beta_j}
    \qquad\text{for all } x, y\in\mathbb{R}^n.
    ```

The assumption holds if ``\|\nabla f_j(y) - \nabla f_j(x)\|\le L_j\|y - x\|^{\beta_j}`` for all
``x, y`` [Yashtini2016Global; Lemma 1](@cite). An example with ``\beta_j < 1`` is
``f(x) = \frac1p\|Ax - b\|_p^p`` with ``p\in(1,2)``, whose gradient is ``(p-1)``-Hölder continuous.

The analysis uses the assumption only between an iterate ``x^k`` and the points ``x^k + tv^k``,
``t\in(0,1]``, of the segment up to the next step. Hence it suffices that it hold on a convex set
containing these points. With ``\beta_j < 1``, a quadratic whose Hessian has a positive eigenvalue
does not satisfy the assumption on all of ``\mathbb{R}^n``, but satisfies it on every convex set of
diameter ``D``, with a constant that depends on ``D``. When ``\mathcal{C}`` is bounded, the iterates
and these segments stay in ``\mathcal{C}``, and ``D`` can be the diameter of ``\mathcal{C}``.
