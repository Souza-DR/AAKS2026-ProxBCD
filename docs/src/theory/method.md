# [The method](@id method)

## The subproblems

For ``x\in\operatorname{dom}F``, ``\rho > 0`` and a block ``\mathcal{B}_i``, the **block step**
``s_i(x;\rho)\in\mathbb{R}^{n_i}`` and the **full-space step** ``d_\rho(x)\in\mathbb{R}^n`` are the
solutions of

```math
\min_{s\in\mathbb{R}^{n_i}}\ \max_{j\in\mathcal{J}}\bigl\{\langle\nabla_{(i)}f_j(x), s\rangle + h_j(x + U_is) - h_j(x)\bigr\} + \frac{\rho}{2}\|s\|^2
```

and

```math
\min_{d\in\mathbb{R}^n}\ \max_{j\in\mathcal{J}}\bigl\{\langle\nabla f_j(x), d\rangle + h_j(x + d) - h_j(x)\bigr\} + \frac{\rho}{2}\|d\|^2 .
```

Each term of the maximum is a model of ``F_j(x + d) - F_j(x)``: the smooth part linearized and the
convex part exact. Minimizing the maximum of the models seeks a direction that decreases all the
objectives simultaneously. Both objective functions are proper, lower semicontinuous and
``\rho``-strongly convex, and the solutions exist and are unique. The second problem is the
subproblem of the multiobjective proximal gradient method [Tanabe2019Proximal; Section 3](@cite),
and the first is its restriction to the variables of the block. For every ``\rho > 0``:

- ``x`` is Pareto critical if and only if ``d_\rho(x) = 0`` [Tanabe2019Proximal; Lemma 3.2](@cite);
- ``x`` is Pareto critical with respect to ``\mathcal{B}_i`` if and only if ``s_i(x;\rho) = 0``.

The [subproblems page](@ref subproblems) shows how they are solved.

## Approximate criticality

!!! note "Definition (approximate criticality)"
    Given ``\varepsilon\ge 0`` and ``\rho > 0``, ``x\in\operatorname{dom}F`` is
    **``\varepsilon``-Pareto critical** if ``\rho\|d_\rho(x)\|\le\varepsilon``.

In the smooth unconstrained case (``\tilde h_j\equiv 0``, ``\mathcal{C} = \mathbb{R}^n``),
``d_\rho(x) = d_1(x)/\rho``, where ``d_1(x)`` is the multiobjective steepest descent direction
[Fliege2000Steepest; Section 3](@cite). The measure ``\rho\|d_\rho(x)\| = \|d_1(x)\|`` does not
depend on ``\rho``, and ``d_1(x) = -\sum_j\lambda_j\nabla f_j(x)`` for some ``\lambda`` in the unit
simplex [Fliege2019Complexity; Section 2](@cite).

In the composite case, the measure gives a certificate in terms of subdifferentials, at the point
``x + d_\rho(x)``:

!!! note "Proposition (certificate)"
    Suppose that ``\|\nabla f_j(z) - \nabla f_j(w)\|\le L_j\|z - w\|^{\beta_j}`` for all ``z, w`` and
    all ``j``. Let ``x\in\operatorname{dom}F``, ``d = d_\rho(x)`` and ``y = x + d``. Then
    ``y\in\operatorname{dom}F`` and there exists ``\gamma`` in the unit simplex of ``\mathbb{R}^m``
    with
    ```math
    \operatorname{dist}\Bigl(0,\ \sum_{j\in\mathcal{J}}\gamma_j\bigl(\nabla f_j(y) + \partial h_j(y)\bigr)\Bigr) \le \rho\|d\| + \max_{j\in\mathcal{J}} L_j\|d\|^{\beta_j}.
    ```
    If ``x`` is ``\varepsilon``-Pareto critical, the right-hand side is at most
    ``\varepsilon + \max_j L_j(\varepsilon/\rho)^{\beta_j}``.

When some ``\beta_j < 1``, the term ``\max_j L_j(\varepsilon/\rho)^{\beta_j}`` dominates for small
``\varepsilon``: the test ``\rho\|d_\rho(x)\|\le\varepsilon`` certifies criticality in terms of
subdifferentials with a tolerance of order ``\varepsilon^\beta``, ``\beta = \min_j\beta_j``. The
constants ``L_j`` serve only to choose ``\varepsilon``; the method does not use them.

## The algorithm

!!! note "Algorithm 1 (ProxBCD)"
    **Input:** ``x^0\in\operatorname{dom}F``, ``\varepsilon\in(0,1)``, ``\alpha\in(0,1)``,
    ``\rho > 0`` and a partition ``\mathcal{P} = \{\mathcal{B}_1,\dots,\mathcal{B}_q\}`` of
    ``\{1,\dots,n\}``. Set ``k\leftarrow 0`` and ``t_{-1}\leftarrow\frac12``.

    **Step 1.** ``\Omega\leftarrow\{1,\dots,q\}``.

    **Step 2.** Choose ``i\in\Omega``.

    **Step 3.** Compute ``s^k_{(i)} = s_i(x^k;\rho)``. If ``\rho\|s^k_{(i)}\|\ge\varepsilon``, set
    ``v^k = U_is^k_{(i)}`` and go to Step 5.

    **Step 4.** ``\Omega\leftarrow\Omega\setminus\{i\}``. If ``\Omega = \emptyset``, go to Step 6;
    otherwise, return to Step 2.

    **Step 5.** Compute
    ``\theta_k = \max_{j}\bigl\{\langle\nabla f_j(x^k), v^k\rangle + h_j(x^k + v^k) - h_j(x^k)\bigr\}``,
    set ``\bar t_k = \min\{1, 2t_{k-1}\}`` and take ``t_k`` as the largest
    ``t\in\{\bar t_k, \bar t_k/2, \bar t_k/4,\dots\}`` such that
    ```math
    F_j(x^k + tv^k)\le F_j(x^k) + \alpha t\theta_k \qquad\text{for all } j\in\mathcal{J}.
    ```
    Set ``x^{k+1} = x^k + t_kv^k``. If ``v^k = d^k``, the partition may be redefined, possibly
    with a different ``q``. Set ``k\leftarrow k+1`` and go to Step 1.

    **Step 6.** Compute ``d^k = d_\rho(x^k)``. If ``\rho\|d^k\|\le\varepsilon``, stop:
    ``x^k`` is ``\varepsilon``-Pareto critical. Otherwise, set ``v^k = d^k`` and go to Step 5.

The method takes block steps as long as some block passes the test of Step 3. When all blocks fail
at the same point, which, [as seen](@ref blocks), does not imply approximate criticality, it
computes ``d^k``: if ``d^k`` is small, it stops; otherwise, it takes a step along ``d^k`` and
returns to the blocks. The Armijo test of Step 5 requires a sufficient decrease of all the
objectives. The line search starts at ``\bar t_k = \min\{1, 2t_{k-1}\}``, and not at 1: this is
what keeps the number of evaluations of ``F`` of the same order as the number of iterations
([Guarantees](@ref guarantees)).

The choice of the block in Step 2 and the redefinition of the partition in Step 5 are free: the
analysis uses only ``\rho\|v^k\|\ge\varepsilon`` at every accepted step and the global smoothness
constants. The choices of the implementation used in the experiments (cyclic order, partition
redefined by the components of ``d^k``) are in [Algorithm 1 and the code](@ref code).

## One block: the proximal gradient method

With ``q = 1``, ``U_1 = I_n`` and ``s_1(x^k;\rho) = d_\rho(x^k)``. Step 6 is reached only when
``\rho\|d_\rho(x^k)\| < \varepsilon``, and then the method stops. The method reduces to the
multiobjective proximal gradient method of [Tanabe2019Proximal](@citet) with the line search of
Step 5. The experiments compare ProxBCD with this method, called `ProxGrad`.
