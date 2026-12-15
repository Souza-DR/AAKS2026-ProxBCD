# [Subproblems](@id subproblems)

[`solve_subproblem`](@ref) (`src/subproblem.jl`) solves the block subproblem and the full-space
subproblem, which have the same form when ``h`` is separable. Every ``h_j`` of the test problems is
of the form ``h_j(x) = \mu_j\|x\|_1 + \delta_{[l,u]}(x)`` ([`HTerm`](@ref)), separable.

## The dual problem

With ``g_j`` the partial gradient of ``f_j`` in the block and
``\ell_j(s) = \langle g_j, s\rangle + h_j(x + U s) - h_j(x)``, the subproblem is

```math
\min_s \psi(s) = \max_{j} \ell_j(s) + \frac{\rho}{2}\|s\|^2 .
```

By Sion's minimax theorem, it is equivalent to ``\max_{\gamma\in\Delta}\varphi(\gamma)``, where
``\Delta`` is the unit simplex and
``\varphi(\gamma) = \min_s \sum_j \gamma_j\ell_j(s) + \frac{\rho}{2}\|s\|^2``. For fixed ``\gamma``,
the inner minimizer has a closed form:

```math
s(\gamma) = \operatorname{clamp}\bigl(\operatorname{soft}(x_I - v/\rho,\, w/\rho),\, l_I,\, u_I\bigr) - x_I,
\qquad v = G^\top\gamma,\quad w = \sum_j \gamma_j\mu_j,
```

that is, soft-thresholding with weight ``w/\rho`` followed by the projection onto the box;
with ``h \equiv 0``, ``s(\gamma) = -v/\rho``. The function ``\varphi`` is concave and
differentiable, with ``\nabla\varphi(\gamma) = \ell(s(\gamma))``.

## The solvers

| Case | Method |
| ---: | :--- |
| ``m = 1`` | closed form (``\gamma = 1``) |
| ``m = 2``, ``h \equiv 0`` | minimum-norm element of the convex hull of the two gradients, closed form ([`min_norm_weights`](@ref)) |
| ``m = 2``, with ``h`` | bisection on ``\gamma_1``: the derivative ``\ell_1 - \ell_2`` of ``\varphi`` along the simplex is nonincreasing |
| ``m \ge 3`` | active-set Newton: in each pattern (coordinates fixed at the box or set to zero by the thresholding, and signs of the free ones) ``\varphi`` is a concave quadratic, maximized exactly on the simplex by enumeration of the supports; the step toward this maximizer is followed by an exact line search. If the method stops on an edge of the simplex above the tolerance, a bisection on that edge refines the solution |

## Stopping and accuracy

The duality *gap* at ``\gamma``,

```math
\operatorname{gap}(\gamma) = \psi(s(\gamma)) - \varphi(\gamma) = \max_j \ell_j(s(\gamma)) - \sum_j\gamma_j\ell_j(s(\gamma)) \ge 0,
```

bounds the error of the step: ``\frac{\rho}{2}\|s(\gamma) - s^*\|^2 \le \operatorname{gap}(\gamma)``.
The iterative solvers stop when the *gap* is at most
``\max\{\texttt{tol}\cdot\max(\frac{\rho}{2}\|s\|^2, |\theta|),\ 4\,\texttt{floor}\}``, with
`tol = 1e-12` and `floor` the rounding level of the *gap* ([`SubSolution`](@ref)). The result
contains the step `s`, the multipliers `gamma`, ``\theta = \max_j\ell_j(s)`` (the ``\theta_k`` of
Step 5) and the *gap*. The algorithm counts as inexact a subproblem whose *gap* exceeds
``\max\{10^{-10}\max(\frac{\rho}{2}\|s\|^2,|\theta|),\ 100\,\texttt{floor}\}`` (column
`sub_inexact` of the results).
