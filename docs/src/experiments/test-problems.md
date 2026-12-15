# [Test problems](@id test-problems)

The test problems have the form ``F = f + h`` with ``m = 2`` or ``m = 3`` objectives and up to 5000
variables. Each family defines the smooth part ``f``; the convex part ``h`` comes in three
[versions](@ref versions-h). The families form three classes:

- **coupled regression** (`lp_sparse`, `lp_dense`, `lp_blockdiag`): the objectives couple the
  variables through the matrices ``A_j``, and the curvature can differ greatly between groups of
  variables;
- **separable** (`holder3`, `linpow`): each ``f_j`` is a sum of functions of one variable;
- **nonconvex** (`ff1`).

## Families

| Family | ``m`` | ``f_j`` | Structure |
| ---: | :---: | :--- | :--- |
| `holder3` | 3 | ``\frac{1}{1+\beta_j}\sum_r w_{j,r}\lvert x_r - c^{(j)}_r\rvert^{1+\beta_j}``, ``\beta = (0.3, 0.6, 0.9)`` | separable, ``\beta_j``-Hölder gradient |
| `linpow` | 2 | ``\langle a_j, x\rangle + \frac{1}{p}\sum_l\lvert x_l\rvert^p``, ``p = 1.5`` | separable, ``0.5``-Hölder gradient |
| `ff1` | 2 | ``1 - e^{-\lVert x \mp a\rVert^2}``, ``a = n^{-1/2}\mathbf{1}`` (Fonseca–Fleming) | nonconvex, coupled |
| `lp_sparse` | 2 | ``\frac{1}{p}\lVert A_jx - b_j\rVert_p^p``, ``p\in\{1.5, 2\}``, ``A_j`` sparse | unequal curvature if the columns are scaled |
| `lp_dense` | 2 | the same, ``A_j`` dense ``2n\times n`` | unequal curvature if the columns are scaled |
| `lp_blockdiag` | 2 | the same, ``A_j`` block-diagonal plus sparse coupling | strongly unequal curvature across the blocks |

Constructors: [`holder3_problem`](@ref) and [`linear_power_problem`](@ref) (of type
[`SepPower`](@ref)), [`FF1`](@ref), [`lp_sparse_problem`](@ref), [`lp_dense_problem`](@ref) and
[`lp_blockdiag_problem`](@ref) (of type [`LpReg`](@ref)). For ``p\in(1,2)`` the gradient of ``\frac1p\|\cdot\|_p^p`` is ``(p-1)``-Hölder
continuous. The families `linpow`, `ff1`, `lp_sparse` and `lp_dense` are generated as the test
problems of [Calderon2026Block](@citet). The documentation of those experiments describes the
generators ([test problems](https://lizet1910.github.io/BCDMO/method/problems.html); the dense
matrix is in [experiments of the main text](https://lizet1910.github.io/BCDMO/experiments/main_text.html)),
with another notation: there the objectives are indexed by ``i`` and counted by ``r``.

### Generators

- **`holder3`**: ``w_{j,r}\sim U(0.5, 1.5)``; centers ``c^{(1)} = 0``, ``c^{(2)} = 1``,
  ``c^{(3)} = -1``, plus noise ``N(0, 0.1^2)``; sequence `MersenneTwister(seed)`.
- **`linpow`**: the contiguous partition into ``q = 20`` groups assigns group ``k`` to objective
  ``\operatorname{mod1}(k, m)``; ``a_j`` is ``N(0,1)`` on the groups of objective ``j`` and
  `overlap` ``\cdot N(0,1)`` on the others. With `overlap = 0` and ``x = 0``, every own block is
  Pareto critical and the full space is not.
- **`ff1`**: no random data.
- **`lp_sparse`**: for ``n = 1000``, ``A_1`` has 3000 rows and density 0.005 (``n = 5000``:
  15000 rows, density 0.001), with no zero column ([`synthetic_matrix`](@ref)); groups of 50
  (``n = 1000``) or 100 columns scaled from ``1`` to ``10^c`` ([`scale_blocks`](@ref)); ``A_2``
  with another seed and the same scales; ``b_j\sim N(0,1)``. The data seed ``s > 1`` adds
  ``1000(s-1)`` to the three seeds.
- **`lp_dense`**: ``A_j`` with entries ``N(0, 1/(2n))``, ``b_j\sim N(0,1)``; with `param` ``> 1``,
  10 groups of columns scaled geometrically from 1 to `param`.
- **`lp_blockdiag`**: ``A_j = (B_j + C_j)D``, ``B_j`` block-diagonal with one dense block
  ``2n_i\times n_i`` per group of the contiguous partition into ``q = 20`` groups (entries
  ``N(0, 1/(2n_i))``), ``C_j`` sparse coupling of density `coupling` ``= 10^{-3}``, ``D``
  scales ``10^{(\sigma/2)(i-1)/(q-1)}`` on group ``i``; the Lipschitz constants of the blocks
  spread over ``\sigma`` = `spread` orders of magnitude.

## [Versions of ``h``](@id versions-h)

| Version | ``h_j`` | Constructor |
| ---: | :--- | :--- |
| V1 | ``0`` | [`hzero`](@ref) |
| V2box | ``\delta_{[l,u]}``, the same box for all objectives | [`hbox`](@ref) |
| V2l1 | ``\mu_j\|\cdot\|_1``, ``\mu_j = 0.1\,j/m`` | [`hl1`](@ref) |

V1 is the unconstrained smooth problem, V2box the box-constrained problem, and V2l1 the robust
counterpart under box uncertainty with ``\delta_j = \mu_j`` ([The problem](@ref problem)).

The box of V2box was chosen so that some constraints are active at the solutions:
``[-0.5, 0.5]^n`` in `holder3` and `linpow`; ``[-1/\sqrt n,\ 0.2/\sqrt n]^n`` in `ff1`;
``[-0.5/D_l,\ 0.5/D_l]`` in coordinate ``l`` of the ``\ell_p`` families, with ``D_l`` the scale of
column ``l`` (``D_l = 1`` in `lp_dense`).

## Instances of the experiments

An instance is described by a `NamedTuple`, for example
`(family=:lp_sparse, n=1000, version=:V2l1, c=1.0, p=1.5, seed=2)`; the label used in the result
files is [`instance_label`](@ref), the `key=value` pairs separated by `;`. Fields:
`family`, `n`, `version`, the parameters of the family (`overlap`; `c`, `p`; `p`, `param`; `spread`,
`p`), and the optional `seed` (data seed, 1 if absent), `q` (number of blocks, 20 if
absent).

- **Initial partition**: ``q = 20`` contiguous blocks ([`even_partition`](@ref)).
- **Starting points**: point ``k`` is ``z/D`` projected onto the box, with ``z`` standard normal
  generated by `MersenneTwister(1000 + k)` and ``D`` the column scales (`lp_sparse`, `lp_blockdiag`)
  or ``\sqrt n`` (`ff1`); ``D = 1`` in the other families.

The collection of the article (16 configurations, three versions, two sizes, five data seeds and 40
starting points per seed) is generated by [`record_tasks`](@ref); see
[Running the experiments](@ref running).
