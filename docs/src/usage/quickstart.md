# [Quick start](@id quickstart)

## Setup

Clone the repository and instantiate the root environment (Julia 1.10 or later):

```
git clone https://github.com/Souza-DR/AAKS2026-ProxBCD
cd AAKS2026-ProxBCD
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. -e 'using Pkg; Pkg.test()'
```

With the root environment active (`julia --project=.`), `using ProxBCD` loads the code in `src/`.

## Example

A problem of the `holder3` family (``m = 3``) with ``\ell_1`` terms of different weights, solved
with 20 contiguous blocks:

```julia
using ProxBCD, Random

n = 1000
P = holder3_problem(n)                       # smooth part f
H = hl1([0.1/3, 0.2/3, 0.1], n)              # h_j = μ_j ‖x‖₁
x0 = randn(MersenneTwister(1), n)
blocks = even_partition(n, 20)               # q = 20 contiguous blocks

ε = 1e-4 * criticality(P, H, x0, 1.0)        # relative tolerance, as in the experiments
res = proxbcd(P, H, x0, blocks; options=ProxBCDOptions(epsilon=ε))
res.status          # :critical
res.iterations      # accepted steps
res.work            # work, in passes over the data
criticality(P, H, res.x, 1.0)                # ρ‖d_ρ(x)‖ recomputed from scratch, ≤ ε
```

With a single block, `even_partition(n, 1)`, the same algorithm is the proximal gradient method of
[Tanabe2019Proximal](@citet) with the line search of Step 5.

The components:

- the smooth part ``f`` is a [`SmoothPart`](@ref ProxBCD.SmoothPart) (see
  [Test problems](@ref test-problems) for the ready-made families and
  [Algorithm 1 and the code](@ref code) for the interface of a new problem);
- the convex part ``h`` is an [`HTerm`](@ref): ``h_j(x) = \mu_j\|x\|_1 + \delta_{[l,u]}(x)``;
- [`ProxBCDOptions`](@ref) holds ``\varepsilon``, ``\alpha``, ``\rho`` and the limits;
- [`ProxBCDResult`](@ref) holds the final point, the status and the counters.
