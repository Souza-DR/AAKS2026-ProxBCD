# ProxBCD

[![Documentation](https://img.shields.io/badge/docs-en-blue.svg)](https://souza-dr.github.io/AAKS2026-ProxBCD/)

Code and results of the numerical experiments of the article by Amaral, Assunção, Krulikovski and
Souza, which proposes the multiobjective proximal block coordinate descent method (ProxBCD) for
composite problems F = f + h, with f having a Hölder continuous gradient and h convex.

The [documentation](https://souza-dr.github.io/AAKS2026-ProxBCD/) describes the algorithm and the
code, the test problems, the result files and where each number of the article comes from.

## Reproducing the experiments

```
git clone https://github.com/Souza-DR/AAKS2026-ProxBCD
cd AAKS2026-ProxBCD
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. experiments/analysis.jl record      # tables and profiles from results/
julia --project=. experiments/illustration.jl         # illustration in R²
```

Running the 38 400 runs again: see [Running the experiments](https://souza-dr.github.io/AAKS2026-ProxBCD/usage/running.html).

## License

MIT (see `LICENSE`).
