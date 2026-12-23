# ProxBCD

[![Documentation](https://img.shields.io/badge/docs-online-blue.svg)](https://souza-dr.github.io/AAKS2026-ProxBCD/)
[![arXiv](https://img.shields.io/badge/arXiv-2612.21058-b31b1b.svg)](https://doi.org/10.48550/arXiv.2612.21058)

Code and results of the numerical experiments of the
[article](https://doi.org/10.48550/arXiv.2612.21058) by Amaral, Assunção, Krulikovski and Souza,
which proposes the multiobjective proximal block coordinate descent method (ProxBCD) for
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
julia --project=. experiments/fronts.jl record        # final points on the Pareto fronts
```

Running the 38 400 runs again: see [Running the experiments](https://souza-dr.github.io/AAKS2026-ProxBCD/usage/running.html).

## Citation

If you use this code or its results, please cite the article (also in `CITATION.cff`):

V. S. Amaral, P. B. Assunção, E. H. M. Krulikovski and D. R. Souza. *A Proximal Block Coordinate
Descent Method for Composite Multiobjective Optimization in the Hölder Setting*. arXiv:2612.21058,
2026. https://doi.org/10.48550/arXiv.2612.21058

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

## License

MIT (see `LICENSE`).
