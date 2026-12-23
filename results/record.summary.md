# record — ProxBCD (q = 20) vs ProxGrad (q = 1)

456 instances, 38400 runs; commit a4f77281bf540c45aa9fa71481795282138beb9e; dirty no; julia 1.12.1.

Ratios: ProxBCD ÷ ProxGrad, geometric mean over the starting points solved by both (per instance), then over the instances; below 1: ProxBCD cheaper.

## By class and version of h (both sizes)

| group | instances with a start solved by both / all | solved ProxBCD / ProxGrad | work ratio | min – max over instances | instances below / above 1 | gradient work ratio | F evaluations ratio | CPU time ratio |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| coupled lp, V1 | 100 / 120 | 4318 / 3992 of 4800 | 0.60 | 0.21 – 1.35 | 81 / 19 | 0.88 | 6.72 | 2.79 |
| coupled lp, V2box | 90 / 120 | 3551 / 3605 of 4800 | 0.86 | 0.29 – 1.73 | 54 / 36 | 1.27 | 10.47 | 2.52 |
| coupled lp, V2l1 | 100 / 120 | 4536 / 3995 of 4800 | 0.59 | 0.21 – 1.42 | 84 / 16 | 0.88 | 6.49 | 2.07 |
| separable, V1 | 30 / 30 | 1200 / 1200 of 1200 | 0.89 | 0.30 – 1.91 | 14 / 16 | 0.97 | 11.99 | 2.64 |
| separable, V2box | 30 / 30 | 1197 / 1200 of 1200 | 1.31 | 0.64 – 2.71 | 8 / 22 | 1.41 | 18.04 | 6.56 |
| separable, V2l1 | 30 / 30 | 1200 / 1200 of 1200 | 1.14 | 0.76 – 1.41 | 6 / 24 | 1.21 | 15.95 | 3.73 |
| ff1, V1 | 2 / 2 | 400 / 400 of 400 | 1.55 | 1.51 – 1.59 | 0 / 2 | 1.63 | 16.27 | 3.69 |
| ff1, V2box | 2 / 2 | 400 / 400 of 400 | 1.65 | 1.65 – 1.65 | 0 / 2 | 1.77 | 16.49 | 2.55 |
| ff1, V2l1 | 2 / 2 | 400 / 400 of 400 | 0.95 | 0.90 – 0.99 | 2 / 0 | 0.97 | 10.64 | 1.54 |
| all, V1 | 132 / 152 | 5918 / 5592 of 6400 | 0.67 | 0.21 – 1.91 | 95 / 37 | 0.90 | 7.77 | 2.77 |
| all, V2box | 122 / 152 | 5148 / 5205 of 6400 | 0.96 | 0.29 – 2.71 | 62 / 60 | 1.31 | 12.06 | 3.19 |
| all, V2l1 | 132 / 152 | 6136 / 5595 of 6400 | 0.69 | 0.21 – 1.42 | 92 / 40 | 0.95 | 8.02 | 2.36 |
| all | 386 / 456 | 17202 / 16392 of 19200 | 0.76 | 0.21 – 2.71 | 249 / 137 | 1.03 | 9.03 | 2.74 |

## By class, version and size

| group | instances with a start solved by both / all | solved ProxBCD / ProxGrad | work ratio | min – max over instances | instances below / above 1 | gradient work ratio | F evaluations ratio | CPU time ratio |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| coupled lp, V1, large | 50 / 60 | 2165 / 1998 of 2400 | 0.58 | 0.21 – 1.14 | 43 / 7 | 0.85 | 6.26 | 2.56 |
| coupled lp, V1, small | 50 / 60 | 2153 / 1994 of 2400 | 0.63 | 0.21 – 1.35 | 38 / 12 | 0.90 | 7.22 | 3.05 |
| coupled lp, V2box, large | 45 / 60 | 1776 / 1799 of 2400 | 0.80 | 0.49 – 1.48 | 31 / 14 | 1.17 | 9.48 | 2.07 |
| coupled lp, V2box, small | 45 / 60 | 1775 / 1806 of 2400 | 0.93 | 0.29 – 1.73 | 23 / 22 | 1.36 | 11.57 | 3.08 |
| coupled lp, V2l1, large | 50 / 60 | 2238 / 2000 of 2400 | 0.57 | 0.22 – 1.20 | 43 / 7 | 0.88 | 6.11 | 1.96 |
| coupled lp, V2l1, small | 50 / 60 | 2298 / 1995 of 2400 | 0.60 | 0.21 – 1.42 | 41 / 9 | 0.88 | 6.90 | 2.19 |
| separable, V1, large | 15 / 15 | 600 / 600 of 600 | 0.97 | 0.50 – 1.91 | 8 / 7 | 1.07 | 12.36 | 2.27 |
| separable, V1, small | 15 / 15 | 600 / 600 of 600 | 0.81 | 0.30 – 1.53 | 6 / 9 | 0.87 | 11.64 | 3.05 |
| separable, V2box, large | 15 / 15 | 600 / 600 of 600 | 1.37 | 0.75 – 2.71 | 3 / 12 | 1.48 | 18.34 | 5.97 |
| separable, V2box, small | 15 / 15 | 597 / 600 of 600 | 1.25 | 0.64 – 2.18 | 5 / 10 | 1.34 | 17.74 | 7.21 |
| separable, V2l1, large | 15 / 15 | 600 / 600 of 600 | 1.14 | 0.76 – 1.34 | 3 / 12 | 1.21 | 15.09 | 3.30 |
| separable, V2l1, small | 15 / 15 | 600 / 600 of 600 | 1.14 | 0.78 – 1.41 | 3 / 12 | 1.21 | 16.86 | 4.22 |
| ff1, V1, large | 1 / 1 | 200 / 200 of 200 | 1.51 | 1.51 – 1.51 | 0 / 1 | 1.61 | 16.13 | 3.27 |
| ff1, V1, small | 1 / 1 | 200 / 200 of 200 | 1.59 | 1.59 – 1.59 | 0 / 1 | 1.66 | 16.42 | 4.17 |
| ff1, V2box, large | 1 / 1 | 200 / 200 of 200 | 1.65 | 1.65 – 1.65 | 0 / 1 | 1.78 | 16.56 | 2.41 |
| ff1, V2box, small | 1 / 1 | 200 / 200 of 200 | 1.65 | 1.65 – 1.65 | 0 / 1 | 1.77 | 16.42 | 2.70 |
| ff1, V2l1, large | 1 / 1 | 200 / 200 of 200 | 0.99 | 0.99 – 0.99 | 1 / 0 | 0.99 | 10.44 | 1.33 |
| ff1, V2l1, small | 1 / 1 | 200 / 200 of 200 | 0.90 | 0.90 – 0.90 | 1 / 0 | 0.94 | 10.84 | 1.79 |

## By family and version (both sizes)

| group | instances with a start solved by both / all | solved ProxBCD / ProxGrad | work ratio | min – max over instances | instances below / above 1 | gradient work ratio | F evaluations ratio | CPU time ratio |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ff1, V1 | 2 / 2 | 400 / 400 of 400 | 1.55 | 1.51 – 1.59 | 0 / 2 | 1.63 | 16.27 | 3.69 |
| ff1, V2box | 2 / 2 | 400 / 400 of 400 | 1.65 | 1.65 – 1.65 | 0 / 2 | 1.77 | 16.49 | 2.55 |
| ff1, V2l1 | 2 / 2 | 400 / 400 of 400 | 0.95 | 0.90 – 0.99 | 2 / 0 | 0.97 | 10.64 | 1.54 |
| holder3, V1 | 10 / 10 | 400 / 400 of 400 | 1.03 | 0.79 – 1.53 | 4 / 6 | 1.06 | 11.44 | 6.34 |
| holder3, V2box | 10 / 10 | 397 / 400 of 400 | 1.32 | 0.95 – 2.18 | 1 / 9 | 1.40 | 13.43 | 6.48 |
| holder3, V2l1 | 10 / 10 | 400 / 400 of 400 | 1.20 | 0.96 – 1.41 | 1 / 9 | 1.23 | 15.77 | 8.21 |
| linpow overlap=0.0, V1 | 10 / 10 | 400 / 400 of 400 | 0.50 | 0.30 – 0.74 | 10 / 0 | 0.58 | 6.48 | 1.04 |
| linpow overlap=0.0, V2box | 10 / 10 | 400 / 400 of 400 | 0.85 | 0.64 – 1.23 | 7 / 3 | 0.94 | 12.40 | 4.35 |
| linpow overlap=0.0, V2l1 | 10 / 10 | 400 / 400 of 400 | 0.97 | 0.76 – 1.17 | 5 / 5 | 1.08 | 13.09 | 2.19 |
| linpow overlap=0.5, V1 | 10 / 10 | 400 / 400 of 400 | 1.36 | 1.02 – 1.91 | 0 / 10 | 1.45 | 23.26 | 2.76 |
| linpow overlap=0.5, V2box | 10 / 10 | 400 / 400 of 400 | 2.01 | 1.63 – 2.71 | 0 / 10 | 2.12 | 35.25 | 10.02 |
| linpow overlap=0.5, V2l1 | 10 / 10 | 400 / 400 of 400 | 1.26 | 1.05 – 1.36 | 0 / 10 | 1.35 | 19.67 | 2.88 |
| lp_blockdiag spread=2.0, V1 | 20 / 20 | 800 / 793 of 800 | 0.27 | 0.21 – 0.39 | 20 / 0 | 0.42 | 2.80 | 1.37 |
| lp_blockdiag spread=2.0, V2box | 20 / 20 | 800 / 798 of 800 | 1.06 | 0.52 – 1.73 | 8 / 12 | 1.96 | 11.50 | 2.99 |
| lp_blockdiag spread=2.0, V2l1 | 20 / 20 | 800 / 795 of 800 | 0.31 | 0.21 – 0.46 | 20 / 0 | 0.49 | 3.19 | 1.18 |
| lp_blockdiag spread=4.0, V1 | 0 / 20 | 318 / 0 of 800 | — | — | 0 / 0 | — | — | — |
| lp_blockdiag spread=4.0, V2box | 0 / 20 | 0 / 0 of 800 | — | — | 0 / 0 | — | — | — |
| lp_blockdiag spread=4.0, V2l1 | 0 / 20 | 536 / 0 of 800 | — | — | 0 / 0 | — | — | — |
| lp_dense param=1.0, V1 | 20 / 20 | 800 / 800 of 800 | 0.85 | 0.55 – 1.35 | 10 / 10 | 1.04 | 8.81 | 3.92 |
| lp_dense param=1.0, V2box | 20 / 20 | 800 / 800 of 800 | 0.69 | 0.49 – 1.02 | 19 / 1 | 0.90 | 6.92 | 2.54 |
| lp_dense param=1.0, V2l1 | 20 / 20 | 800 / 800 of 800 | 0.91 | 0.59 – 1.42 | 10 / 10 | 1.12 | 9.40 | 3.52 |
| lp_dense param=10.0, V1 | 20 / 20 | 800 / 800 of 800 | 0.75 | 0.53 – 1.17 | 17 / 3 | 1.08 | 8.80 | 2.77 |
| lp_dense param=10.0, V2box | 20 / 20 | 800 / 800 of 800 | 0.92 | 0.53 – 1.58 | 10 / 10 | 1.24 | 12.48 | 2.58 |
| lp_dense param=10.0, V2l1 | 20 / 20 | 800 / 800 of 800 | 0.68 | 0.55 – 0.83 | 20 / 0 | 0.99 | 7.72 | 2.50 |
| lp_sparse c=0.0, V1 | 20 / 20 | 800 / 800 of 800 | 0.83 | 0.32 – 1.24 | 14 / 6 | 1.15 | 10.49 | 4.64 |
| lp_sparse c=0.0, V2box | 20 / 20 | 800 / 800 of 800 | 0.71 | 0.29 – 1.17 | 14 / 6 | 1.02 | 9.91 | 2.05 |
| lp_sparse c=0.0, V2l1 | 20 / 20 | 800 / 800 of 800 | 0.79 | 0.39 – 1.26 | 14 / 6 | 1.22 | 9.19 | 2.63 |
| lp_sparse c=1.0, V1 | 20 / 20 | 800 / 799 of 800 | 0.55 | 0.41 – 0.67 | 20 / 0 | 0.93 | 6.04 | 2.45 |
| lp_sparse c=1.0, V2box | 10 / 20 | 351 / 407 of 800 | 1.08 | 0.79 – 1.44 | 3 / 7 | 1.66 | 15.65 | 2.55 |
| lp_sparse c=1.0, V2l1 | 20 / 20 | 800 / 800 of 800 | 0.47 | 0.34 – 0.59 | 20 / 0 | 0.79 | 5.42 | 1.41 |

## Coupled lp by exponent p (p = 1.5: gradients Hölder with exponent 0.5; p = 2: Lipschitz)

| group | instances with a start solved by both / all | solved ProxBCD / ProxGrad | work ratio | min – max over instances | instances below / above 1 | gradient work ratio | F evaluations ratio | CPU time ratio |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| p = 1.5, V1 | 50 / 60 | 2003 / 1992 of 2400 | 0.50 | 0.21 – 0.89 | 50 / 0 | 0.76 | 4.78 | 2.59 |
| p = 1.5, V2box | 40 / 60 | 1607 / 1605 of 2400 | 0.67 | 0.29 – 1.10 | 37 / 3 | 1.06 | 6.93 | 2.40 |
| p = 1.5, V2l1 | 50 / 60 | 2136 / 1995 of 2400 | 0.49 | 0.21 – 0.72 | 50 / 0 | 0.77 | 4.69 | 1.96 |
| p = 2.0, V1 | 50 / 60 | 2315 / 2000 of 2400 | 0.72 | 0.25 – 1.35 | 31 / 19 | 1.01 | 9.45 | 3.01 |
| p = 2.0, V2box | 50 / 60 | 1944 / 2000 of 2400 | 1.05 | 0.49 – 1.73 | 17 / 33 | 1.46 | 14.57 | 2.63 |
| p = 2.0, V2l1 | 50 / 60 | 2400 / 2000 of 2400 | 0.71 | 0.31 – 1.42 | 34 / 16 | 1.00 | 8.98 | 2.20 |

## Coupled lp without lp_blockdiag (lp_sparse and lp_dense), by version and by exponent p

| group | instances with a start solved by both / all | solved ProxBCD / ProxGrad | work ratio | min – max over instances | instances below / above 1 | gradient work ratio | F evaluations ratio | CPU time ratio |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| without lp_blockdiag, V1 | 80 / 80 | 3200 / 3199 of 3200 | 0.73 | 0.32 – 1.35 | 61 / 19 | 1.05 | 8.37 | 3.33 |
| without lp_blockdiag, V2box | 70 / 80 | 2751 / 2807 of 3200 | 0.81 | 0.29 – 1.58 | 46 / 24 | 1.12 | 10.20 | 2.40 |
| without lp_blockdiag, V2l1 | 80 / 80 | 3200 / 3200 of 3200 | 0.69 | 0.34 – 1.42 | 64 / 16 | 1.02 | 7.75 | 2.39 |
| without lp_blockdiag, p = 1.5, V1 | 40 / 40 | 1600 / 1599 of 1600 | 0.60 | 0.32 – 0.89 | 40 / 0 | 0.90 | 6.03 | 3.02 |
| without lp_blockdiag, p = 1.5, V2box | 30 / 40 | 1207 / 1207 of 1600 | 0.64 | 0.29 – 1.02 | 29 / 1 | 0.96 | 6.73 | 2.33 |
| without lp_blockdiag, p = 1.5, V2l1 | 40 / 40 | 1600 / 1600 of 1600 | 0.58 | 0.34 – 0.72 | 40 / 0 | 0.90 | 5.73 | 2.24 |
| without lp_blockdiag, p = 2.0, V1 | 40 / 40 | 1600 / 1600 of 1600 | 0.89 | 0.41 – 1.35 | 21 / 19 | 1.23 | 11.63 | 3.68 |
| without lp_blockdiag, p = 2.0, V2box | 40 / 40 | 1544 / 1600 of 1600 | 0.96 | 0.49 – 1.58 | 17 / 23 | 1.25 | 13.93 | 2.46 |
| without lp_blockdiag, p = 2.0, V2l1 | 40 / 40 | 1600 / 1600 of 1600 | 0.83 | 0.40 – 1.42 | 24 / 16 | 1.16 | 10.50 | 2.54 |
| without lp_blockdiag, p = 1.5, all versions | 110 / 120 | 4407 / 4406 of 4800 | 0.60 | 0.29 – 1.02 | 109 / 1 | 0.91 | 6.10 | 2.53 |
| without lp_blockdiag, p = 2.0, all versions | 120 / 120 | 4744 / 4800 of 4800 | 0.89 | 0.40 – 1.58 | 62 / 58 | 1.21 | 11.94 | 2.84 |

## Absolute costs: medians over the pairs (instance, starting point) solved by both methods

| group | pairs | work ProxBCD | work ProxGrad | iterations ProxBCD | iterations ProxGrad | CPU time ProxBCD (s) | CPU time ProxGrad (s) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| coupled lp, V1 | 3992 | 1181 | 2081 | 4932 | 690 | 3.7 | 1.0 |
| coupled lp, V2box | 3542 | 2871 | 2110 | 12798 | 701 | 5.7 | 2.0 |
| coupled lp, V2l1 | 3995 | 1046 | 1874 | 4146 | 621 | 3.9 | 1.5 |
| separable, V1 | 1200 | 2533 | 2552 | 10568 | 849 | 1.9 | 0.9 |
| separable, V2box | 1197 | 2339 | 1451 | 13014 | 481 | 10.5 | 1.6 |
| separable, V2l1 | 1200 | 229 | 196 | 1280 | 66 | 0.8 | 0.3 |
| ff1, V1 | 400 | 33 | 22 | 176 | 10 | 0.0 | 0.0 |
| ff1, V2box | 400 | 31 | 20 | 154 | 9 | 0.0 | 0.0 |
| ff1, V2l1 | 400 | 4 | 6 | 22 | 2 | 0.0 | 0.0 |

## Points where F is evaluated per iteration (solved runs)

- ProxBCD: median 2.000, 95% 2.007, max 2.012 (17202 runs)
- ProxGrad: median 2.006, 95% 2.064, max 2.200 (16392 runs)

## Trial points rejected by the line search (solved runs)

- ProxBCD: rejected ÷ tested, median 0.500, 5% 0.000, 95% 0.501; rejected per iteration, median 0.999 (17202 runs)
- ProxGrad: rejected ÷ tested, median 0.501, 5% 0.000, 95% 0.514; rejected per iteration, median 1.004 (16392 runs)

## Subproblems flagged as inexact (duality gap above 1e-10 of its scale and above 100 times its rounding level)

| family, version, method | runs with a flagged subproblem | of which solved | largest number of flagged subproblems in a run | largest share of the subproblems of a run |
| --- | --- | --- | --- | --- |
| holder3, V2box, ProxBCD | 33 | 32 | 18235 | 0.037 |
| holder3, V2l1, ProxBCD | 15 | 15 | 1075 | 0.03 |

Runs with a flagged subproblem: 48 of 38400, 47 of them solved.

## Runs stopped by the line search (status linesearch)

| instance | starting point | method | criticality at the final point ÷ ε | iterations | work |
| --- | --- | --- | --- | --- | --- |
| family=lp_sparse;n=1000;version=V2box;c=1.0;p=1.5 | 17 | ProxBCD | 2923 | 248327 | 45380 |
| family=lp_sparse;n=1000;version=V2box;c=1.0;p=1.5 | 32 | ProxBCD | 2970 | 272350 | 46549 |
| family=lp_sparse;n=1000;version=V2box;c=1.0;p=1.5;seed=2 | 51 | ProxBCD | 4966 | 155068 | 28831 |
| family=lp_sparse;n=1000;version=V2box;c=1.0;p=1.5;seed=5 | 180 | ProxBCD | 3958 | 104901 | 18155 |
| family=lp_sparse;n=5000;version=V2box;c=1.0;p=1.5;seed=2 | 73 | ProxBCD | 3550 | 265582 | 44180 |

## Steps along d^k (Step 6) of ProxBCD

| class | runs | % of the iterations that are steps along d^k (median) | runs that reached Step 6 at a point not ε-critical | runs with a visit where ρ‖d^k‖ ≥ √q ε | such visits / all visits | median over runs of the median ‖d^k‖²/Σ‖s_i‖² |
| --- | --- | --- | --- | --- | --- | --- |
| coupled lp | 14400 | 1.35 | 13860 | 13860 | 110603 / 6268553 | 1.05 |
| separable | 3600 | 2.11 | 3600 | 3600 | 491140 / 1683621 | 1.93 |
| ff1 | 1200 | 3.51 | 800 | 800 | 4011 / 4967 | 6113.82 |
| all | 19200 | 1.55 | 18260 | 18260 | 605754 / 7957141 | 1.08 |

## Gradient cache on separable f (same iterates; work with and without it)

| group | work ratio (cache, as in the tables) | work ratio (every partial gradient recomputed after a step) |
| --- | --- | --- |
| separable, V1 | 0.89 | 2.16 |
| separable, V2box | 1.31 | 3.38 |
| separable, V2l1 | 1.14 | 1.95 |

Runs outside the separable class whose two counts differ: 0.

## Final points, same starting point, solved by both

| class | pairs | mutually nondominated | ProxBCD dominates | ProxGrad dominates | median / 90% of the largest relative difference of F_j |
| --- | --- | --- | --- | --- | --- |
| coupled lp | 11529 | 11528 | 0 | 1 | 0.0133 / 0.076 |
| separable | 3597 | 3589 | 0 | 8 | 0.023 / 0.208 |
| ff1 | 1200 | 1175 | 0 | 25 | 0.000764 / 0.00326 |
| all | 16326 | 16292 | 0 | 34 | 0.0129 / 0.0904 |

## Version V2box: solved runs with a bound of the box active at the final point

| family | solved runs | with an active bound |
| --- | --- | --- |
| ff1 | 800 | 0 |
| holder3 | 797 | 797 |
| linpow | 1600 | 1600 |
| lp_blockdiag | 1598 | 1598 |
| lp_dense | 3200 | 3196 |
| lp_sparse | 2358 | 2110 |
| all | 10353 | 9301 |

## Checks

- statuses of ProxBCD: critical 17202, linesearch 5, max_work 1993
- statuses of ProxGrad: critical 16392, max_work 2808
- solved runs whose recomputed criticality exceeds ε: 0
- instances with no starting point solved by either method: 36
- CPU hours: 519.6
