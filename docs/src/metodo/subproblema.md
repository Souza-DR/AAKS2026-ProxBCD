# Subproblemas

[`solve_subproblem`](@ref) (`src/subproblem.jl`) resolve o subproblema de bloco e o do espaço
todo, que têm a mesma forma quando ``h`` é separável. Todo ``h_j`` dos problemas de teste é da forma
``h_j(x) = \mu_j\|x\|_1 + \delta_{[l,u]}(x)`` ([`HTerm`](@ref)), separável.

## O problema dual

Com ``g_j`` o gradiente parcial de ``f_j`` no bloco e
``\ell_j(s) = \langle g_j, s\rangle + h_j(x + U s) - h_j(x)``, o subproblema é

```math
\min_s \psi(s) = \max_{j} \ell_j(s) + \frac{\rho}{2}\|s\|^2 .
```

Pelo teorema minimax de Sion, ele equivale a ``\max_{\gamma\in\Delta}\varphi(\gamma)``, em que
``\Delta`` é o simplex unitário e
``\varphi(\gamma) = \min_s \sum_j \gamma_j\ell_j(s) + \frac{\rho}{2}\|s\|^2``. Para ``\gamma`` fixo,
o minimizador interno tem forma fechada:

```math
s(\gamma) = \operatorname{clamp}\bigl(\operatorname{soft}(x_I - v/\rho,\, w/\rho),\, l_I,\, u_I\bigr) - x_I,
\qquad v = G^\top\gamma,\quad w = \sum_j \gamma_j\mu_j,
```

isto é, limiarização suave (*soft-thresholding*) com peso ``w/\rho`` seguida da projeção na caixa;
com ``h \equiv 0``, ``s(\gamma) = -v/\rho``. A função ``\varphi`` é côncava e diferenciável, com
``\nabla\varphi(\gamma) = \ell(s(\gamma))``.

## Os resolvedores

| Caso | Método |
| --- | --- |
| ``m = 1`` | forma fechada (``\gamma = 1``) |
| ``m = 2``, ``h \equiv 0`` | elemento de norma mínima do fecho convexo dos dois gradientes, forma fechada ([`min_norm_weights`](@ref)) |
| ``m = 2``, com ``h`` | bisseção em ``\gamma_1``: a derivada ``\ell_1 - \ell_2`` de ``\varphi`` ao longo do simplex é não crescente |
| ``m \ge 3`` | Newton com conjunto ativo: em cada padrão (coordenadas presas na caixa ou zeradas pela limiarização, e sinais das livres) ``\varphi`` é uma quadrática côncava, maximizada exatamente no simplex por enumeração dos suportes; o passo em direção a esse maximizador é seguido de uma busca linear exata. Se o método para numa aresta do simplex acima da tolerância, uma bisseção nessa aresta refina a solução |

## Parada e precisão

O *gap* de dualidade em ``\gamma``,

```math
\operatorname{gap}(\gamma) = \psi(s(\gamma)) - \varphi(\gamma) = \max_j \ell_j(s(\gamma)) - \sum_j\gamma_j\ell_j(s(\gamma)) \ge 0,
```

limita o erro do passo: ``\frac{\rho}{2}\|s(\gamma) - s^*\|^2 \le \operatorname{gap}(\gamma)``. Os
resolvedores iterativos param quando o *gap* é no máximo
``\max\{\texttt{tol}\cdot\max(\frac{\rho}{2}\|s\|^2, |\theta|),\ 4\,\texttt{floor}\}``, com
`tol = 1e-12` e `floor` o nível de arredondamento do *gap* ([`SubSolution`](@ref)). O resultado traz
o passo `s`, os multiplicadores `gamma`, ``\theta = \max_j\ell_j(s)`` (o ``\theta_k`` do Passo 5)
e o *gap*. O algoritmo conta como inexato um subproblema cujo *gap* excede
``\max\{10^{-10}\max(\frac{\rho}{2}\|s\|^2,|\theta|),\ 100\,\texttt{floor}\}`` (coluna
`sub_inexact` dos resultados).
