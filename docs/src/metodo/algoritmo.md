# Algoritmo 1 e o código

O Algoritmo 1 está em [`proxbcd`](@ref) (`src/solver.jl`). Esta página segue os passos do
algoritmo e diz onde cada um está no código. A notação é a do artigo: ``\mathcal{J} = \{1,\dots,m\}``,
partição ``\{\mathcal{B}_1, \dots, \mathcal{B}_q\}`` de ``\{1,\dots,n\}``, ``U_i`` as colunas de
``I_n`` indexadas por ``\mathcal{B}_i``.

## Os subproblemas

Para um bloco ``\mathcal{B}_i``, ``s_i(x;\rho)`` é a solução de

```math
\min_{s\in\mathbb{R}^{n_i}} \max_{j\in\mathcal{J}} \bigl\{\langle\nabla_{(i)}f_j(x), s\rangle + h_j(x+U_is) - h_j(x)\bigr\} + \frac{\rho}{2}\|s\|^2,
```

e ``d_\rho(x)`` é a solução do mesmo problema no espaço todo. ``x`` é ``\varepsilon``-Pareto
crítico quando ``\rho\|d_\rho(x)\| \le \varepsilon``. Os dois subproblemas são resolvidos por
[`solve_subproblem`](@ref) (ver [Subproblemas](subproblema.md)).

## Os passos

| Passo do artigo | O que faz | No código |
| --- | --- | --- |
| Dados | ``x^0 \in \operatorname{dom} F``, ``\varepsilon``, ``\alpha``, ``\rho``, partição; ``t_{-1} = 1/2`` | argumentos `x0`, `blocks` e `options` de `proxbcd`; `tprev = 1.0`, de modo que o primeiro passo tentado é ``\min\{1, 2t_{-1}\} = 1`` |
| 1 e 2 | ``\Omega = \{1,\dots,q\}``; escolha de ``i \in \Omega`` | `cyclic_order()`: ordem cíclica dos blocos, começando pelo bloco seguinte ao do último passo aceito (os blocos são ordenados pela menor coordenada) |
| 3 | ``s^k_{(i)} = s_i(x^k;\rho)``; se ``\rho\|s^k_{(i)}\| \ge \varepsilon``, vai ao Passo 5 | `subproblem(idx, false)` e o teste `ρ * norm(sol.s) >= ε` no laço principal |
| 4 | ``\Omega \leftarrow \Omega\setminus\{i\}``; se vazio, Passo 6 | o laço `for i in cyclic_order()` segue para o próximo bloco; se nenhum passa no teste, sai do laço |
| 5 | busca de Armijo a partir de ``\bar t_k = \min\{1, 2t_{k-1}\}``, dividindo por 2, com o teste ``F_j(x^k + tv^k) \le F_j(x^k) + \alpha t\theta_k`` para todo ``j`` | `armijo!` e `first_trial()`; ``\theta_k`` é `sol.theta`, devolvido pelo subproblema; depois do passo, `after_accept!` |
| 6 | ``d^k = d_\rho(x^k)``; para se ``\rho\|d^k\| \le \varepsilon``; senão, passo ao longo de ``d^k`` (Passo 5) e a partição pode ser redefinida | `subproblem(collect(1:n), true)`, o teste `crit <= ε`, `armijo!` sobre todas as coordenadas e `repartition!` |

``t_{k-1}`` é o último passo aceito, seja de bloco, seja ao longo de ``d^k``.

## A partição

A partição inicial é dada pelo usuário; nos experimentos, ``q = 20`` blocos contíguos de mesmo
tamanho ([`even_partition`](@ref)). Depois de cada passo ao longo de ``d^k``, `repartition!`
redefine os blocos mantendo ``q``: os índices ``l`` são ordenados por ``|d^k_l|`` decrescente
(empates pelo índice) e a lista é cortada em ``q`` grupos consecutivos com ``\lceil n/q\rceil`` ou
``\lfloor n/q\rfloor`` índices; a ordem cíclica recomeça no bloco que contém o índice do maior
``|d^k_l|``. Com ``q = 1`` nada muda.

## Com um bloco

Com `blocks = [collect(1:n)]` (``q = 1``), os Passos 3 e 6 calculam o mesmo passo, o Passo 6 só é
alcançado num ponto ``\varepsilon``-crítico, e o método é o do gradiente proximal de
[Tanabe2019Proximal](@citet) com a busca do Passo 5. Nos experimentos esse é o método `ProxGrad`.
Os testes conferem que as iterações coincidem com uma implementação direta desse método
(`test/runtests.jl`).

## O que a implementação acrescenta

Nada disto muda as iterações:

- **Gradientes guardados.** O gradiente parcial de cada coordenada fica guardado enquanto é válido
  no ponto corrente; o Passo 6 reaproveita os gradientes calculados nos blocos. Com ``f``
  separável ([`separable`](@ref)), um passo invalida só os gradientes das coordenadas que se
  moveram (opção `grad_cache`).
- **Avaliação incremental.** ``F(x^k + tU_is) - F(x^k)`` é calculada só sobre os dados que o bloco
  toca ([`trial!`](@ref)); a cada `refresh_every = 1000` passos aceitos, ``f`` é recalculada do
  zero, para controlar o arredondamento.
- **Ponto de teste na caixa.** O ponto de teste é projetado na caixa de ``h``, o que só remove
  arredondamentos para fora de ``\operatorname{dom} h``.

## Parâmetros

[`ProxBCDOptions`](@ref): `epsilon` (``\varepsilon``), `alpha` (``\alpha``), `rho` (``\rho``) e os
limites `max_iter`, `max_evals`, `max_work`, `max_time`, `max_backtracks`. Os valores dos
experimentos estão em [Como rodar](../experimentos/rodar.md).
