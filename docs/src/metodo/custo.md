# Trabalho, parada e status

## A medida `work`

O custo de uma execução é medido pelo **trabalho**, em unidades de uma passagem pelos dados:
um gradiente completo de ``f`` e uma avaliação completa de ``F`` contam 1 cada. Os contadores
estão em [`ProxBCDResult`](@ref):

- `grad_cost`: soma, sobre os gradientes parciais calculados, de [`cost`](@ref)`(P, idx)`, a fração
  dos dados que o gradiente do bloco `idx` usa;
- `eval_cost`: 1 pela avaliação em ``x^0``, mais `cost(P, idx)` por ponto de teste de um passo em
  `idx` (a avaliação é incremental), mais 1 por recálculo completo de ``f`` (a cada 1000 passos
  aceitos);
- `work = grad_cost + eval_cost`.

`cost(P, idx)` é ``|idx|/n`` por padrão; em [`LpReg`](@ref) é a fração dos elementos não nulos das
matrizes ``A_j`` que estão nas colunas `idx`. Uma iteração do método com um bloco e passo unitário
custa 2 (um gradiente e uma avaliação).

Um gradiente parcial só é calculado se não for válido no ponto corrente. Na classe separável, um
passo invalida apenas os gradientes das coordenadas que se moveram; `grad_cost_all` conta o
gradiente como se todos fossem recalculados depois de cada passo (`work_all = grad_cost_all +
eval_cost`), e é igual a `grad_cost` nas famílias não separáveis.

Outros contadores: `evals` (pontos em que ``F`` foi avaliada, cada ponto conta 1 qualquer que seja
o bloco; `evals = 1 + trials + refreshes`), `trials = iterations + backtracks`, `grad_calls`,
`grad_coords`, e os dos subproblemas (`sub_block`, `sub_full`, `sub_coords`, `sub_dual_iters`,
`sub_max_gap`, `sub_inexact`).

## Visitas ao Passo 6

Quando todos os blocos falham no teste do Passo 3 num ponto que não é ``\varepsilon``-crítico, a
visita ao Passo 6 é contada em `s6_noncrit`. Num problema com um objetivo e ``h`` separável,
``\|d^k\|^2 = \sum_i\|s_i\|^2`` e o Passo 6 só é alcançado com ``\rho\|d^k\| < \sqrt q\,\varepsilon``;
as visitas com ``\rho\|d^k\| \ge \sqrt q\,\varepsilon`` (`s6_big`) só são possíveis com vários
objetivos. `s6_ratio_med` e `s6_ratio_max` são a mediana e o máximo de
``\|d^k\|^2/\sum_i\|s_i\|^2`` nessas visitas.

## Parada e status

| `status` | Quando |
| --- | --- |
| `:critical` | Passo 6 com ``\rho\|d_\rho(x^k)\| \le \varepsilon`` |
| `:max_work` | `work ≥ max_work` |
| `:max_iter`, `:max_evals`, `:max_time` | os outros limites de [`ProxBCDOptions`](@ref) |
| `:linesearch` | a busca do Passo 5 não aceitou passo em `max_backtracks` reduções |

Os limites são testados antes de cada iteração e antes de cada ponto de teste. Pelo lema do Armijo
do artigo, `:linesearch` só pode ocorrer por erros de arredondamento.

Nos experimentos ([`run_one`](@ref)):

- ``\varepsilon = \min\{10^{-4}\rho\|d_\rho(x^0)\|,\ 0.999\}`` (relativo ao ponto inicial),
  ``\rho = 1``, ``\alpha = 10^{-4}``, `max_work = 5e4`, `max_backtracks = 80`, `max_time = 3600` s
  (salvaguarda);
- `crit_final` é ``\rho\|d_\rho(x)\|`` recalculado do zero no ponto final ([`criticality`](@ref));
- `success` é `status = critical` e `crit_final ≤ ε(1 + 10⁻⁹)`: a execução **resolvida**.
