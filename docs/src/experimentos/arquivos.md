# Arquivos de resultados

Cada parte de uma rodada escreve dois arquivos em `results/`, com o prefixo `<nome>_part<i>`
(`<nome>` sem parte quando a rodada não é dividida).

## CSV: uma linha por execução

Escrito por [`run_plan`](@ref), uma linha por execução (método, instância, ponto inicial), na
ordem das colunas abaixo. Números reais com 10 algarismos significativos (`%.10g`); `NaN` quando
o valor não existe. [`read_rows`](@ref) lê o arquivo.

| Coluna | Significado |
| --- | --- |
| `instance` | rótulo da instância ([`instance_label`](@ref)): pares `chave=valor` separados por `;` |
| `family`, `version`, `n`, `m` | família, versão de ``h`` (`V1`, `V2box`, `V2l1`), número de variáveis e de objetivos |
| `q` | número de blocos: 20 em `ProxBCD`, 1 em `ProxGrad` |
| `start` | índice ``k`` do ponto inicial (semente `1000 + k`) |
| `method` | `ProxBCD` ou `ProxGrad` |
| `rho`, `alpha`, `epsilon` | ``\rho``, ``\alpha`` e a tolerância ``\varepsilon`` da execução |
| `crit0` | ``\rho\|d_\rho(x^0)\|`` |
| `status` | status de parada ([Trabalho, parada e status](../metodo/custo.md)) |
| `success` | `true` se `status = critical` e `crit_final ≤ ε(1 + 10⁻⁹)` |
| `crit_last` | ``\rho\|d^k\|`` na última visita ao Passo 6 (`NaN` se não houve) |
| `crit_final` | ``\rho\|d_\rho(x)\|`` recalculado do zero no ponto final |
| `iterations`, `block_steps`, `full_steps` | passos aceitos, de bloco e ao longo de ``d^k`` |
| `evals`, `trials`, `backtracks` | pontos em que ``F`` foi avaliada, pontos de teste, pontos de teste rejeitados |
| `grad_calls`, `grad_coords` | cálculos de gradiente parcial e coordenadas calculadas |
| `sub_block`, `sub_full`, `sub_coords`, `sub_dual_iters` | subproblemas de bloco e do espaço todo, soma das dimensões, iterações dos resolvedores duais |
| `sub_max_gap`, `sub_inexact` | maior *gap* relativo e número de subproblemas inexatos ([Subproblemas](../metodo/subproblema.md)) |
| `repartitions` | redefinições da partição depois de um passo ao longo de ``d^k`` |
| `refreshes` | recálculos de ``f`` do zero |
| `grad_cost`, `eval_cost`, `work` | trabalho dos gradientes, das avaliações e total |
| `grad_cost_all`, `work_all` | os mesmos sem a reutilização de gradientes da classe separável |
| `s6_noncrit`, `s6_big`, `s6_ratio_med`, `s6_ratio_max` | visitas ao Passo 6 num ponto não ``\varepsilon``-crítico ([Trabalho, parada e status](../metodo/custo.md)) |
| `active_bounds` | coordenadas do ponto final num limite da caixa (0 sem caixa) |
| `F_drift` | maior diferença relativa entre ``F`` atualizada incrementalmente e ``F`` recalculada no ponto final |
| `F1`, `F2`, `F3` | ``F_j`` no ponto final, recalculada do zero (`NaN` além de ``m``) |
| `elapsed` | tempo de relógio da execução, em segundos (com um processo de uma *thread* por núcleo, é o tempo de CPU da execução) |

## `.meta.txt`: proveniência

Uma linha quando a parte começa e outra quando termina (as linhas se acumulam se a parte for
retomada):

```
part <i>/<N> started <data e hora> commit <hash> dirty <no|yes> julia <versão> cpu <arquitetura> threads <n> blas <n> host <máquina> eps_rel <valor> base <ProxBCDOptions(...)>
part <i>/<N> finished <data e hora> wall <segundos> s
```

`dirty` é `yes` se havia alterações não registradas em `src/` ou `experiments/` quando a parte
começou. A análise lista no resumo as máquinas, os *commits*, os `dirty` e as versões do Julia
encontrados nos `.meta.txt` da rodada.
