# Como rodar

Todos os comandos partem da raiz do repositório, com o ambiente instanciado
(`julia --project=. -e 'using Pkg; Pkg.instantiate()'`).

## A rodada do artigo

A rodada de registro compara `ProxBCD` (``q = 20``) e `ProxGrad` (``q = 1``) na coleção de
[`record_tasks`](@ref): 16 configurações com ``h\equiv 0``, cada uma nas versões V1, V2box e V2l1,
em dois tamanhos, com cinco sementes de dados e 40 pontos iniciais por semente (`ff1`, sem dados
aleatórios: uma instância e 200 pontos iniciais). São 456 instâncias e 19 200 tarefas; cada tarefa
(instância e ponto inicial) roda os dois métodos, no mesmo processo, em 38 400 execuções.

Configurações (``n`` dos dois tamanhos entre parênteses):

| Família | Parâmetros | ``n`` |
| --- | --- | --- |
| `holder3` | — | 5000, 1000 |
| `linpow` | `overlap` ∈ {0, 0.5} | 5000, 1000 |
| `ff1` | — | 5000, 1000 |
| `lp_sparse` | `c` ∈ {0, 1}, `p` ∈ {1.5, 2} | 5000, 1000 |
| `lp_dense` | `p` ∈ {1.5, 2}, `param` ∈ {1, 10} | 1000, 300 |
| `lp_blockdiag` | `spread` ∈ {2, 4}, `p` ∈ {1.5, 2} | 5000, 1000 |

Parâmetros: ``\rho = 1``, ``\alpha = 10^{-4}``, ``\varepsilon = 10^{-4}\rho\|d_\rho(x^0)\|``,
`max_work = 5e4`, `max_backtracks = 80` (`experiments/run.jl`).

A rodada é dividida em partes independentes: a parte `i` de `N` roda as tarefas de posição ``j``
com `mod1(j, N) == i` e escreve `results/<nome>_part<i>.csv` e `.meta.txt`. Num Linux, o script
`experiments/run_parts.sh` lança uma parte por núcleo físico, cada uma num processo de uma
*thread* fixado no seu núcleo:

```
PLAN=record NAME=record bash experiments/run_parts.sh
```

ou, para uma parte só:

```
julia --startup-file=no --project=. experiments/run.jl record record 1 64
```

Uma parte interrompida pode ser retomada com o mesmo comando: as execuções já gravadas no CSV são
puladas. O custo total é de algumas centenas de horas de CPU; os tempos de CPU das execuções estão
na coluna `elapsed` dos arquivos de resultados.

O plano `pilot` (um ponto inicial por configuração e versão do tamanho menor: 48 tarefas, 96
execuções) usa os mesmos parâmetros e
roda em poucos minutos com um processo por núcleo.

## A análise

```
julia --startup-file=no --project=. experiments/analysis.jl record
```

lê `results/record_part*.csv` e escreve `results/record.summary.md` (tabelas) e
`results/record_pp.tex` (perfis de desempenho em pgfplots). O que cada tabela mede está em
[Números do artigo](artigo.md).

## A ilustração em ``\mathbb{R}^2``

```
julia --startup-file=no --project=. experiments/illustration.jl
```

escreve `results/illustration_remark.tex`: o conjunto Pareto crítico e as trajetórias de
`ProxBCD` (blocos ``\{1\}`` e ``\{2\}``) e `ProxGrad` no problema da observação sobre criticidade
por blocos do artigo, ``F_1(x) = \frac12(x_1+1)^2 + \frac12(x_2+1)^2``,
``F_2(x) = \frac12(x_1-1)^2 + (x_2-1)^2``, ``h\equiv0``, a partir de oito pontos iniciais (em
vermelho, os iterados obtidos por um passo ao longo de ``d^k``). Roda em segundos.

## Testes

```
julia --project=. -e 'using Pkg; Pkg.test()'
```
