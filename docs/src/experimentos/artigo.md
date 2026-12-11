# Números do artigo

Todo número da seção de experimentos do artigo sai de três arquivos, escritos pelos scripts de
`experiments/` a partir dos CSV da rodada de registro:

- `results/record.summary.md` (`experiments/analysis.jl`): tabelas em Markdown;
- `results/record_pp.tex` (`experiments/analysis.jl`): perfis de desempenho;
- `results/illustration_remark.tex` (`experiments/illustration.jl`): a ilustração em ``\mathbb{R}^2``.

A página [Resultados](../resultados.md) mostra o resumo da rodada que está no repositório.

## Como a análise compara os métodos

A unidade é a **instância** (configuração, tamanho e semente de dados). A razão de uma instância é
a média geométrica, sobre os pontos iniciais resolvidos pelos dois métodos, de `ProxBCD ÷
ProxGrad`; um grupo de instâncias relata a média geométrica das razões das suas instâncias, a menor
e a maior, e quantas ficam abaixo e acima de 1 (abaixo de 1: `ProxBCD` mais barato). Instâncias sem
ponto inicial resolvido pelos dois métodos não entram nas razões e aparecem só nas contagens de
execuções resolvidas. Uma execução é resolvida quando `success = true`. As classes são:
regressão acoplada (`lp_sparse`, `lp_dense`, `lp_blockdiag`), separável (`holder3`, `linpow`) e
`ff1`. Tamanho grande: ``n = 5000`` (`lp_dense`: 1000).

## Onde está cada número

| No artigo | No arquivo |
| --- | --- |
| execuções que pararam no Passo 6, que atingiram o limite de trabalho e que falharam na busca, por método | `record.summary.md`, seção *Checks*, linhas `statuses of ProxBCD` e `statuses of ProxGrad` |
| confirmação de ``\rho\|d_\rho(x)\|\le\varepsilon`` recalculado no ponto final | *Checks*, `solved runs whose recomputed criticality exceeds ε` (deve ser 0) |
| avaliações de ``F`` por iteração (mediana, percentil 95, máximo) | seção *Points where F is evaluated per iteration* |
| visitas ao Passo 6 num ponto não ``\varepsilon``-crítico, visitas com ``\rho\|d^k\|\ge\sqrt q\,\varepsilon``, fração das iterações ao longo de ``d^k`` | seção *Steps along d^k (Step 6) of ProxBCD* |
| tabela de razões de trabalho por classe e versão de ``h`` (com as linhas ``p = 1.5`` e ``p = 2``) | seções *By class and version of h* (coluna `work ratio` e `instances below / above 1`) e *Coupled lp by exponent p* |
| execuções resolvidas por classe e versão, por método | as mesmas seções, coluna `solved ProxBCD / ProxGrad` |
| tabela de razões de trabalho por família e versão (média, menor e maior) | seção *By family and version*, colunas `work ratio` e `min – max over instances` |
| razão sobre todas as instâncias, número de instâncias abaixo e acima de 1 | linha `all` da seção *By class and version of h* |
| perfis de desempenho [Dolan2002Benchmarking](@cite) (fração mais barata, até o dobro, resolvidos) | `record_pp.tex`: comentários `% ProxBCD: cheapest …, tau 2 …, solved …` de cada grupo (`all`, `V1`, `V2box`, `V2l1`) e os comandos `\addplot` das curvas |
| razão só dos gradientes, razão dos pontos em que ``F`` é avaliada, razão dos tempos de CPU | colunas `gradient work ratio`, `F evaluations ratio` e `CPU time ratio` das tabelas |
| efeito da reutilização de gradientes na classe separável | seção *Gradient cache on separable f* |
| pontos finais: pares resolvidos pelos dois, não dominados, dominados, diferença relativa dos ``F_j`` | seção *Final points, same starting point, solved by both* |
| horas de CPU da rodada | *Checks*, `CPU hours` |
| máquina, *commit* e versão do Julia | cabeçalho do resumo (lido dos `.meta.txt`) |
| ilustração da observação sobre criticidade por blocos | `illustration_remark.tex` |

## Reprodutibilidade

Os orçamentos são determinísticos (`max_work` em passagens pelos dados), de modo que uma execução
não depende da carga da máquina; `max_time` é só uma salvaguarda. Numa mesma máquina e no mesmo
*commit*, as execuções se repetem exatamente (exceto o tempo). Em processadores diferentes, os arredondamentos podem
mudar a trajetória em algumas execuções, sobretudo na família `holder3`; os números do artigo são
os da rodada registrada em `results/`.
