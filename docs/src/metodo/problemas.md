# Problemas de teste

Os problemas de teste estão em `src/problems.jl`; a montagem das instâncias dos experimentos
(versões de ``h``, partição, pontos iniciais) está em `src/experiments.jl`
([`build_instance`](@ref)).

## Interface de um problema

A parte suave ``f = (f_1,\dots,f_m)`` é um subtipo de [`SmoothPart`](@ref ProxBCD.SmoothPart) que
guarda os dados do seu ponto corrente (resíduos, somas), para que um gradiente parcial e um ponto
de teste num bloco custem só a parte dos dados que o bloco toca. Um problema novo implementa
[`nobj`](@ref), [`nvar`](@ref), [`reset!`](@ref), [`jac`](@ref), [`trial!`](@ref),
[`accept!`](@ref), [`fvalues`](@ref) e [`holder`](@ref), e, se quiser, [`cost`](@ref) e
[`separable`](@ref).

## Famílias

| Família | ``m`` | ``f_j`` | Construtor |
| --- | --- | --- | --- |
| `holder3` | 3 | ``\frac{1}{1+\beta_j}\sum_r w_{j,r}\lvert x_r - c^{(j)}_r\rvert^{1+\beta_j}``, ``\beta = (0.3, 0.6, 0.9)`` | [`holder3_problem`](@ref) |
| `linpow` | 2 | ``\langle a_j, x\rangle + \frac{1}{p}\sum_l\lvert x_l\rvert^p``, ``p = 1.5`` | [`linear_power_problem`](@ref) |
| `ff1` | 2 | ``1 - e^{-\lVert x \mp a\rVert^2}``, ``a = n^{-1/2}\mathbf{1}`` | [`FF1`](@ref) |
| `lp_sparse` | 2 | ``\frac{1}{p}\lVert A_jx - b_j\rVert_p^p``, ``A_j`` esparsa | [`lp_sparse_problem`](@ref) |
| `lp_dense` | 2 | o mesmo, ``A_j`` densa ``2n\times n`` | [`lp_dense_problem`](@ref) |
| `lp_blockdiag` | 2 | o mesmo, ``A_j`` bloco-diagonal mais acoplamento esparso | [`lp_blockdiag_problem`](@ref) |

`holder3` e `linpow` são [`SepPower`](@ref) (separáveis); as três famílias ``\ell_p`` são
[`LpReg`](@ref). Para ``p\in(1,2)`` o gradiente de ``\frac1p\|\cdot\|_p^p`` é ``(p-1)``-Hölder
contínuo. As famílias `linpow`, `ff1`, `lp_sparse` e `lp_dense` são geradas como os problemas de
teste de [Calderon2026Block](@citet).

### Geradores

- **`holder3`**: ``w_{j,r}\sim U(0.5, 1.5)``; centros ``c^{(1)} = 0``, ``c^{(2)} = 1``,
  ``c^{(3)} = -1``, mais ruído ``N(0, 0.1^2)``; sequência `MersenneTwister(seed)`.
- **`linpow`**: a partição contígua em ``q = 20`` grupos atribui o grupo ``k`` ao objetivo
  ``\operatorname{mod1}(k, m)``; ``a_j`` é ``N(0,1)`` nos grupos do objetivo ``j`` e
  `overlap` ``\cdot N(0,1)`` nos outros. Com `overlap = 0` e ``x = 0``, todo bloco próprio é
  Pareto crítico e o espaço todo não é.
- **`ff1`**: sem dados aleatórios.
- **`lp_sparse`**: para ``n = 1000``, ``A_1`` tem 3000 linhas e densidade 0.005 (``n = 5000``:
  15000 linhas, densidade 0.001), sem coluna nula ([`synthetic_matrix`](@ref)); grupos de 50
  (``n = 1000``) ou 100 colunas escalados de ``1`` a ``10^c`` ([`scale_blocks`](@ref)); ``A_2``
  com outra semente e as mesmas escalas; ``b_j\sim N(0,1)``. A semente de dados ``s > 1`` soma
  ``1000(s-1)`` às três sementes.
- **`lp_dense`**: ``A_j`` com entradas ``N(0, 1/(2n))``, ``b_j\sim N(0,1)``; com `param` ``> 1``,
  10 grupos de colunas escalados geometricamente de 1 a `param`.
- **`lp_blockdiag`**: ``A_j = (B_j + C_j)D``, ``B_j`` bloco-diagonal com um bloco denso
  ``2n_i\times n_i`` por grupo da partição contígua em ``q = 20`` grupos (entradas
  ``N(0, 1/(2n_i))``), ``C_j`` acoplamento esparso de densidade `coupling` ``= 10^{-3}``, ``D``
  escalas ``10^{(\sigma/2)(i-1)/(q-1)}`` no grupo ``i``; as constantes de Lipschitz dos blocos se
  espalham por ``\sigma`` = `spread` ordens de grandeza.

## Versões de ``h``

| Versão | ``h_j`` | Construtor |
| --- | --- | --- |
| V1 | ``0`` | [`hzero`](@ref) |
| V2box | ``\delta_{[l,u]}``, a mesma caixa para todos os objetivos | [`hbox`](@ref) |
| V2l1 | ``\mu_j\|\cdot\|_1``, ``\mu_j = 0.1\,j/m`` | [`hl1`](@ref) |

A caixa de V2box foi escolhida para que algumas restrições fiquem ativas nas soluções:
``[-0.5, 0.5]^n`` em `holder3` e `linpow`; ``[-1/\sqrt n,\ 0.2/\sqrt n]^n`` em `ff1`;
``[-0.5/D_l,\ 0.5/D_l]`` na coordenada ``l`` das famílias ``\ell_p``, com ``D_l`` a escala da coluna
``l`` (``D_l = 1`` em `lp_dense`).

## Instâncias dos experimentos

Uma instância é descrita por um `NamedTuple`, por exemplo
`(family=:lp_sparse, n=1000, version=:V2l1, c=1.0, p=1.5, seed=2)`; o rótulo usado nos arquivos de
resultados é [`instance_label`](@ref), os pares `chave=valor` separados por `;`. Campos:
`family`, `n`, `version`, os parâmetros da família (`overlap`; `c`, `p`; `p`, `param`; `spread`,
`p`), e os opcionais `seed` (semente dos dados, 1 se ausente), `q` (número de blocos, 20 se
ausente).

- **Partição inicial**: ``q = 20`` blocos contíguos ([`even_partition`](@ref)).
- **Pontos iniciais**: o ponto ``k`` é ``z/D`` projetado na caixa, com ``z`` normal padrão gerado
  por `MersenneTwister(1000 + k)` e ``D`` as escalas das colunas (`lp_sparse`, `lp_blockdiag`) ou
  ``\sqrt n`` (`ff1`); ``D = 1`` nas outras famílias.

A coleção do artigo (16 configurações, três versões, dois tamanhos, cinco sementes de dados e 40
pontos iniciais por semente) é gerada por [`record_tasks`](@ref); ver
[Como rodar](../experimentos/rodar.md).
