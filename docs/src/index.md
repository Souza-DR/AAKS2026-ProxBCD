# ProxBCD

`ProxBCD` é a implementação em Julia do método de descida por blocos proximal multiobjetivo
(ProxBCD, Algoritmo 1 do artigo) para o problema composto

```math
\min_{x\in\mathbb{R}^n} F(x) = \bigl(f_1(x) + h_1(x), \dots, f_m(x) + h_m(x)\bigr),
```

em que cada ``f_j`` é diferenciável com gradiente Hölder contínuo e cada ``h_j`` é convexa,
própria e semicontínua inferiormente, possivelmente não suave e com valores estendidos. O
repositório reúne também os geradores dos problemas de teste, os scripts que rodam os experimentos
numéricos do artigo e analisam os resultados, e os resultados de todas as execuções.

## Conteúdo

| Pasta | O que tem |
| --- | --- |
| `src/` | o pacote: termo convexo ``h``, subproblemas, problemas de teste, o algoritmo e o executor dos experimentos |
| `test/` | testes do pacote |
| `experiments/` | scripts que rodam a rodada do artigo, analisam os resultados e geram a ilustração em ``\mathbb{R}^2`` |
| `results/` | os arquivos produzidos por esses scripts |
| `docs/` | esta documentação |

## Por onde começar

- [Instalação e uso](instalacao.md): instalar e resolver um problema.
- [Algoritmo 1 e o código](metodo/algoritmo.md): cada passo do algoritmo e onde ele está no código.
- [Como rodar](experimentos/rodar.md) e [Números do artigo](experimentos/artigo.md): reproduzir a
  seção de experimentos.

O pacote usa só a biblioteca padrão do Julia.
