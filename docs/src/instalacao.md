# Instalação e uso

## Instalação

O pacote não está registrado. Com Julia 1.10 ou mais recente:

```julia
using Pkg
Pkg.add(url="https://github.com/Souza-DR/AAKS2026-ProxBCD")
```

Para reproduzir os experimentos, clone o repositório e instancie o ambiente da raiz:

```
git clone https://github.com/Souza-DR/AAKS2026-ProxBCD
cd AAKS2026-ProxBCD
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. -e 'using Pkg; Pkg.test()'
```

## Exemplo

Um problema da família `holder3` (``m = 3``) com termos ``\ell_1`` de pesos diferentes, resolvido
com 20 blocos contíguos:

```julia
using ProxBCD, Random

n = 1000
P = holder3_problem(n)                       # parte suave f
H = hl1([0.1/3, 0.2/3, 0.1], n)              # h_j = μ_j ‖x‖₁
x0 = randn(MersenneTwister(1), n)
blocks = even_partition(n, 20)               # q = 20 blocos contíguos

ε = 1e-4 * criticality(P, H, x0, 1.0)        # tolerância relativa, como nos experimentos
res = proxbcd(P, H, x0, blocks; options=ProxBCDOptions(epsilon=ε))
res.status          # :critical
res.iterations      # passos aceitos
res.work            # trabalho, em passagens pelos dados
criticality(P, H, res.x, 1.0)                # ρ‖d_ρ(x)‖ recalculado do zero, ≤ ε
```

Com um único bloco, `even_partition(n, 1)`, o mesmo algoritmo é o método do gradiente proximal de
[Tanabe2019Proximal](@citet) com a busca linear do Passo 5.

Os componentes:

- a parte suave ``f`` é um [`SmoothPart`](@ref ProxBCD.SmoothPart) (ver
  [Problemas de teste](metodo/problemas.md) para as famílias prontas e para a interface de um
  problema novo);
- a parte convexa ``h`` é um [`HTerm`](@ref): ``h_j(x) = \mu_j\|x\|_1 + \delta_{[l,u]}(x)``;
- [`ProxBCDOptions`](@ref) traz ``\varepsilon``, ``\alpha``, ``\rho`` e os limites;
- [`ProxBCDResult`](@ref) traz o ponto final, o status e os contadores.
