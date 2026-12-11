# ProxBCD

[![Documentação](https://img.shields.io/badge/docs-pt-blue.svg)](https://souza-dr.github.io/AAKS2026-ProxBCD/)

Implementação em Julia do método de descida por blocos proximal multiobjetivo (ProxBCD) para
problemas compostos F = f + h, com f de gradiente Hölder contínuo e h convexa, e os
experimentos numéricos do artigo de Amaral, Assunção, Krulikovski e Souza.

A [documentação](https://souza-dr.github.io/AAKS2026-ProxBCD/) descreve o algoritmo e o código, os
problemas de teste, os arquivos de resultados e de onde sai cada número do artigo.

## Instalação

```julia
using Pkg
Pkg.add(url="https://github.com/Souza-DR/AAKS2026-ProxBCD")
```

## Reproduzir os experimentos

```
git clone https://github.com/Souza-DR/AAKS2026-ProxBCD
cd AAKS2026-ProxBCD
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. experiments/analysis.jl record      # tabelas e perfis a partir de results/
julia --project=. experiments/illustration.jl         # ilustração em R²
```

Rodar de novo as 38 400 execuções: ver [Como rodar](https://souza-dr.github.io/AAKS2026-ProxBCD/experimentos/rodar.html).

## Licença

MIT (ver `LICENSE`).
