# Referência da API

## Algoritmo

```@docs
proxbcd
ProxBCDOptions
ProxBCDResult
criticality
```

## Parte convexa ``h``

```@docs
HTerm
hzero
hl1
hbox
hvalues
project_box
in_box
```

## Subproblemas

```@docs
solve_subproblem
SubSolution
min_norm_weights
```

## Parte suave ``f``

```@docs
ProxBCD.SmoothPart
nobj
nvar
reset!
jac
trial!
accept!
cost
separable
fvalues
holder
```

## Problemas de teste

```@docs
SepPower
holder3_problem
linear_power_problem
FF1
LpReg
lp_sparse_problem
lp_dense_problem
lp_blockdiag_problem
synthetic_matrix
scale_blocks
even_partition
```

## Experimentos

```@docs
METHODS
build_instance
instance_label
record_tasks
run_one
run_plan
read_rows
```

## Módulo

```@docs
ProxBCD
```
