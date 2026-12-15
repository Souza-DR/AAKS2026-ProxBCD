# API reference

## Algorithm

```@docs
proxbcd
ProxBCDOptions
ProxBCDResult
criticality
```

## Convex part ``h``

```@docs
HTerm
hzero
hl1
hbox
hvalues
project_box
in_box
```

## Subproblems

```@docs
solve_subproblem
SubSolution
min_norm_weights
```

## Smooth part ``f``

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

## Test problems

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

## Experiments

```@docs
METHODS
build_instance
instance_label
record_tasks
run_one
run_plan
read_rows
```

## Module

```@docs
ProxBCD
```
