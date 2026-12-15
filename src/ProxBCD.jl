"""
    ProxBCD

Proximal block coordinate descent method (ProxBCD, Algorithm 1 of the article) for the composite
multiobjective problem

    min F(x) = (f_1(x) + h_1(x), …, f_m(x) + h_m(x)),

with `f_j` differentiable with Hölder continuous gradient and `h_j` convex, possibly nonsmooth and
extended-valued. Code of the numerical experiments of the article: the method, the test problems
and the experiment runner.
"""
module ProxBCD

using Dates
using LinearAlgebra
using Printf
using Random
using SparseArrays

export HTerm, hzero, hl1, hbox, hvalues, project_box, in_box
export SubSolution, solve_subproblem, min_norm_weights
export SmoothPart, nobj, nvar, reset!, jac, trial!, accept!, cost, separable, fvalues, holder
export SepPower, holder3_problem, linear_power_problem, FF1, LpReg, lp_sparse_problem, lp_dense_problem,
       lp_blockdiag_problem, synthetic_matrix, scale_blocks, even_partition
export ProxBCDOptions, ProxBCDResult, proxbcd, criticality
export METHODS, build_instance, instance_label, record_tasks, run_one, run_plan, read_rows

include("hterm.jl")
include("subproblem.jl")
include("problems.jl")
include("solver.jl")
include("experiments.jl")

end # module
