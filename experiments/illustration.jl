# Illustration in R² (problem of the remark on blockwise criticality of the article):
#   F_1(x) = ½(x_1 + 1)² + ½(x_2 + 1)²,  F_2(x) = ½(x_1 − 1)² + (x_2 − 1)²,  h ≡ 0,
# blocks {1} and {2}. Paths of ProxBCD and of ProxGrad (q = 1) from a few starting points, including
# x⁰ = 0, where every block step vanishes and dᵏ ≠ 0.
#
#   julia --startup-file=no --project=. experiments/illustration.jl
#
# Output: results/illustration_remark.tex (pgfplots \addplot commands: Pareto critical set, paths,
# marks at the iterates reached by a step along dᵏ) and a summary on the screen.
using LinearAlgebra
using Printf
using ProxBCD

const P = SepPower("remark", zeros(2, 2), [1.0 1.0; 1.0 2.0], [-1.0 -1.0; 1.0 1.0], [1.0, 1.0])
const H = hzero(2, 2)
const EPS = 1e-6
const STARTS = [[0.0, 0.0], [2.0, -1.5], [-2.0, 1.5], [1.5, 2.0], [-1.5, -2.0], [2.0, 0.5], [-0.5, 2.0], [0.5, -2.0]]
opt(maxit) = ProxBCDOptions(epsilon=EPS, max_iter=maxit)

# The solver keeps no path: the j-th iterate is the result of the run limited to j accepted steps
# (the method is deterministic).
function path(x0, blocks)
    final = proxbcd(P, H, x0, blocks; options=opt(typemax(Int)))
    xs = [copy(x0)]; full = [false]
    nfull = 0
    for j in 1:final.iterations
        r = proxbcd(P, H, x0, blocks; options=opt(j))
        push!(xs, r.x); push!(full, r.full_steps > nfull)
        nfull = r.full_steps
    end
    return xs, full, final
end

coords(xs) = join([@sprintf("(%.5g,%.5g)", x[1], x[2]) for x in xs], " ")
open(joinpath(@__DIR__, "..", "results", "illustration_remark.tex"), "w") do io
    # Pareto critical set: λ∇F_1 + (1 − λ)∇F_2 = 0, λ ∈ [0, 1]
    println(io, "% Pareto critical set")
    println(io, "\\addplot[gray, very thick] coordinates {",
            coords([[1 - 2λ, (2 - 3λ) / (2 - λ)] for λ in range(0, 1; length=101)]), "};")
    for (k, x0) in enumerate(STARTS)
        xa, fa, ra = path(x0, [[1], [2]])
        xq, _, rq = path(x0, [[1, 2]])
        @printf("x0 = (%5.1f, %5.1f): Algorithm 1 %s, %d steps (%d along d^k), final (%.4f, %.4f); no blocks %s, %d steps, final (%.4f, %.4f)\n",
                x0[1], x0[2], ra.status, ra.iterations, ra.full_steps, ra.x[1], ra.x[2], rq.status, rq.iterations, rq.x[1], rq.x[2])
        println(io, "% start ", k, " = (", x0[1], ", ", x0[2], "): Algorithm 1, ", ra.iterations, " steps, ", ra.full_steps, " along d^k")
        println(io, "\\addplot[black, thick] coordinates {", coords(xa), "};")
        any(fa) && println(io, "\\addplot[only marks, mark=*, mark size=1.5pt, red] coordinates {", coords(xa[fa]), "};")
        println(io, "% start ", k, ": method without blocks, ", rq.iterations, " steps")
        println(io, "\\addplot[blue, thick, dashed] coordinates {", coords(xq), "};")
    end
end
