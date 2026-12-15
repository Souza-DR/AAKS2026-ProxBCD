# Illustration in R² (problem of the remark on blockwise criticality of the article):
#   F_1(x) = ½(x_1 + 1)² + ½(x_2 + 1)²,  F_2(x) = ½(x_1 − 1)² + (x_2 − 1)²,  h ≡ 0,
# blocks {1} and {2}. Paths of ProxBCD and of ProxGrad (q = 1) from a few starting points, including
# x⁰ = 0, where every block step vanishes and dᵏ ≠ 0.
#
#   julia --startup-file=no --project=. experiments/illustration.jl
#
# Output: results/illustration_remark.tex, the two tikzpictures of the figure of the article (paths of
# ProxBCD, with block steps and steps along dᵏ in different colors, and of ProxGrad; level sets of
# F_1 and F_2; the Pareto critical set; starting and final points), and a summary on the screen.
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
num(v) = @sprintf("%.5g", v)

# Maximal runs of consecutive steps of the same kind (block step or step along dᵏ), each with its
# starting point.
function runs(xs, full)
    out = Tuple{Bool,Vector{Vector{Float64}}}[]
    for j in 2:length(xs)
        if isempty(out) || out[end][1] != full[j]
            push!(out, (full[j], [xs[j-1], xs[j]]))
        else
            push!(out[end][2], xs[j])
        end
    end
    return out
end

# Background of each panel: box [-1,1]², level sets of F_1 (circles around (-1,-1)) and F_2 (ellipses
# around (1,1) with semi-axes r and r/√2), Pareto critical set λ∇F_1 + (1 − λ)∇F_2 = 0, λ ∈ [0, 1].
function background(io)
    println(io, "\\fill[black!8] (axis cs:-1,-1) rectangle (axis cs:1,1);")
    for r in 0.5:0.5:4.0
        println(io, "\\draw[lvlA] (axis cs:-1,-1) ellipse [x radius=", num(r), ", y radius=", num(r), "];")
        println(io, "\\draw[lvlB] (axis cs:1,1) ellipse [x radius=", num(r), ", y radius=", num(r / sqrt(2)), "];")
    end
    println(io, "\\addplot[black, thick] coordinates {",
            coords([[1 - 2λ, (2 - 3λ) / (2 - λ)] for λ in range(0, 1; length=101)]), "};")
end

axis(title, ylabel) = "\\begin{axis}[width=0.5\\textwidth, height=0.5\\textwidth, xmin=-2.3, xmax=2.3, ymin=-2.3, ymax=2.3, xlabel={\$x_1\$}, " *
    (ylabel ? "ylabel={\$x_2\$}, " : "") * "title={" * title * "}, tick label style={font=\\scriptsize}, label style={font=\\scriptsize}, " *
    "title style={font=\\small}, axis on top, every axis plot/.append style={mark=none}]"

paths = map(STARTS) do x0
    xa, fa, ra = path(x0, [[1], [2]])
    xq, _, rq = path(x0, [[1, 2]])
    @printf("x0 = (%5.1f, %5.1f): Algorithm 1 %s, %d steps (%d along d^k), final (%.4f, %.4f); no blocks %s, %d steps, final (%.4f, %.4f)\n",
            x0[1], x0[2], ra.status, ra.iterations, ra.full_steps, ra.x[1], ra.x[2], rq.status, rq.iterations, rq.x[1], rq.x[2])
    (xa, fa, xq)
end

open(joinpath(@__DIR__, "..", "results", "illustration_remark.tex"), "w") do io
    println(io, "\\pgfdeclareplotmark{fstar}{\\node[star, star points=5, star point ratio=2.4, fill=black, draw=none, inner sep=0pt, minimum size=7pt]{};}")
    println(io, "\\tikzset{blkstep/.style={orange!90!black}, fullstep/.style={red!80!black}, onestep/.style={blue!75!black}, lvlA/.style={blue!35, thin}, lvlB/.style={green!45!black!45, thin, densely dashed}}")
    for (k, (title, ylabel)) in enumerate((("Algorithm~\\ref{alg:bcdcrq}", true), ("single block", false)))
        println(io, "\\begin{tikzpicture}")
        println(io, axis(title, ylabel))
        background(io)
        finals = Vector{Float64}[]
        for (xa, fa, xq) in paths
            if k == 1
                for (isfull, xs) in runs(xa, fa)
                    println(io, "\\addplot[", isfull ? "fullstep" : "blkstep", ", semithick] coordinates {", coords(xs), "};")
                end
                push!(finals, xa[end])
            else
                println(io, "\\addplot[onestep, semithick] coordinates {", coords(xq), "};")
                push!(finals, xq[end])
            end
        end
        println(io, "\\addplot[only marks, mark=*, mark size=1.4pt, black, mark options={fill=black}] coordinates {", coords(STARTS), "};")
        println(io, "\\addplot[only marks, mark=fstar, black] coordinates {", coords(finals), "};")
        println(io, "\\end{axis}")
        println(io, k == 1 ? "\\end{tikzpicture}\\hfill" : "\\end{tikzpicture}")
    end
end
