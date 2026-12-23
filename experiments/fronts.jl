# Final points of ProxBCD (q = 20) and of ProxGrad (q = 1) in the objective space, with the Pareto
# front, on four convex instances with two objectives of the record round (figure of the final
# points of the article). The final points are read from the CSV files; no run of the solver is made.
#
#   julia --startup-file=no --project=. experiments/fronts.jl [name] [dir]
#
# name = CSV prefix (default record; files <dir>/<name>_part*.csv, or <dir>/<name>.csv),
# dir = default results/.
#
# Instances: version V1 (h ≡ 0), larger size, first instance of its configuration (label without
# `seed`), 40 starting points, all runs stopped with status `critical`. One configuration of each
# convex family with two objectives; in lp_sparse and lp_dense, the configuration in which the parts
# of the front reached by the two methods differ the most in extent.
#
# Pareto front: the objectives are strictly convex, so the minimizer x(λ) of λF_1 + (1 − λ)F_2 is
# Pareto optimal for every λ ∈ [0, 1]. The curve joins the points F(x(λ_k)),
# λ_k = (1 − cos(πk/24))/2, k = 0, …, 24. The weighted sums are minimized here, not by the solver:
# normal equations (p = 2), a Newton-type method with conjugate gradients (lp_blockdiag, p = 1.5)
# and closed form (linpow).
#
# Shaded region (values of F away from the front): image of the surface x = X_i + 1.4 τ² d,
# τ ∈ [0, 1], where X_5, …, X_29 are the 25 minimizers, X_1, …, X_4 and X_30, …, X_33 continue the
# two ends of this curve along straight lines, and d goes from the midpoint of x(0) and x(1) to the
# first starting point of the instance. The region is drawn as one polygon, through the values of F
# at the boundary nodes of the mesh 33 × 22 (τ = k/21) of this surface: F is continuous, so every
# point that the image of the boundary winds around is a value of F on the surface.
#
# Output: <dir>/<name>_fronts.tex (standalone document, pgfplots; pdflatex gives the figure), and a
# summary on the screen.
using LinearAlgebra
using Printf
using SparseArrays
using ProxBCD

const NAME = length(ARGS) >= 1 ? ARGS[1] : "record"
const RES = length(ARGS) >= 2 ? ARGS[2] : normpath(joinpath(@__DIR__, "..", "results"))
const ALG = "ProxBCD"
const NOB = "ProxGrad"
const LAMBDAS = [(1 - cos(pi * k / 24)) / 2 for k in 0:24]

# (instance, title of the panel)
const PANELS = [
    ((family=:lp_sparse, n=5000, version=:V1, c=1.0, p=2.0), raw"\texttt{lp\_sparse}, $n=5000$, $c=1$, $p=2$"),
    ((family=:lp_dense, n=1000, version=:V1, p=2.0, param=10.0), raw"\texttt{lp\_dense}, $n=1000$, $\gamma=10$, $p=2$"),
    ((family=:lp_blockdiag, n=5000, version=:V1, spread=2.0, p=1.5), raw"\texttt{lp\_blockdiag}, $n=5000$, $\sigma=2$, $p=1.5$"),
    ((family=:linpow, n=5000, version=:V1, overlap=0.0), raw"\texttt{linpow}, $n=5000$, $\omega=0$"),
]

# ---- minimizers of the weighted sums --------------------------------------------------------------
# `weighted_sums(P, blocks)` returns the minimizers x(λ) of λf_1 + (1 − λ)f_2, λ in LAMBDAS, and the
# largest norm of the gradient of the weighted sum at them, relative to the gradient at x = 0.

# linpow: f_j(x) = ⟨a_j, x⟩ + Σ_r |x_r|^(1+β)/(1+β), so x_r = −sign(g_r)|g_r|^(1/β), g = λa_1 + (1 − λ)a_2.
function weighted_sums(P::SepPower, blocks)
    @assert all(==(1), P.w) && all(iszero, P.c) && all(==(P.β[1]), P.β)
    β = P.β[1]
    xs = Vector{Float64}[]
    res = 0.0
    for λ in LAMBDAS
        g = λ .* P.a[1, :] .+ (1 - λ) .* P.a[2, :]
        x = -sign.(g) .* abs.(g) .^ (1 / β)
        push!(xs, x)
        res = max(res, norm(g .+ sign.(x) .* abs.(x) .^ β) / norm(g))
    end
    return xs, res
end

# ℓ_p regression: f_j(x) = ‖A_j x − b_j‖_p^p / p, the same p in the two objectives.
function weighted_sums(P::LpReg, blocks)
    p = P.p[1]
    @assert all(==(p), P.p)
    xs = Vector{Float64}[]
    res = 0.0
    if p == 2          # normal equations, by Cholesky
        A = nnz(P.A[1]) > 0.2 * length(P.A[1]) ? Matrix.(P.A) : P.A
        G = [Aj' * Aj for Aj in A]
        c = [A[j]' * P.b[j] for j in 1:2]
        for λ in LAMBDAS
            H = λ * G[1] + (1 - λ) * G[2]
            rhs = λ * c[1] + (1 - λ) * c[2]
            x = cholesky(Symmetric(H)) \ rhs
            push!(xs, x)
            res = max(res, norm(H * x - rhs) / norm(rhs))
        end
        return xs, res
    end
    # p < 2: φ(x) = Σ_i w_i|r_i|^p / p, r = Ax − b (rows of A_1 with weight λ, of A_2 with 1 − λ).
    # The direction s solves AᵀDA s = −∇φ, D = diag(w_i|r_i|^(p−2)), by conjugate gradients. The
    # step 1 along s minimizes a quadratic upper bound of φ, and the step 1/(p − 1) is Newton's,
    # which oscillates in the coordinates with r_i near 0: the step taken minimizes φ along s
    # between the two (bisection on the derivative, φ is convex). Preconditioner: the dense
    # diagonal blocks of the A_j (block i owns the rows 2·first(i) − 1 : 2·last(i), see
    # `lp_blockdiag_problem`). Each λ starts from the minimizer of the previous one.
    startswith(P.name, "lp-blockdiag") || error("p < 2 is implemented for the family lp_blockdiag only")
    A = vcat(P.A...)
    b = vcat(P.b...)
    n1 = length(P.b[1])
    rows = [vcat(r, n1 .+ r) for r in (2 * first(bl) - 1:2 * last(bl) for bl in blocks)]
    D = [Matrix(A[rows[k], bl]) for (k, bl) in enumerate(blocks)]
    x = zeros(nvar(P))
    for λ in LAMBDAS
        w = [i <= n1 ? λ : 1 - λ for i in eachindex(b)]
        dφ(r) = w .* sign.(r) .* abs.(r) .^ (p - 1)
        ∇φ(r) = A' * dφ(r)
        r = A * x - b
        g = ∇φ(r)
        g0 = norm(∇φ(-b))
        for _ in 1:100
            norm(g) <= 1e-9 * g0 && break
            d = w .* max.(abs.(r), 1e-12) .^ (p - 2)
            C = [cholesky(Symmetric(D[k]' * (d[rows[k]] .* D[k]))) for k in eachindex(blocks)]
            function prec(v)
                z = similar(v)
                for (k, bl) in enumerate(blocks)
                    z[bl] = C[k] \ v[bl]
                end
                return z
            end
            s = pcg(v -> A' * (d .* (A * v)), -g, prec)
            As = A * s
            slope(t) = dot(As, dφ(r .+ t .* As))
            lo, hi = 1.0, 1 / (p - 1)
            if slope(hi) <= 0
                lo = hi
            elseif slope(lo) < 0
                for _ in 1:30
                    t = (lo + hi) / 2
                    slope(t) > 0 ? (hi = t) : (lo = t)
                end
            end
            t = lo
            x .+= t .* s
            r .+= t .* As
            g = ∇φ(r)
        end
        push!(xs, copy(x))
        res = max(res, norm(g) / g0)
    end
    return xs, res
end

# Preconditioned conjugate gradients for Hs = c; `H` and the preconditioner `M` are functions.
function pcg(H, c, M; tol=1e-3, maxit=500)
    s = zero(c)
    r = copy(c)
    z = M(r)
    q = copy(z)
    rz = dot(r, z)
    for _ in 1:maxit
        Hq = H(q)
        a = rz / dot(q, Hq)
        s .+= a .* q
        r .-= a .* Hq
        norm(r) <= tol * norm(c) && break
        z = M(r)
        rz, old = dot(r, z), rz
        q = z .+ (rz / old) .* q
    end
    return s
end

# ---- shaded region --------------------------------------------------------------------------------
# Values of F at the boundary nodes of the mesh described in the header, in the order of the boundary.
function boundary(F, xs, x0)
    L = norm(xs[end] - xs[1])
    ext(a, b) = [a + t * L * (a - b) / norm(a - b) for t in (1.0, 0.6, 0.3, 0.12)]
    X = vcat(ext(xs[1], xs[5]), xs, reverse(ext(xs[end], xs[end-4])))
    d = x0 - (xs[1] + xs[end]) / 2
    node(i, k) = F(X[i] + 1.4 * (k / 21)^2 * d)
    return vcat([node(i, 0) for i in 1:33], [node(33, k) for k in 1:21], [node(i, 21) for i in 32:-1:1],
                [node(1, k) for k in 20:-1:1])
end

# Polygon clipped to the box [lo, hi] (Sutherland–Hodgman), so that the coordinates written stay
# near the window of the panel.
function clip(poly, lo, hi)
    for (ax, bound, keep) in ((1, lo[1], 1), (1, hi[1], -1), (2, lo[2], 1), (2, hi[2], -1))
        out = eltype(poly)[]
        for (a, b) in zip(poly, circshift(poly, -1))
            ia, ib = keep * (a[ax] - bound) >= 0, keep * (b[ax] - bound) >= 0
            ia && push!(out, a)
            if ia != ib
                t = (bound - a[ax]) / (b[ax] - a[ax])
                push!(out, (a[1] + t * (b[1] - a[1]), a[2] + t * (b[2] - a[2])))
            end
        end
        poly = out
    end
    return poly
end

# ---- data of the panels ---------------------------------------------------------------------------
files = filter(f -> occursin(Regex("^" * NAME * "(_part\\d+)?\\.csv\$"), f), readdir(RES))
labels = Set(instance_label(spec) for (spec, _) in PANELS)
rows = [r for f in files for r in read_rows(joinpath(RES, f)) if r["instance"] in labels]

function panel(spec)
    t0 = time()
    label = instance_label(spec)
    final = Dict(v => sort([r for r in rows if r["instance"] == label && r["method"] == v]; by=r -> parse(Int, r["start"]))
                 for v in (ALG, NOB))
    for v in (ALG, NOB)
        @assert [parse(Int, r["start"]) for r in final[v]] == 1:40 "40 starting points expected"
        @assert all(r -> r["status"] == "critical", final[v]) "a run did not stop with status critical"
    end
    points(v) = [(parse(Float64, r["F1"]), parse(Float64, r["F2"])) for r in final[v]]
    P, H, blocks, x0_of = build_instance(spec)
    F(x) = Tuple(fvalues(P, x) .+ hvalues(H, x))
    xs, res = weighted_sums(P, blocks)
    front = F.(xs)
    lo = (minimum(first, front), minimum(last, front))
    hi = (maximum(first, front), maximum(last, front))
    rg = hi .- lo
    region = clip(boundary(F, xs, x0_of(1)), lo .- 0.56 .* rg, hi .+ 0.56 .* rg)
    println(label)
    @printf("  weighted sums: largest relative norm of the gradient %.1e; front from F = (%.6g, %.6g) to (%.6g, %.6g)\n",
            res, front[1]..., front[end]...)
    for v in (ALG, NOB)
        f1 = first.(points(v))
        @printf("  %-8s %d final points, F_1 in [%.6g, %.6g]: %.1f%% of the range of F_1 on the front\n", v, length(f1),
                minimum(f1), maximum(f1), 100 * (maximum(f1) - minimum(f1)) / rg[1])
    end
    @printf("  %.1f s\n", time() - t0)
    return (; front, region, alg=points(ALG), nob=points(NOB), xmin=lo[1] - 0.06rg[1], xmax=hi[1] + 0.06rg[1],
            ymin=lo[2] - 0.06rg[2], ymax=hi[2] + 0.06rg[2])
end

coords(ps) = join([@sprintf("(%.6g,%.6g)", p...) for p in ps], " ")

# The single-block method is drawn first, with larger open marks, so that a coincident point of
# Algorithm 1 (small filled mark) shows inside it.
open(joinpath(RES, NAME * "_fronts.tex"), "w") do io
    println(io, raw"""
    \documentclass[border=1pt]{standalone}
    \usepackage{amsmath,pgfplots}\usetikzlibrary{calc}\usepgfplotslibrary{groupplots}\pgfplotsset{compat=1.17}
    \definecolor{cb}{HTML}{257DE0}\definecolor{ca}{HTML}{F47230}\definecolor{creg}{HTML}{E6E9ED}
    \begin{document}\begin{tikzpicture}
    \begin{groupplot}[group style={group size=2 by 2,horizontal sep=1.35cm,vertical sep=1.6cm},width=6.9cm,height=5.2cm,axis on top,tick label style={font=\scriptsize},label style={font=\small},title style={font=\footnotesize,yshift=-4pt},xlabel={$F_1$},ylabel={$F_2$},scaled ticks=false,/pgf/number format/1000 sep={},xlabel style={yshift=3pt},ylabel style={yshift=-4pt}]""")
    for (spec, title) in PANELS
        d = panel(spec)
        println(io, "\\nextgroupplot[title={", title, "},", @sprintf("xmin=%g,xmax=%g,ymin=%g,ymax=%g]", d.xmin, d.xmax, d.ymin, d.ymax))
        println(io, "\\addplot[fill=creg,draw=none] coordinates {", coords(d.region), "} -- cycle;")
        println(io, "\\addplot[black,line width=.9pt] coordinates {", coords(d.front), "};")
        println(io, "\\addplot[only marks,mark=o,mark size=2pt,cb,line width=.6pt] coordinates {", coords(d.nob), "};")
        println(io, "\\addplot[only marks,mark=*,mark size=1.1pt,ca] coordinates {", coords(d.alg), "};")
    end
    println(io, raw"""
    \end{groupplot}
    \node[font=\small,anchor=north] at ($(group c1r2.south)!.5!(group c2r2.south)+(0,-1cm)$) {\tikz\draw[black,line width=.9pt](0,.08)--(.5,.08); Pareto front\quad \tikz\draw[cb,line width=.6pt](0,0) circle(2pt); Single-block method\quad \tikz\fill[ca](0,0) circle(1.3pt); Algorithm 1, $q=20$\quad \tikz\fill[creg](0,0) rectangle(.35,.2); values of $F$};
    \end{tikzpicture}\end{document}""")
end
