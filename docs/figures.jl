# Writes docs/src/assets/trajectories.svg, the figure of the page on blocks, from
# results/illustration_remark.tex (written by experiments/illustration.jl, the tikzpictures of the
# figure of the article): the same coordinates and colors, drawn as SVG text, with no plotting package.

# Colors of the article (xcolor mixes): orange!90!black, red!80!black, blue!75!black, blue!35,
# green!45!black!45, black!8.
const _BLOCK, _FULL, _ONE = "#e67300", "#cc0000", "#0000bf"
const _LVL1, _LVL2, _BOX = "#a6a6ff", "#8cc08c", "#ebebeb"

const _PAIR = r"\(([-0-9.eE+]+),([-0-9.eE+]+)\)"

_points(line) = [(parse(Float64, m[1]), parse(Float64, m[2])) for m in eachmatch(_PAIR, line)]

# Each panel of the figure of the article (one tikzpicture): Pareto critical set, paths (segments
# with their color: block step, step along d^k, method with a single block), starting points and final
# points, classified by the pgfplots options.
function _read_illustration(file)
    panels = []
    for l in eachline(file)
        if startswith(l, "\\begin{tikzpicture}")
            push!(panels, (curve=Tuple{Float64,Float64}[], paths=Tuple{String,Vector{Tuple{Float64,Float64}}}[],
                           starts=Tuple{Float64,Float64}[], finals=Tuple{Float64,Float64}[]))
        end
        startswith(l, "\\addplot[") || continue
        opts = l[1:findfirst(']', l)]
        pts = _points(l)
        P = panels[end]
        if occursin("fstar", opts)
            append!(P.finals, pts)
        elseif occursin("mark=*", opts)
            append!(P.starts, pts)
        elseif occursin("blkstep", opts)
            push!(P.paths, (_BLOCK, pts))
        elseif occursin("fullstep", opts)
            push!(P.paths, (_FULL, pts))
        elseif occursin("onestep", opts)
            push!(P.paths, (_ONE, pts))
        elseif occursin("black, thick", opts)
            append!(P.curve, pts)
        end
    end
    return panels
end

function write_trajectories_svg(resdir, outfile)
    file = joinpath(resdir, "illustration_remark.tex")
    isfile(file) || return false
    panels = _read_illustration(file)
    length(panels) == 2 || return false

    lim = 2.3; side = 260.0; left = 42.0; gap = 46.0; top = 26.0
    W = left + 2side + gap + 12
    legy = top + side + 48                     # first row of the legend
    H = legy + 3 * 20 + 6
    f(v) = string(round(v; digits=2))
    sc = side / (2lim)
    pt(ox, (x, y)) = (ox + (x + lim) * sc, top + (lim - y) * sc)
    poly(ox, ps) = join((let (a, b) = pt(ox, p); f(a) * "," * f(b) end for p in ps), " ")
    star(cx, cy, r) = join((let θ = -π/2 + k * π/5, ρ = iseven(k) ? r : r / 2.4
                                f(cx + ρ * cos(θ)) * "," * f(cy + ρ * sin(θ)) end for k in 0:9), " ")
    line(io, ox, ps, color, extra="") =
        println(io, """<polyline points="$(poly(ox, ps))" fill="none" stroke="$color" stroke-width="1.6" stroke-linejoin="round" $extra/>""")

    open(outfile, "w") do io
        println(io, """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 $(f(W)) $(f(H))" font-family="sans-serif" font-size="11">""")
        println(io, """<rect width="100%" height="100%" fill="white"/>""")
        for (k, title) in enumerate(("Algorithm 1", "single block"))
            ox = left + (k - 1) * (side + gap)
            println(io, """<clipPath id="c$k"><rect x="$(f(ox))" y="$(f(top))" width="$(f(side))" height="$(f(side))"/></clipPath>""")
            println(io, """<g clip-path="url(#c$k)">""")
            println(io, """<polygon points="$(poly(ox, [(-1,-1), (1,-1), (1,1), (-1,1)]))" fill="$_BOX"/>""")
            for r in 0.5:0.5:4.0                 # level sets of F_1 and F_2, as in the article
                (a, b) = pt(ox, (-1, -1)); (c, d) = pt(ox, (1, 1))
                println(io, """<ellipse cx="$(f(a))" cy="$(f(b))" rx="$(f(r * sc))" ry="$(f(r * sc))" fill="none" stroke="$_LVL1" stroke-width="0.8"/>""")
                println(io, """<ellipse cx="$(f(c))" cy="$(f(d))" rx="$(f(r * sc))" ry="$(f(r / sqrt(2) * sc))" fill="none" stroke="$_LVL2" stroke-width="0.8" stroke-dasharray="3 2"/>""")
            end
            P = panels[k]
            println(io, """<polyline points="$(poly(ox, P.curve))" fill="none" stroke="black" stroke-width="2.2"/>""")
            for (color, ps) in P.paths
                line(io, ox, ps, color)
            end
            for s in P.starts
                (a, b) = pt(ox, s)
                println(io, """<circle cx="$(f(a))" cy="$(f(b))" r="2.6" fill="black"/>""")
            end
            for s in P.finals
                (a, b) = pt(ox, s)
                println(io, """<polygon points="$(star(a, b, 5.0))" fill="black"/>""")
            end
            println(io, "</g>")
            # frame, ticks, labels, title
            println(io, """<rect x="$(f(ox))" y="$(f(top))" width="$(f(side))" height="$(f(side))" fill="none" stroke="black"/>""")
            for t in -2:2
                (a, b) = pt(ox, (t, -lim)); (c, d) = pt(ox, (-lim, t))
                println(io, """<line x1="$(f(a))" y1="$(f(b))" x2="$(f(a))" y2="$(f(b - 4))" stroke="black"/>""")
                println(io, """<text x="$(f(a))" y="$(f(b + 14))" text-anchor="middle">$(t < 0 ? "−" * string(-t) : t)</text>""")
                println(io, """<line x1="$(f(c))" y1="$(f(d))" x2="$(f(c + 4))" y2="$(f(d))" stroke="black"/>""")
                println(io, """<text x="$(f(c - 5))" y="$(f(d + 4))" text-anchor="end">$(t < 0 ? "−" * string(-t) : t)</text>""")
            end
            println(io, """<text x="$(f(ox + side / 2))" y="$(f(top + side + 30))" text-anchor="middle" font-style="italic">x₁</text>""")
            k == 1 && println(io, """<text x="$(f(ox - 28))" y="$(f(top + side / 2 + 4))" text-anchor="middle" font-style="italic">x₂</text>""")
            println(io, """<text x="$(f(ox + side / 2))" y="$(f(top - 9))" text-anchor="middle" font-size="12" font-weight="bold">$title</text>""")
        end
        # legend: three rows of three entries, centered under the panels
        entries = [
            ("line", _BLOCK, "", "block step"), ("line", _FULL, "", "full-space step"), ("line", _ONE, "", "single block"),
            ("line", _LVL1, "", "level sets of F₁"), ("line", _LVL2, "3 2", "level sets of F₂"), ("box", _BOX, "", "blockwise critical set"),
            ("thick", "black", "", "Pareto critical set"), ("dot", "black", "", "starting point"), ("star", "black", "", "final point"),
        ]
        colw = 175.0; x0 = (W - 3colw) / 2 + 10
        for (i, (kind, color, dash, label)) in enumerate(entries)
            x = x0 + mod(i - 1, 3) * colw; y = legy + div(i - 1, 3) * 20
            if kind == "line" || kind == "thick"
                extra = isempty(dash) ? "" : """ stroke-dasharray="$dash\""""
                println(io, """<line x1="$(f(x))" y1="$(f(y))" x2="$(f(x + 22))" y2="$(f(y))" stroke="$color" stroke-width="$(kind == "thick" ? 2.2 : 1.6)"$extra/>""")
            elseif kind == "box"
                println(io, """<rect x="$(f(x + 4))" y="$(f(y - 7))" width="14" height="14" fill="$color"/>""")
            elseif kind == "dot"
                println(io, """<circle cx="$(f(x + 11))" cy="$(f(y))" r="2.6" fill="black"/>""")
            else
                println(io, """<polygon points="$(star(x + 11, y, 5.0))" fill="black"/>""")
            end
            println(io, """<text x="$(f(x + 30))" y="$(f(y + 4))">$label</text>""")
        end
        println(io, "</svg>")
    end
    return true
end
