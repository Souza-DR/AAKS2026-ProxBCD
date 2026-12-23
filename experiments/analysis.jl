# Analysis of a round of experiments/run.jl: ProxBCD (q = 20) against ProxGrad (q = 1, same line
# search) on the record design (16 configurations × {V1, V2box, V2l1} × two sizes, several data seeds
# and starting points per configuration).
#
#   julia --startup-file=no --project=. experiments/analysis.jl [name] [dir]
#
# name = CSV prefix (default record; files <dir>/<name>_part*.csv, or <dir>/<name>.csv),
# dir = default results/.
#
# Unit of the statistics: the instance (configuration, size, data seed). The ratio of an instance is
# the geometric mean, over its starting points solved by both methods, of (ProxBCD ÷ ProxGrad); a
# group reports the geometric mean, minimum and maximum of its instance ratios and how many are
# below 1. Instances with no starting point solved by both are counted apart.
# Measures: work (passes through the data: partial gradients + trial evaluations, each counted by
# the fraction of the data it touches), gradient part of the work, points where F was evaluated,
# CPU time.
# Outputs in <dir>: <name>.summary.md and <name>_pp.tex (performance profiles, pgfplots).
using Printf
using Statistics
using ProxBCD

const NAME = length(ARGS) >= 1 ? ARGS[1] : "record"
const RES = length(ARGS) >= 2 ? ARGS[2] : normpath(joinpath(@__DIR__, "..", "results"))
const ALG = "ProxBCD"
const NOB = "ProxGrad"
const MV = [ALG, NOB]
const TOL = 1e-6

files = filter(f -> occursin(Regex("^" * NAME * "(_part\\d+)?\\.csv\$"), f), readdir(RES))
rows = reduce(vcat, [read_rows(joinpath(RES, f)) for f in files])
idx = Dict((r["instance"], parse(Int, r["start"]), r["method"]) => r for r in rows)
@assert length(idx) == length(rows) "duplicate runs"
insts = sort(unique(r["instance"] for r in rows))
starts = Dict(i => Int[] for i in insts)
for r in rows
    r["method"] == ALG && push!(starts[r["instance"]], parse(Int, r["start"]))
end
foreach(sort!, values(starts))
@assert all(haskey(idx, (i, k, v)) for i in insts for k in starts[i] for v in MV) "missing runs"
@assert length(rows) == 2 * sum(length, values(starts)) "runs of other methods in the files"

ok(r) = r["success"] == "true"
num(r, c) = parse(Float64, r[c])
run(i, k, v) = idx[(i, k, v)]
kv(inst) = Dict(split(t, '=')[1] => split(t, '=')[2] for t in split(inst, ';'))
const KV = Dict(i => kv(i) for i in insts)
family(i) = KV[i]["family"]
version(i) = KV[i]["version"]
class(i) = family(i) in ("holder3", "linpow") ? "separable" : family(i) == "ff1" ? "ff1" : "coupled lp"
large(i) = (n = parse(Int, KV[i]["n"]); family(i) == "lp_dense" ? n == 1000 : n == 5000)
sizeof_inst(i) = large(i) ? "large" : "small"
function fam(i)
    d = KV[i]; f = d["family"]
    f == "lp_sparse" ? "lp_sparse c=" * d["c"] : f == "lp_dense" ? "lp_dense param=" * d["param"] :
    f == "lp_blockdiag" ? "lp_blockdiag spread=" * d["spread"] : f == "linpow" ? "linpow overlap=" * d["overlap"] : f
end
both(i) = [k for k in starts[i] if ok(run(i, k, ALG)) && ok(run(i, k, NOB))]
gm(xs) = isempty(xs) ? NaN : exp(mean(log.(xs)))
ratio(i, f) = gm([f(run(i, k, ALG)) / f(run(i, k, NOB)) for k in both(i)])     # NaN: nothing solved by both
work(r) = num(r, "work")
f2(x) = isnan(x) ? "—" : @sprintf("%.2f", x)

# One row of a table: group of instances `is`.
function line(label, is)
    alive = [i for i in is if !isempty(both(i))]
    rw = [ratio(i, work) for i in alive]
    nrun = sum(length(starts[i]) for i in is)
    sol(v) = count(ok(run(i, k, v)) for i in is for k in starts[i])
    g(f) = f2(gm([ratio(i, f) for i in alive]))
    return string("| ", label, " | ", length(alive), " / ", length(is), " | ", sol(ALG), " / ", sol(NOB), " of ", nrun, " | ",
                  f2(gm(rw)), " | ", isempty(rw) ? "—" : @sprintf("%.2f – %.2f", minimum(rw), maximum(rw)), " | ",
                  count(<(1), rw), " / ", count(>(1), rw), " | ", g(r -> num(r, "grad_cost")), " | ",
                  g(r -> num(r, "evals")), " | ", g(r -> num(r, "elapsed")), " |")
end
const HEAD = "| group | instances with a start solved by both / all | solved ProxBCD / ProxGrad | work ratio | min – max over instances | instances below / above 1 | gradient work ratio | F evaluations ratio | CPU time ratio |\n" *
             "| --- | --- | --- | --- | --- | --- | --- | --- | --- |"

# Performance profile (Dolan–Moré): problem = (instance, start), cost = work, failure = Inf.
function profile_ratios(is)
    probs = [(i, k) for i in is for k in starts[i]]
    T = [(r = run(i, k, v); ok(r) ? work(r) : Inf) for (i, k) in probs, v in MV]
    return [T[p, s] / minimum(T[p, :]) for p in axes(T, 1), s in eachindex(MV)]
end
profile_taumax(is) = 2.0^max(1, ceil(log2(maximum(filter(isfinite, profile_ratios(is))))))
# τmax: right end of the axis; the panels of one figure share it (see `profile_figure`).
function profile_lines(io, label, is, τmax)
    R = profile_ratios(is)
    np = size(R, 1)
    grid = unique(vcat(1.0, exp.(range(0, log(τmax); length=400))))
    println(io, "% group ", label, ": problems ", np, "; tau max ", τmax, "; ties for the cheapest ",
            count(p -> all(<=(1 + 1e-12), R[p, :]), 1:np))
    for (s, v) in enumerate(MV)
        ρ(τ) = count(<=(τ * (1 + 1e-12)), R[:, s]) / np
        println(io, "% ", v, ": cheapest ", @sprintf("%.3f", ρ(1.0)), ", tau 2 ", @sprintf("%.3f", ρ(2.0)), ", tau 4 ",
                @sprintf("%.3f", ρ(4.0)), ", solved ", @sprintf("%.3f", ρ(τmax)))
        out = Tuple{Float64,Float64}[]
        for τ in grid
            y = ρ(τ)
            (isempty(out) || out[end][2] != y) && push!(out, (τ, y))
        end
        out[end][1] < τmax && push!(out, (τmax, out[end][2]))
        println(io, "\\addplot[const plot, ", v == ALG ? "black, thick" : "blue, thick, dashed", "] coordinates {",
                join([@sprintf("(%.4g,%.4f)", x, y) for (x, y) in out], " "), "};")
    end
end
# One figure: panels (label, instances) drawn with the same axis, the largest τmax among them.
function profile_figure(io, panels)
    τmax = maximum(profile_taumax(is) for (_, is) in panels)
    for (label, is) in panels
        profile_lines(io, label, is, τmax)
    end
end

Fval(r) = [num(r, "F$j") for j in 1:parse(Int, r["m"])]
function dominates(a, b)
    sc = max.(1.0, abs.(a), abs.(b))
    return all(a .<= b .+ TOL .* sc) && any(a .< b .- TOL .* sc)
end

sel(p) = filter(p, insts)
classes = ["coupled lp", "separable", "ff1"]
versions = ["V1", "V2box", "V2l1"]
meta = filter(f -> occursin(Regex("^" * NAME * "(_part\\d+)?\\.meta\\.txt\$"), f), readdir(RES))
metatxt = join((read(joinpath(RES, f), String) for f in meta), "\n")
uniq(re) = unique(String(m.match) for m in eachmatch(re, metatxt))

open(joinpath(RES, NAME * ".summary.md"), "w") do io
    println(io, "# ", NAME, " — ", ALG, " (q = 20) vs ", NOB, " (q = 1)\n")
    prov = filter(!isempty, [join(uniq(re), ", ") for re in (r"host \S+", r"commit \S+", r"dirty \S+", r"julia \S+")])
    println(io, length(insts), " instances, ", length(rows), " runs; ", join(prov, "; "), ".\n")
    println(io, "Ratios: ProxBCD ÷ ProxGrad, geometric mean over the starting points solved by both ",
            "(per instance), then over the instances; below 1: ProxBCD cheaper.\n")
    println(io, "## By class and version of h (both sizes)\n\n", HEAD)
    for c in classes, v in versions
        is = sel(i -> class(i) == c && version(i) == v)
        isempty(is) || println(io, line(c * ", " * v, is))
    end
    for v in versions
        println(io, line("all, " * v, sel(i -> version(i) == v)))
    end
    println(io, line("all", insts))
    println(io, "\n## By class, version and size\n\n", HEAD)
    for c in classes, v in versions, s in ("large", "small")
        is = sel(i -> class(i) == c && version(i) == v && sizeof_inst(i) == s)
        isempty(is) || println(io, line(c * ", " * v * ", " * s, is))
    end
    println(io, "\n## By family and version (both sizes)\n\n", HEAD)
    for f in sort(unique(fam.(insts))), v in versions
        is = sel(i -> fam(i) == f && version(i) == v)
        isempty(is) || println(io, line(f * ", " * v, is))
    end
    println(io, "\n## Coupled lp by exponent p (p = 1.5: gradients Hölder with exponent 0.5; p = 2: Lipschitz)\n\n", HEAD)
    for p in ("1.5", "2.0"), v in versions
        println(io, line("p = " * p * ", " * v, sel(i -> class(i) == "coupled lp" && KV[i]["p"] == p && version(i) == v)))
    end

    println(io, "\n## Coupled lp without lp_blockdiag (lp_sparse and lp_dense), by version and by exponent p\n\n", HEAD)
    nobd(i) = class(i) == "coupled lp" && family(i) != "lp_blockdiag"
    for v in versions
        println(io, line("without lp_blockdiag, " * v, sel(i -> nobd(i) && version(i) == v)))
    end
    for p in ("1.5", "2.0"), v in versions
        println(io, line("without lp_blockdiag, p = " * p * ", " * v, sel(i -> nobd(i) && KV[i]["p"] == p && version(i) == v)))
    end
    for p in ("1.5", "2.0")
        println(io, line("without lp_blockdiag, p = " * p * ", all versions", sel(i -> nobd(i) && KV[i]["p"] == p)))
    end

    println(io, "\n## Absolute costs: medians over the pairs (instance, starting point) solved by both methods\n")
    println(io, "| group | pairs | work ProxBCD | work ProxGrad | iterations ProxBCD | iterations ProxGrad | CPU time ProxBCD (s) | CPU time ProxGrad (s) |")
    println(io, "| --- | --- | --- | --- | --- | --- | --- | --- |")
    for c in classes, v in versions
        prs = [(i, k) for i in sel(i -> class(i) == c && version(i) == v) for k in both(i)]
        isempty(prs) && continue
        med(col, m) = median([num(run(i, k, m), col) for (i, k) in prs])
        println(io, "| ", c, ", ", v, " | ", length(prs), " | ", @sprintf("%.0f", med("work", ALG)), " | ", @sprintf("%.0f", med("work", NOB)),
                " | ", @sprintf("%.0f", med("iterations", ALG)), " | ", @sprintf("%.0f", med("iterations", NOB)),
                " | ", @sprintf("%.1f", med("elapsed", ALG)), " | ", @sprintf("%.1f", med("elapsed", NOB)), " |")
    end

    println(io, "\n## Points where F is evaluated per iteration (solved runs)\n")
    for v in MV
        e = [num(r, "evals") / num(r, "iterations") for r in rows if r["method"] == v && ok(r) && num(r, "iterations") > 0]
        println(io, "- ", v, ": median ", @sprintf("%.3f", median(e)), ", 95% ", @sprintf("%.3f", quantile(e, 0.95)),
                ", max ", @sprintf("%.3f", maximum(e)), " (", length(e), " runs)")
    end

    println(io, "\n## Trial points rejected by the line search (solved runs)\n")
    for v in MV
        rs = [r for r in rows if r["method"] == v && ok(r) && num(r, "iterations") > 0]
        rej = [num(r, "backtracks") / num(r, "trials") for r in rs]
        bpi = [num(r, "backtracks") / num(r, "iterations") for r in rs]
        println(io, "- ", v, ": rejected ÷ tested, median ", @sprintf("%.3f", median(rej)), ", 5% ", @sprintf("%.3f", quantile(rej, 0.05)),
                ", 95% ", @sprintf("%.3f", quantile(rej, 0.95)), "; rejected per iteration, median ", @sprintf("%.3f", median(bpi)),
                " (", length(rs), " runs)")
    end

    println(io, "\n## Subproblems flagged as inexact (duality gap above 1e-10 of its scale and above 100 times its rounding level)\n")
    println(io, "| family, version, method | runs with a flagged subproblem | of which solved | largest number of flagged subproblems in a run | largest share of the subproblems of a run |")
    println(io, "| --- | --- | --- | --- | --- |")
    flagged = [r for r in rows if num(r, "sub_inexact") > 0]
    for key in sort(unique((fam(r["instance"]), version(r["instance"]), r["method"]) for r in flagged))
        rs = [r for r in flagged if (fam(r["instance"]), version(r["instance"]), r["method"]) == key]
        println(io, "| ", join(key, ", "), " | ", length(rs), " | ", count(ok, rs), " | ", @sprintf("%.0f", maximum(num(r, "sub_inexact") for r in rs)),
                " | ", @sprintf("%.2g", maximum(num(r, "sub_inexact") / (num(r, "sub_block") + num(r, "sub_full")) for r in rs)), " |")
    end
    println(io, "\nRuns with a flagged subproblem: ", length(flagged), " of ", length(rows), ", ", count(ok, flagged), " of them solved.")

    println(io, "\n## Runs stopped by the line search (status linesearch)\n")
    println(io, "| instance | starting point | method | criticality at the final point ÷ ε | iterations | work |")
    println(io, "| --- | --- | --- | --- | --- | --- |")
    for r in sort([r for r in rows if r["status"] == "linesearch"]; by=r -> (r["instance"], parse(Int, r["start"]), r["method"]))
        println(io, "| ", r["instance"], " | ", r["start"], " | ", r["method"], " | ", @sprintf("%.0f", num(r, "crit_final") / num(r, "epsilon")),
                " | ", @sprintf("%.0f", num(r, "iterations")), " | ", @sprintf("%.0f", work(r)), " |")
    end

    println(io, "\n## Steps along d^k (Step 6) of ProxBCD\n")
    println(io, "| class | runs | % of the iterations that are steps along d^k (median) | runs that reached Step 6 at a point not ε-critical | runs with a visit where ρ‖d^k‖ ≥ √q ε | such visits / all visits | median over runs of the median ‖d^k‖²/Σ‖s_i‖² |")
    println(io, "| --- | --- | --- | --- | --- | --- | --- |")
    for c in vcat(classes, "all")
        rs = [run(i, k, ALG) for i in insts if c == "all" || class(i) == c for k in starts[i]]
        ff = [num(r, "iterations") > 0 ? num(r, "full_steps") / num(r, "iterations") : 0.0 for r in rs]
        nc = [num(r, "s6_noncrit") for r in rs]; nb = [num(r, "s6_big") for r in rs]
        med = filter(isfinite, [num(r, "s6_ratio_med") for r in rs if num(r, "s6_noncrit") > 0])
        println(io, "| ", c, " | ", length(rs), " | ", @sprintf("%.2f", 100median(ff)), " | ", count(>(0), nc), " | ",
                count(>(0), nb), " | ", @sprintf("%.0f / %.0f", sum(nb), sum(nc)), " | ", isempty(med) ? "—" : @sprintf("%.2f", median(med)), " |")
    end

    println(io, "\n## Gradient cache on separable f (same iterates; work with and without it)\n")
    println(io, "| group | work ratio (cache, as in the tables) | work ratio (every partial gradient recomputed after a step) |")
    println(io, "| --- | --- | --- |")
    for v in versions
        is = [i for i in sel(i -> class(i) == "separable" && version(i) == v) if !isempty(both(i))]
        wall(i) = gm([num(run(i, k, ALG), "work_all") / work(run(i, k, NOB)) for k in both(i)])
        println(io, "| separable, ", v, " | ", f2(gm([ratio(i, work) for i in is])), " | ", f2(gm([wall(i) for i in is])), " |")
    end
    diff = count(r -> r["method"] == ALG && class(r["instance"]) != "separable" && r["work"] != r["work_all"], rows)
    println(io, "\nRuns outside the separable class whose two counts differ: ", diff, ".")

    println(io, "\n## Final points, same starting point, solved by both\n")
    println(io, "| class | pairs | mutually nondominated | ProxBCD dominates | ProxGrad dominates | median / 90% of the largest relative difference of F_j |")
    println(io, "| --- | --- | --- | --- | --- | --- |")
    for c in vcat(classes, "all")
        na = nq = nn = 0; dif = Float64[]
        for i in insts
            (c == "all" || class(i) == c) || continue
            for k in both(i)
                a, b = Fval(run(i, k, ALG)), Fval(run(i, k, NOB))
                dominates(a, b) ? (na += 1) : dominates(b, a) ? (nq += 1) : (nn += 1)
                push!(dif, maximum(abs.(a .- b) ./ max.(1.0, abs.(a), abs.(b))))
            end
        end
        println(io, "| ", c, " | ", na + nq + nn, " | ", nn, " | ", na, " | ", nq, " | ",
                isempty(dif) ? "—" : @sprintf("%.3g / %.3g", median(dif), quantile(dif, 0.9)), " |")
    end

    println(io, "\n## Version V2box: solved runs with a bound of the box active at the final point\n")
    println(io, "| family | solved runs | with an active bound |")
    println(io, "| --- | --- | --- |")
    box = [r for r in rows if version(r["instance"]) == "V2box" && ok(r)]
    for f in vcat(sort(unique(family(r["instance"]) for r in box)), "all")
        rs = [r for r in box if f == "all" || family(r["instance"]) == f]
        println(io, "| ", f, " | ", length(rs), " | ", count(r -> num(r, "active_bounds") > 0, rs), " |")
    end

    println(io, "\n## Checks\n")
    for v in MV
        st = Dict{String,Int}()
        for r in rows
            r["method"] == v && (st[r["status"]] = get(st, r["status"], 0) + 1)
        end
        println(io, "- statuses of ", v, ": ", join(["$a $b" for (a, b) in sort(collect(st))], ", "))
    end
    println(io, "- solved runs whose recomputed criticality exceeds ε: ",
            count(r -> ok(r) && !(num(r, "crit_final") <= num(r, "epsilon") * (1 + 1e-9)), rows))
    println(io, "- instances with no starting point solved by either method: ",
            count(i -> !any(ok(run(i, k, v)) for k in starts[i] for v in MV), insts))
    println(io, "- CPU hours: ", @sprintf("%.1f", sum(num(r, "elapsed") for r in rows) / 3600))
end
open(joinpath(RES, NAME * "_pp.tex"), "w") do io
    profile_figure(io, [("all", insts)])
    profile_figure(io, [(v, sel(i -> version(i) == v)) for v in versions])
    profile_figure(io, [("coupled lp, " * v, sel(i -> class(i) == "coupled lp" && version(i) == v)) for v in versions])
end
print(read(joinpath(RES, NAME * ".summary.md"), String))
for l in eachline(joinpath(RES, NAME * "_pp.tex"))
    startswith(l, "%") && println(l)
end
