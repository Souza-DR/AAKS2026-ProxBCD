# ---------------------------------------------------------------------------
# Experiments: instances, methods, runner and CSV output
# ---------------------------------------------------------------------------
#
# An instance is a NamedTuple `(family, n, version, ...)`; `version` is `:V1` (h ≡ 0), `:V2box`
# (box common to the objectives) or `:V2l1` (ℓ₁ term). `build_instance(spec)` returns
# `(P, H, blocks, x0_of)`; `x0_of(k)` is the k-th starting point, already in dom h.
#
# Families (field: meaning):
#   :holder3      SepPower, m = 3, β = (0.3, 0.6, 0.9)
#   :linpow       linear-power, m = 2, p = 1.5; `overlap`
#   :ff1          FF1, a = 1/√n (nonconvex, no random data)
#   :lp_sparse    sparse synthetic ℓ_p (n = 1000: 3000 rows, density 0.005); `c` (column groups
#                 scaled by up to 10^c), `p`
#   :lp_dense     dense Gaussian ℓ_p (2n rows); `p`, `param` (column scales up to `param`)
#   :lp_blockdiag block-diagonal ℓ_p with weak coupling; `spread` (orders of magnitude of the block
#                 constants), `coupling`, `p`
# Optional fields: `seed` (seed of the data of the family, default 1; not used by :ff1), `q`
# (number of blocks of the initial partition, default 20; also the number of groups of the
# :linpow and :lp_blockdiag data), `box` (half-width of the box of V2box for the ℓ_p families,
# default 0.5), `mu` (V2l1: μ_j = mu·j/m, default 0.1), `coupling` (default 1e-3).
# Partition: `q` contiguous blocks. Starting points: N(0,1) from MersenneTwister(1000 + k),
# divided by the column scales (:lp_sparse, :lp_blockdiag) or by √n (:ff1), projected onto the box.

const _INSTANCES = Dict{Any,Any}()

function _family_problem(spec)
    f = spec.family
    n = spec.n
    sd = get(spec, :seed, 1)
    if f === :holder3
        return holder3_problem(n; seed=sd), ones(n)
    elseif f === :linpow
        return linear_power_problem(n, get(spec, :q, 20); p=1.5, overlap=spec.overlap, seed=sd), ones(n)
    elseif f === :ff1
        return FF1(n), fill(sqrt(n), n)            # x0 = z/√n
    elseif f === :lp_sparse
        P, scales = lp_sparse_problem(n; c=spec.c, p=spec.p, seed=sd)
        return P, scales
    elseif f === :lp_dense
        return lp_dense_problem(n; p=spec.p, seed=sd, param=get(spec, :param, 1.0)), ones(n)
    elseif f === :lp_blockdiag
        return lp_blockdiag_problem(n, get(spec, :q, 20); spread=spec.spread,
                                    coupling=get(spec, :coupling, 1e-3), p=spec.p, seed=sd)
    end
    throw(ArgumentError("unknown family $f"))
end

# Box of V2box (chosen so that it is active at the solutions found in pilot runs).
function _box(spec, scales)
    n = spec.n
    f = spec.family
    if f === :holder3 || f === :linpow
        return fill(-0.5, n), fill(0.5, n)
    elseif f === :ff1
        return fill(-1 / sqrt(n), n), fill(0.2 / sqrt(n), n)
    else
        u = get(spec, :box, 0.5)
        return -u ./ scales, u ./ scales
    end
end

function _hterm(spec, P, scales)
    m, n = nobj(P), nvar(P)
    v = spec.version
    v === :V1 && return hzero(m, n)
    if v === :V2box
        lo, hi = _box(spec, scales)
        return hbox(m, lo, hi)
    elseif v === :V2l1
        return hl1(get(spec, :mu, 0.1) .* collect(1:m) ./ m, n)
    end
    throw(ArgumentError("unknown version $v"))
end

"""
    build_instance(spec) -> (P, H, blocks, x0_of)

Problem `P` ([`SmoothPart`](@ref)), convex part `H` ([`HTerm`](@ref)), initial partition
`blocks` (`get(spec, :q, 20)` contiguous blocks) and the function `x0_of(k)` giving the `k`-th
starting point of the instance described by the NamedTuple `spec` (families, versions and fields:
see the header of `src/experiments.jl` and the documentation). Only the last instance built is kept
in memory; building it again from the same `spec` gives the same data.
"""
function build_instance(spec)
    haskey(_INSTANCES, spec) || (empty!(_INSTANCES); GC.gc())
    return get!(_INSTANCES, spec) do
        P, scales = _family_problem(spec)
        H = _hterm(spec, P, scales)
        n = nvar(P)
        blocks = even_partition(n, get(spec, :q, 20))
        x0_of(k) = project_box(H, randn(MersenneTwister(1000 + k), n) ./ scales)
        (P, H, blocks, x0_of)
    end
end

"""
    instance_label(spec) -> String

Label of an instance in the CSV files: the `key=value` pairs of `spec`, separated by `;`.
"""
instance_label(spec) = join(("$(k)=$(v)" for (k, v) in pairs(spec)), ";")

"""
    METHODS

Methods compared in the experiments, as written in the `method` column of the CSV files:
`"ProxBCD"` (Algorithm 1 with the initial partition of the instance, `q = 20`) and `"ProxGrad"`
(the same algorithm with one block, `q = 1`: proximal gradient method with the same line search).
"""
const METHODS = ("ProxBCD", "ProxGrad")

"""
    run_one(spec, k, method; eps_rel=1e-4, base=ProxBCDOptions()) -> NamedTuple

One run: instance `spec`, starting point `k`, method `"ProxBCD"` or `"ProxGrad"` (see
[`METHODS`](@ref)). The tolerance is relative to the starting point:
`ε = min(eps_rel · ρ‖d_ρ(x⁰)‖, 0.999)`; the other parameters and limits come from `base`.
Returns one row of the CSV files (columns described in the documentation): `crit_final` is
`ρ‖d_ρ(x)‖` recomputed from scratch at the final point, `success` = status `:critical` and
`crit_final ≤ ε`, `F1`–`F3` are `F(x)` recomputed from scratch (`NaN` beyond `m`).
"""
function run_one(spec, k::Int, method::AbstractString; eps_rel::Real=1e-4,
                 base::ProxBCDOptions=ProxBCDOptions())
    method in METHODS || throw(ArgumentError("unknown method $method"))
    P, H, blocks0, x0_of = build_instance(spec)
    x0 = x0_of(k)
    crit0 = criticality(P, H, x0, base.rho)
    ε = min(eps_rel * crit0, 0.999)
    o = ProxBCDOptions(; (f => getfield(base, f) for f in fieldnames(ProxBCDOptions))..., epsilon=ε)
    blocks = method == "ProxGrad" ? even_partition(nvar(P), 1) : blocks0
    P isa LpReg && empty!(P.blocks)            # the column-subset cache does not carry over between runs
    res = proxbcd(P, H, x0, blocks; options=o)
    crit_final = criticality(P, H, res.x, o.rho)
    Ffresh = fvalues(P, res.x) .+ hvalues(H, res.x)
    nact = has_box(H) ? count(i -> res.x[i] <= H.lo[i] || res.x[i] >= H.hi[i], 1:nvar(P)) : 0
    return (; instance=instance_label(spec), family=spec.family, version=spec.version, n=nvar(P),
            m=nobj(P), q=length(blocks), start=k, method=String(method), rho=o.rho, alpha=o.alpha,
            epsilon=ε, crit0=crit0, status=res.status,
            success=(res.status === :critical && crit_final <= ε * (1 + 1e-9)),
            crit_last=res.crit, crit_final=crit_final,
            iterations=res.iterations, block_steps=res.block_steps, full_steps=res.full_steps,
            evals=res.evals, trials=res.trials, backtracks=res.backtracks,
            grad_calls=res.grad_calls, grad_coords=res.grad_coords,
            sub_block=res.sub_block, sub_full=res.sub_full, sub_coords=res.sub_coords,
            sub_dual_iters=res.sub_dual_iters, sub_max_gap=res.sub_max_gap, sub_inexact=res.sub_inexact,
            repartitions=res.repartitions, refreshes=res.refreshes,
            grad_cost=res.grad_cost, eval_cost=res.eval_cost, work=res.work,
            grad_cost_all=res.grad_cost_all, work_all=res.grad_cost_all + res.eval_cost,
            s6_noncrit=res.s6_noncrit, s6_big=res.s6_big, s6_ratio_med=res.s6_ratio_med,
            s6_ratio_max=res.s6_ratio_max,
            active_bounds=nact, F_drift=maximum(abs.(Ffresh .- res.F) ./ max.(1, abs.(Ffresh))),
            F1=Ffresh[1], F2=(length(Ffresh) >= 2 ? Ffresh[2] : NaN), F3=(length(Ffresh) >= 3 ? Ffresh[3] : NaN),
            elapsed=res.elapsed)
end

"""
    record_tasks(; seeds=5, starts=40, sizes=:both) -> Vector{Tuple{NamedTuple,Int}}

Tasks `(spec, k)` of the record round of the article: 16 configurations with `h ≡ 0`, each in the
versions V1, V2box and V2l1, with `seeds` data seeds and `starts` starting points per seed (:ff1,
which has no random data: `seeds · starts` starting points of one instance), at two sizes
(`sizes = :both`: n = 5000 for the separable, ff1, lp_sparse and lp_blockdiag families and
n = 1000 for lp_dense, then n = 1000 / 1000 / 300; `sizes = :small`: only the second). Seed `s`
uses the starting points `(s − 1)·starts + 1 : s·starts`. The heaviest tasks come first.
"""
function record_tasks(; seeds::Int=5, starts::Int=40, sizes::Symbol=:both)
    sz = sizes === :small ? ((1000, 1000, 300),) : ((5000, 5000, 1000), (1000, 1000, 300))
    tasks = Tuple{NamedTuple,Int}[]
    for (nsep, nsp, nd) in sz
        for s0 in _record_configs(nsep, nsp, nd), v in (:V1, :V2box, :V2l1), sd in 1:seeds
            s0.family === :ff1 && sd > 1 && continue
            spec = merge(s0, (version=v,))
            sd > 1 && (spec = merge(spec, (seed=sd,)))
            ks = s0.family === :ff1 ? (1:seeds*starts) : ((sd-1)*starts+1:sd*starts)
            for k in ks
                push!(tasks, (spec, k))
            end
        end
    end
    sort!(tasks; by = r -> (r[1].family == :lp_blockdiag && r[1].n == 5000) ? 0 : r[1].n == 5000 ? 1 : 2)
    return tasks
end

function _record_configs(nsep, nsparse, ndense)
    specs = NamedTuple[(family=:holder3, n=nsep, version=:V1)]
    for ω in (0.0, 0.5)
        push!(specs, (family=:linpow, n=nsep, version=:V1, overlap=ω))
    end
    push!(specs, (family=:ff1, n=nsep, version=:V1))
    for c in (0.0, 1.0), p in (1.5, 2.0)
        push!(specs, (family=:lp_sparse, n=nsparse, version=:V1, c=c, p=p))
    end
    for p in (1.5, 2.0), param in (1.0, 10.0)
        push!(specs, (family=:lp_dense, n=ndense, version=:V1, p=p, param=param))
    end
    for sp in (2.0, 4.0), p in (1.5, 2.0)
        push!(specs, (family=:lp_blockdiag, n=nsep, version=:V1, spread=sp, p=p))
    end
    return specs
end

"""
    run_plan(tasks; name, outdir, base=ProxBCDOptions(), eps_rel=1e-4, methods=METHODS,
             part=1, nparts=1, verbose=true)

Run the tasks `(spec, k)` whose position `i` in `tasks` satisfies `mod1(i, nparts) == part`, each
with every method of `methods` in turn (so the methods of a task share the process and its load).
One CSV row per run is appended to `outdir/name.csv` (header written if the file is new; the file
is closed after every row, so an interrupted part is resumed: runs already present are skipped),
and the provenance (start and end, commit, uncommitted changes in `src` and `experiments`, Julia,
CPU, host, `eps_rel`, `base`) to `outdir/name.meta.txt`.
"""
function run_plan(tasks::Vector; name::String, outdir::String, base::ProxBCDOptions=ProxBCDOptions(),
                  eps_rel::Real=1e-4, methods=METHODS, part::Int=1, nparts::Int=1, verbose::Bool=true)
    repo = normpath(joinpath(@__DIR__, ".."))
    commit = _git(repo, "rev-parse", "HEAD")
    dirty = isempty(_git(repo, "status", "--porcelain", "--", "src", "experiments")) ? "no" : "yes"
    mkpath(outdir)
    csv = joinpath(outdir, name * ".csv")
    done = Set{Tuple{String,Int,String}}()
    if isfile(csv)
        lines = readlines(csv)
        hdr = _split_csv(lines[1])
        ii, ks, ms = findfirst(==("instance"), hdr), findfirst(==("start"), hdr), findfirst(==("method"), hdr)
        for l in lines[2:end]
            isempty(l) && continue
            c = _split_csv(l)
            push!(done, (c[ii], parse(Int, c[ks]), c[ms]))
        end
    end
    open(joinpath(outdir, name * ".meta.txt"), "a") do io
        println(io, "part $part/$nparts started ", now(), " commit ", commit, " dirty ", dirty,
                " julia ", VERSION, " cpu ", Sys.CPU_NAME, " threads ", Sys.CPU_THREADS,
                " blas ", BLAS.get_num_threads(), " host ", gethostname(), " eps_rel ", eps_rel,
                " base ", base)
    end
    t0 = time()
    mine = [t for (i, t) in enumerate(tasks) if mod1(i, nparts) == part]
    for (j, (spec, k)) in enumerate(mine), method in methods
        (instance_label(spec), k, String(method)) in done && continue
        row = run_one(spec, k, method; eps_rel=eps_rel, base=base)
        newfile = !isfile(csv)
        open(csv, "a") do io
            newfile && println(io, join(keys(row), ","))
            println(io, join((_cell(v) for v in values(row)), ","))
        end
        verbose && @printf("[%d/%d] %s k=%d %s %s work=%.1f t=%.2fs (total %.0fs)\n", j, length(mine),
                           instance_label(spec), k, method, row.status, row.work, row.elapsed, time() - t0)
    end
    open(joinpath(outdir, name * ".meta.txt"), "a") do io
        println(io, "part $part/$nparts finished ", now(), " wall ", round(time() - t0; digits=1), " s")
    end
    return nothing
end

_cell(v::AbstractFloat) = @sprintf("%.10g", v)
_cell(v::AbstractString) = occursin(',', v) ? "\"" * v * "\"" : v
_cell(v) = string(v)

function _git(dir, args...)
    try
        return strip(read(`git -C $dir $args`, String))
    catch
        return "unavailable"
    end
end

# Split a CSV line produced by `run_plan` (fields with commas are quoted).
function _split_csv(l::AbstractString)
    out = String[]
    buf = IOBuffer()
    q = false
    for ch in l
        if ch == '"'
            q = !q
        elseif ch == ',' && !q
            push!(out, String(take!(buf)))
        else
            print(buf, ch)
        end
    end
    push!(out, String(take!(buf)))
    return out
end

"""
    read_rows(csv) -> Vector{Dict{String,String}}

Read a CSV written by [`run_plan`](@ref): one `Dict` per run, column name ⇒ cell text.
"""
function read_rows(csv::AbstractString)
    lines = readlines(csv)
    hdr = _split_csv(lines[1])
    return [Dict(zip(hdr, _split_csv(l))) for l in lines[2:end]]
end
