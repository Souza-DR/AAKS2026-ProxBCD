# ---------------------------------------------------------------------------
# ProxBCD: proximal block coordinate descent for F = f + h (Algorithm 1)
# ---------------------------------------------------------------------------

"""
    ProxBCDOptions(; kwargs...)

Parameters and limits of [`proxbcd`](@ref).

Parameters of Algorithm 1:
- `epsilon` (`ε > 0`): tolerance of the Step 3 test and of the stopping test of Step 6;
- `alpha` (`α ∈ (0, 1)`): Armijo constant;
- `rho` (`ρ > 0`): proximal parameter of the subproblems (the article takes `ρ = 1`).

Limits (the run stops with the status in parentheses):
- `max_iter`: accepted steps (`:max_iter`);
- `max_evals`: points where `F` is evaluated (`:max_evals`);
- `max_work`: work in full-pass units, see [`ProxBCDResult`](@ref) (`:max_work`);
- `max_time`: wall-clock seconds (`:max_time`);
- `max_backtracks`: halvings of the step in one line search (`:linesearch` when exceeded).

Implementation:
- `sub_tol`: relative duality-gap tolerance of the subproblems ([`solve_subproblem`](@ref));
- `refresh_every`: accepted steps between two recomputations of `f` from scratch (controls the
  rounding of the incremental updates; each one costs a full evaluation, counted in `work`);
- `grad_cache`: when `f` is separable ([`separable`](@ref)), keep after a step the partial
  gradients of the coordinates that did not move (same iterates, less gradient work).
"""
Base.@kwdef struct ProxBCDOptions
    epsilon::Float64 = 1e-4
    alpha::Float64 = 1e-4
    rho::Float64 = 1.0
    max_iter::Int = typemax(Int)
    max_evals::Int = typemax(Int)
    max_work::Float64 = Inf
    max_time::Float64 = Inf
    max_backtracks::Int = 80
    sub_tol::Float64 = 1e-12
    refresh_every::Int = 1000
    grad_cache::Bool = true
end

"""
    ProxBCDResult

Result of [`proxbcd`](@ref).

- `x`, `F`: last iterate and `F(x)` (incrementally updated values).
- `status`: `:critical` (`ρ‖d_ρ(x)‖ ≤ ε` at Step 6), `:max_iter`, `:max_evals`, `:max_work`,
  `:max_time` or `:linesearch` (no step accepted within `max_backtracks` halvings).
- `crit`: `ρ‖d_ρ(x)‖` at the last visit of Step 6 (`NaN` if Step 6 was never reached).
- `iterations`: accepted steps, `block_steps + full_steps` (steps on a block at Step 5 and steps
  along `dᵏ` at Step 6).
- `evals`: points where `F` was evaluated (all the `F_j` at one point count 1): `x⁰`, the trial
  points (`trials = iterations + backtracks`) and the recomputations (`refreshes`).
- `grad_calls`, `grad_coords`: partial-gradient computations and coordinates computed (a partial
  gradient is computed only if it is not valid at the current point).
- `sub_block`, `sub_full`: block (Step 3) and full-space (Step 6) subproblems; `sub_coords`: sum
  of their dimensions; `sub_dual_iters`: iterations of the dual solvers; `sub_max_gap`: largest
  duality gap relative to `max(ρ/2‖s‖², |θ|)`; `sub_inexact`: subproblems whose gap exceeded both
  `1e-10 max(ρ/2‖s‖², |θ|)` and `100 floor` (see [`SubSolution`](@ref)).
- `repartitions`: regroupings of the blocks after a step along `dᵏ`.
- `grad_cost`, `eval_cost`: cost of the partial gradients and of the evaluations of `F`, in units
  of a full pass through the data ([`cost`](@ref)); `work = grad_cost + eval_cost` (one iteration
  of the method with one block and unit step costs 2). `grad_cost_all`: `grad_cost` without the
  gradient cache of separable problems (equal to `grad_cost` otherwise).
- Visits of Step 6 at a point that is not ε-critical (every block satisfied `ρ‖s_i‖ < ε`):
  `s6_noncrit` such visits, `s6_big` of them with `ρ‖dᵏ‖ ≥ √q ε`; `s6_ratio_med`, `s6_ratio_max`:
  median and maximum over these visits of `‖dᵏ‖²/Σ_i‖s_i‖²` (`Inf` when every `s_i = 0`).
- `elapsed`: wall-clock seconds.
"""
struct ProxBCDResult
    x::Vector{Float64}
    F::Vector{Float64}
    status::Symbol
    crit::Float64
    iterations::Int
    block_steps::Int
    full_steps::Int
    evals::Int
    trials::Int
    backtracks::Int
    grad_calls::Int
    grad_coords::Int
    sub_block::Int
    sub_full::Int
    sub_coords::Int
    sub_dual_iters::Int
    sub_max_gap::Float64
    sub_inexact::Int
    repartitions::Int
    refreshes::Int
    grad_cost::Float64
    eval_cost::Float64
    work::Float64
    grad_cost_all::Float64
    s6_noncrit::Int
    s6_big::Int
    s6_ratio_med::Float64
    s6_ratio_max::Float64
    elapsed::Float64
end

function _check(o::ProxBCDOptions)
    o.rho > 0 || throw(ArgumentError("need rho > 0"))
    0 < o.alpha < 1 || throw(ArgumentError("need 0 < alpha < 1"))
    o.epsilon > 0 || throw(ArgumentError("need epsilon > 0"))
    o.max_backtracks >= 0 || throw(ArgumentError("need max_backtracks ≥ 0"))
    o.refresh_every >= 1 || throw(ArgumentError("need refresh_every ≥ 1"))
    return nothing
end

"""
    proxbcd(P, H, x0, blocks; options=ProxBCDOptions()) -> ProxBCDResult

Algorithm 1 (ProxBCD) for `F = f + h`, with `f` given by the [`SmoothPart`](@ref) `P` and `h` by
the [`HTerm`](@ref) `H`, from `x0 ∈ dom h` and the partition `blocks` of `1:n` (`q` blocks).

1. Blocks are visited in cyclic order, starting at the block after the one of the last accepted
   step (the blocks are ordered by their smallest coordinate).
2. Step 3: the block subproblem gives `s_i`; if `ρ‖s_i‖ ≥ ε`, Step 5 runs an Armijo search
   along `s_i` with first trial `min{1, 2t_{k−1}}` (`t_{k−1}` the last accepted step, any block;
   `t_{−1} = 1/2`) and halvings; otherwise (Step 4) the next block is tried.
3. Step 6, when every block was found small: `dᵏ = d_ρ(xᵏ)` in the full space; stop if
   `ρ‖dᵏ‖ ≤ ε`; otherwise Armijo step along `dᵏ` (same first trial), and the coordinates are
   regrouped into `q` blocks of balanced sizes by decreasing `|dᵏ_l|`; the cyclic order then
   restarts at the block holding the largest `|dᵏ_l|`.

With `q = 1` this is the proximal gradient method of Tanabe, Fukuda and Yamashita (2019) with the
same line search (the `ProxGrad` method of the experiments).

Implementation notes (none changes the iterates): partial gradients are kept per coordinate at
the current point, so Step 6 reuses those of the blocks; the trial point is clamped to the box
(removes rounding outside `dom h`); `F(xᵏ + tU_is) − F(xᵏ)` is computed on the data touched by
the block; `f` is recomputed from scratch every `refresh_every` accepted steps.
"""
function proxbcd(P::SmoothPart, H::HTerm, x0::AbstractVector, blocks0::Vector{Vector{Int}};
                 options::ProxBCDOptions=ProxBCDOptions())
    o = options
    _check(o)
    n, m = nvar(P), nobj(P)
    sort(reduce(vcat, blocks0)) == collect(1:n) || throw(ArgumentError("blocks must partition 1:n"))
    length(H.mu) == m && length(H.lo) == n || throw(ArgumentError("HTerm dimensions"))
    in_box(H, x0, 1:n) || throw(ArgumentError("x0 must lie in dom h"))
    ε, α, ρ = o.epsilon, o.alpha, o.rho
    t_start = time()

    x = Vector{Float64}(x0)
    fx = reset!(P, x)
    hx = hvalues(H, x)
    sortblocks(bs) = sort!([sort(b) for b in bs]; by=first)
    blocks = sortblocks(deepcopy(blocks0))
    G = zeros(m, n)
    have = falses(n)                   # partial gradient of coordinate l valid at the current point
    tprev = 1.0                        # last accepted step (min{1, 2t_{−1}} = 1)
    last_coord = 0                     # smallest coordinate of the last accepted block

    k = 0; block_steps = 0; full_steps = 0
    evals = 1; trials = 0; backtracks = 0
    grad_calls = 0; grad_coords = 0
    sub_block = 0; sub_full = 0; sub_coords = 0; sub_iters = 0; sub_gap = 0.0; sub_inexact = 0
    repartitions = 0; refreshes = 0; since_refresh = 0
    grad_cost = 0.0; eval_cost = 1.0
    gsep = o.grad_cache && separable(P)
    have_all = falses(gsep ? n : 0)    # validity without the cache, kept only to count grad_cost_all
    grad_cost_all = 0.0
    s6_noncrit = 0; s6_big = 0; s6_ratios = Float64[]
    crit = NaN

    work() = grad_cost + eval_cost
    function finish(status)
        return ProxBCDResult(copy(x), fx .+ hx, status, crit, k, block_steps, full_steps, evals,
                             trials, backtracks, grad_calls, grad_coords, sub_block, sub_full,
                             sub_coords, sub_iters, sub_gap, sub_inexact, repartitions, refreshes,
                             grad_cost, eval_cost, work(), gsep ? grad_cost_all : grad_cost,
                             s6_noncrit, s6_big,
                             isempty(s6_ratios) ? NaN : sort(s6_ratios)[(length(s6_ratios) + 1) ÷ 2],
                             isempty(s6_ratios) ? NaN : maximum(s6_ratios), time() - t_start)
    end
    budget() = k >= o.max_iter ? :max_iter : evals >= o.max_evals ? :max_evals :
               work() >= o.max_work ? :max_work : time() - t_start > o.max_time ? :max_time : :ok

    function ensure_grad!(idx)
        if gsep
            miss_all = [i for i in idx if !have_all[i]]
            if !isempty(miss_all)
                grad_cost_all += cost(P, miss_all)
                have_all[miss_all] .= true
            end
        end
        miss = [i for i in idx if !have[i]]
        isempty(miss) && return
        G[:, miss] .= jac(P, miss)
        have[miss] .= true
        grad_calls += 1
        grad_coords += length(miss)
        grad_cost += cost(P, miss)
        return
    end

    function subproblem(idx, full::Bool)
        ensure_grad!(idx)
        sol = solve_subproblem(view(G, :, idx), view(x, idx), view(H.lo, idx), view(H.hi, idx),
                               H.mu, ρ; tol=o.sub_tol)
        full ? (sub_full += 1) : (sub_block += 1)
        sub_coords += length(idx)
        sub_iters += sol.iterations
        scale = max(ρ / 2 * dot(sol.s, sol.s), abs(sol.theta), floatmin(Float64))
        sub_gap = max(sub_gap, sol.gap / scale)
        sol.gap > max(1e-10 * scale, 100 * sol.floor) && (sub_inexact += 1)
        return sol
    end

    # Armijo search along s on the coordinates idx (Step 5, or the step along dᵏ of Step 6).
    # Returns (:accepted | :failed | budget status, t).
    function armijo!(idx, s, θ, t)
        xI = x[idx]
        l1x = has_l1(H) ? sum(abs, xI) : 0.0
        for _ in 0:o.max_backtracks
            st = budget()
            st === :ok || return st, t
            z = clamp.(xI .+ t .* s, view(H.lo, idx), view(H.hi, idx))
            ts = z .- xI
            Δf = trial!(P, idx, ts)
            evals += 1; trials += 1
            eval_cost += cost(P, idx)
            Δh = has_l1(H) ? H.mu .* (sum(abs, z) - l1x) : zeros(m)
            if all(Δf .+ Δh .<= α * t * θ)
                accept!(P)
                x[idx] .= z
                fx .+= Δf
                hx .+= Δh
                return :accepted, t
            end
            backtracks += 1
            t /= 2
        end
        return :failed, t
    end

    first_trial() = min(1.0, 2tprev)

    function after_accept!(idx, t, full)
        k += 1
        full ? (full_steps += 1) : (block_steps += 1)
        tprev = t
        last_coord = minimum(idx)
        # a step changes every partial gradient in general; with separable f only those of the
        # moved coordinates
        gsep ? (have[idx] .= false; fill!(have_all, false)) : fill!(have, false)
        since_refresh += 1
        if since_refresh >= o.refresh_every
            fx = reset!(P, x)
            hx = hvalues(H, x)
            evals += 1; eval_cost += 1.0; refreshes += 1; since_refresh = 0
        end
        return
    end

    # q blocks of balanced sizes by decreasing |d_l| (ties by index); the cyclic order restarts at
    # the block of the largest |d_l|.
    function repartition!(d)
        q = length(blocks)
        q >= 2 || return
        ord = sortperm(abs.(d); rev=true)
        newbs = Vector{Vector{Int}}()
        p = 0
        for j in 1:q
            sz = div(n, q) + (j <= n % q ? 1 : 0)
            push!(newbs, ord[p+1:p+sz])
            p += sz
        end
        blocks = sortblocks(newbs)
        repartitions += 1
        ti = findfirst(b -> ord[1] in b, blocks)
        last_coord = minimum(blocks[mod1(ti - 1, q)])
        return
    end

    function cyclic_order()
        q = length(blocks)
        p = last_coord == 0 ? 0 : findfirst(b -> last_coord in b, blocks)
        p === nothing && (p = 0)
        return [mod1(p + j, q) for j in 1:q]
    end

    while true
        st = budget()
        st === :ok || return finish(st)
        # Steps 1–5
        accepted = false
        ss2 = 0.0                                  # Σ‖s_i‖² of the blocks found small (Step 4)
        for i in cyclic_order()
            idx = blocks[i]
            sol = subproblem(idx, false)
            if ρ * norm(sol.s) >= ε                # Step 3 → Step 5
                status, t = armijo!(idx, sol.s, sol.theta, first_trial())
                status === :accepted || return finish(status === :failed ? :linesearch : status)
                after_accept!(idx, t, false)
                accepted = true
                break
            end
            ss2 += dot(sol.s, sol.s)               # Step 4
        end
        accepted && continue
        # Step 6
        d = subproblem(collect(1:n), true)
        crit = ρ * norm(d.s)
        crit <= ε && return finish(:critical)
        s6_noncrit += 1
        crit >= sqrt(length(blocks)) * ε && (s6_big += 1)
        push!(s6_ratios, ss2 > 0 ? dot(d.s, d.s) / ss2 : Inf)
        all_idx = collect(1:n)
        status, t = armijo!(all_idx, d.s, d.theta, first_trial())
        status === :accepted || return finish(status === :failed ? :linesearch : status)
        after_accept!(all_idx, t, true)
        repartition!(d.s)
    end
end

"""
    criticality(P, H, x, ρ) -> Float64

`ρ‖d_ρ(x)‖`, the criticality measure of the stopping test, recomputed from scratch at `x`
(fresh full gradient). Changes the current point of `P` to `x`.
"""
function criticality(P::SmoothPart, H::HTerm, x::AbstractVector, ρ::Real)
    reset!(P, x)
    n = nvar(P)
    G = jac(P, collect(1:n))
    sol = solve_subproblem(G, x, H.lo, H.hi, H.mu, ρ)
    return ρ * norm(sol.s)
end
