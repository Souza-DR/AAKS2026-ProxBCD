# Tests of ProxBCD:  julia --project=. -e 'using Pkg; Pkg.test()'
using Test
using LinearAlgebra
using Random
using ProxBCD

# ψ(s) = max_j {⟨g_j, s⟩ + h_j(x + s) − h_j(x)} + ρ/2‖s‖², computed directly.
function psi(G, x, lo, hi, mu, ρ, s)
    z = x .+ s
    all(lo .<= z .<= hi) || return Inf
    return maximum(G * s .+ mu .* (sum(abs, z) - sum(abs, x))) + ρ / 2 * dot(s, s)
end

# Proximal gradient method of Tanabe, Fukuda and Yamashita (2019) with the Armijo search of
# Algorithm 1 (first trial min{1, 2t_{k−1}}, halvings), stopping when ρ‖d_ρ(x)‖ ≤ ε; stateless
# evaluations. Reference for q = 1.
function tanabe_reference(P, H, x0, ε, α, ρ; max_iter=10_000)
    x = copy(x0)
    n = length(x)
    xs = [copy(x)]
    tprev = 1.0
    for _ in 1:max_iter
        reset!(P, x)
        G = jac(P, collect(1:n))
        sol = solve_subproblem(G, x, H.lo, H.hi, H.mu, ρ)
        ρ * norm(sol.s) <= ε && return x, xs
        Fx = fvalues(P, x) .+ hvalues(H, x)
        t = min(1.0, 2tprev)
        while true
            xt = clamp.(x .+ t .* sol.s, H.lo, H.hi)
            all(fvalues(P, xt) .+ hvalues(H, xt) .<= Fx .+ α * t * sol.theta) && (x = xt; break)
            t /= 2
        end
        tprev = t
        push!(xs, copy(x))
    end
    return x, xs
end

remark_problem() = SepPower("remark", zeros(2, 2), [1.0 1.0; 1.0 2.0], [-1.0 -1.0; 1.0 1.0], [1.0, 1.0])

function test_problems()
    n = 60
    return [
        ("holder3", holder3_problem(n; seed=2)),
        ("linear-power", linear_power_problem(n, 6; overlap=0.3)),
        ("ff1", FF1(n)),
        ("lp-sparse", lp_sparse_problem(50; c=1.0)[1]),
        ("lp-dense", lp_dense_problem(n; p=1.5)),
        ("lp-blockdiag", lp_blockdiag_problem(n, 6; spread=3.0)[1]),
    ]
end

hterms(P) = (n = nvar(P); m = nobj(P);
             [("zero", hzero(m, n)), ("l1", hl1(0.05 .* (1:m), n)),
              ("box", hbox(m, fill(-0.3, n), fill(0.4, n))),
              ("l1+box", HTerm(0.05 .* (1:m), fill(-0.3, n), fill(0.4, n)))])

@testset "ProxBCD" begin
    @testset "subproblem: exact solution (duality gap) and optimality" begin
        rng = MersenneTwister(1)
        for m in (1, 2, 3, 4), kind in (:zero, :l1, :box, :l1box), near in (false, true), _ in 1:10
            nb = rand(rng, 1:30)
            G = randn(rng, m, nb)
            if near                                     # near a Pareto critical point
                γ = min_norm_weights(G)
                G .-= (1 - 1e-4) .* (G' * γ)'
            end
            lo = kind in (:box, :l1box) ? -rand(rng, nb) : fill(-Inf, nb)
            hi = kind in (:box, :l1box) ? rand(rng, nb) : fill(Inf, nb)
            x = kind in (:box, :l1box) ? lo .+ rand(rng, nb) .* (hi .- lo) : randn(rng, nb)
            mu = kind in (:l1, :l1box) ? rand(rng, m) : zeros(m)
            ρ = rand(rng, (0.1, 1.0, 10.0))
            sol = solve_subproblem(G, x, lo, hi, mu, ρ)
            scale = max(ρ / 2 * dot(sol.s, sol.s), abs(sol.theta))
            @test sol.gap >= -1e-15
            @test sol.gap <= max(1e-10 * scale, 100 * sol.floor)            # KKT residual
            @test all(sol.gamma .>= 0) && sum(sol.gamma) ≈ 1
            @test sol.theta ≈ maximum(G * sol.s .+ mu .* (sum(abs, x .+ sol.s) - sum(abs, x)))
            @test all(lo .- 1e-12 .<= x .+ sol.s .<= hi .+ 1e-12)
            ψ0 = psi(G, x, lo, hi, mu, ρ, clamp.(x .+ sol.s, lo, hi) .- x)
            for _ in 1:20                                # no feasible perturbation does better
                δ = 1e-3 * randn(rng, nb)
                s2 = clamp.(x .+ sol.s .+ δ, lo, hi) .- x
                @test ψ0 <= psi(G, x, lo, hi, mu, ρ, s2) + 1e-12 * max(1, abs(ψ0))
            end
            @test sol.theta <= -ρ * dot(sol.s, sol.s) + 1e-12 * max(1, ρ * dot(sol.s, sol.s))
        end
        # h ≡ 0: s = −Gᵀγ/ρ with γ the minimum-norm weights.
        G = randn(MersenneTwister(2), 3, 10)
        sol = solve_subproblem(G, zeros(10), fill(-Inf, 10), fill(Inf, 10), zeros(3), 2.0)
        @test sol.s ≈ -(G' * min_norm_weights(G)) ./ 2 atol = 1e-10
        # ℓ₁ with m = 1: soft-thresholding.
        g = [0.5, -2.0, 0.1]; x = [1.0, 0.0, -0.05]
        sol = solve_subproblem(reshape(g, 1, 3), x, fill(-Inf, 3), fill(Inf, 3), [0.3], 1.0)
        @test x .+ sol.s ≈ sign.(x .- g) .* max.(abs.(x .- g) .- 0.3, 0)
    end

    @testset "problems: gradients, incremental trials, costs" begin
        rng = MersenneTwister(3)
        for (name, P) in test_problems()
            n, m = nvar(P), nobj(P)
            x = 0.3 .* randn(rng, n)
            f = reset!(P, x)
            @test f ≈ fvalues(P, x)
            idx = sort(randperm(rng, n)[1:5])
            J = jac(P, idx)
            @test size(J) == (m, 5)
            h = 1e-6
            for (c, i) in enumerate(idx)
                e = zeros(n); e[i] = h
                @test J[:, c] ≈ (fvalues(P, x .+ e) .- fvalues(P, x .- e)) ./ (2h) rtol = 1e-4 atol = 1e-6
            end
            s = 0.1 .* randn(rng, 5)
            Δ = trial!(P, idx, s)
            xt = copy(x); xt[idx] .+= s
            @test Δ ≈ fvalues(P, xt) .- fvalues(P, x) rtol = 1e-10 atol = 1e-12
            accept!(P)
            @test jac(P, idx) ≈ (reset!(P, xt); jac(P, idx))
            @test 0 < cost(P, idx) <= 1
            @test cost(P, collect(1:n)) ≈ 1
            hl = holder(P)
            @test length(hl.beta) == m && all(0 .< hl.beta .<= 1)
        end
    end

    @testset "blockwise critical, not Pareto critical: step along dᵏ" begin
        r = proxbcd(remark_problem(), hzero(2, 2), zeros(2), [[1], [2]]; options=ProxBCDOptions(epsilon=1e-8))
        @test r.status === :critical
        @test r.full_steps >= 1 && r.s6_noncrit >= 1 && r.s6_big >= 1 && r.s6_ratio_max == Inf
        @test criticality(remark_problem(), hzero(2, 2), r.x, 1.0) <= 1e-8
    end

    @testset "q = 1 coincides with the proximal gradient method" begin
        # (at most 100 iterations: beyond that, on holder3 without convergence, the rounding of the
        # incremental evaluations against the stateless ones of the reference grows to ~1e-5)
        for (name, P) in test_problems()[[1, 2, 3, 5]], (hn, H) in hterms(P)
            n = nvar(P)
            x0 = project_box(H, 0.2 .* randn(MersenneTwister(4), n))
            o = ProxBCDOptions(epsilon=1e-3, max_iter=100, refresh_every=typemax(Int))
            res = proxbcd(P, H, x0, [collect(1:n)]; options=o)
            xr, xs = tanabe_reference(P, H, x0, 1e-3, 1e-4, 1.0; max_iter=100)
            @test res.iterations == length(xs) - 1
            @test res.x ≈ xr rtol = 1e-9 atol = 1e-12
            @test res.repartitions == 0 && res.full_steps == 0
            @test res.sub_block == res.iterations + (res.status === :critical)
        end
    end

    @testset "termination certificate and counting identities" begin
        for (name, P) in test_problems(), (hn, H) in hterms(P)
            n = nvar(P)
            x0 = project_box(H, 0.5 .* randn(MersenneTwister(6), n))
            for q in (1, 6)
                res = proxbcd(P, H, x0, even_partition(n, q);
                              options=ProxBCDOptions(epsilon=5e-2, max_iter=20_000, refresh_every=50))
                @test res.status === :critical
                @test criticality(P, H, res.x, 1.0) <= 5e-2 * (1 + 1e-8)       # ρ‖d_ρ(x)‖ ≤ ε at exit
                @test res.F ≈ fvalues(P, res.x) .+ hvalues(H, res.x) rtol = 1e-9
                @test all(res.F .<= fvalues(P, x0) .+ hvalues(H, x0))
                @test res.evals == 1 + res.trials + res.refreshes
                @test res.trials == res.iterations + res.backtracks
                @test res.iterations == res.block_steps + res.full_steps
                @test res.repartitions == (q == 1 ? 0 : res.full_steps)
                @test res.s6_noncrit == res.full_steps
                @test res.sub_inexact == 0
                @test res.work ≈ res.grad_cost + res.eval_cost
            end
        end
    end

    @testset "gradient cache on separable f: same iterates, less gradient work" begin
        P = holder3_problem(80; seed=5)
        for (hn, H) in hterms(P)
            x0 = project_box(H, 0.5 .* randn(MersenneTwister(14), 80))
            run(gc) = proxbcd(P, H, x0, even_partition(80, 8); options=ProxBCDOptions(epsilon=1e-3, grad_cache=gc))
            a, b = run(false), run(true)
            @test a.x == b.x && a.iterations == b.iterations && a.evals == b.evals
            @test a.eval_cost == b.eval_cost && (a.s6_noncrit, a.s6_big) == (b.s6_noncrit, b.s6_big)
            @test b.grad_cost <= a.grad_cost && a.grad_cost_all == a.grad_cost
            @test b.grad_cost_all ≈ a.grad_cost rtol = 1e-12
        end
        Q = lp_dense_problem(40; p=1.5)                  # not separable: the cache is off
        z0 = randn(MersenneTwister(15), 40)
        ra, rc = (proxbcd(Q, hzero(2, 40), z0, even_partition(40, 4); options=ProxBCDOptions(epsilon=1e-3, grad_cache=gc))
                  for gc in (false, true))
        @test ra.x == rc.x && ra.grad_cost == rc.grad_cost == rc.grad_cost_all
    end

    @testset "one objective, separable h: ‖dᵏ‖² = Σ‖s_i‖² at Step 6" begin
        rng = MersenneTwister(16)
        P1 = SepPower("one", zeros(1, 40), 0.5 .+ rand(rng, 1, 40), randn(rng, 1, 40), [0.5])
        for H in (hzero(1, 40), hl1([0.05], 40), hbox(1, fill(-0.3, 40), fill(0.4, 40)))
            r = proxbcd(P1, H, project_box(H, randn(rng, 40)), even_partition(40, 8);
                        options=ProxBCDOptions(epsilon=1e-6))
            @test r.status === :critical
            @test r.s6_big == 0
            r.s6_noncrit > 0 && @test r.s6_ratio_max ≈ 1 rtol = 1e-8
        end
    end

    @testset "experiments: CSV row and resumption" begin
        spec = (family=:holder3, n=100, version=:V2box)
        dir = mktempdir()
        base = ProxBCDOptions(max_work=200.0)
        run_plan([(spec, 1)]; name="t", outdir=dir, base=base, verbose=false)
        run_plan([(spec, 1)]; name="t", outdir=dir, base=base, verbose=false)   # nothing to add
        rows = read_rows(joinpath(dir, "t.csv"))
        @test length(rows) == 2 && [r["method"] for r in rows] == collect(METHODS)
        @test [r["q"] for r in rows] == ["20", "1"]
        r = run_one(spec, 1, "ProxBCD"; base=base)
        @test r.instance == instance_label(spec) == rows[1]["instance"]
        @test parse(Float64, rows[1]["work"]) ≈ r.work rtol = 1e-9
        tasks = record_tasks()
        @test length(tasks) == 19_200 && length(unique(first.(tasks))) == 456
    end

    @testset "argument checks" begin
        P = linear_power_problem(4, 2)
        @test_throws ArgumentError proxbcd(P, hzero(2, 4), zeros(4), [[1, 2]])
        @test_throws ArgumentError proxbcd(P, hbox(2, zeros(4), ones(4)), fill(2.0, 4), [[1, 2], [3, 4]])
        @test_throws ArgumentError proxbcd(P, hzero(2, 4), zeros(4), [[1, 2], [3, 4]];
                                           options=ProxBCDOptions(alpha=1.0))
        @test_throws ArgumentError run_one((family=:holder3, n=10, version=:V1), 1, "q1")
    end
end
