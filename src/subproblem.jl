# ---------------------------------------------------------------------------
# Block subproblem (Step 3 of Algorithm 1) and full-space subproblem (Step 6),
# solved through the dual problem on the unit simplex
# ---------------------------------------------------------------------------
#
#   min_s  ψ(s) = max_j ℓ_j(s) + (ρ/2)‖s‖²,   ℓ_j(s) = ⟨g_j, s⟩ + h_j(x + U s) − h_j(x),
#
# with g_j the partial gradients on the block. By Sion's minimax theorem the
# problem equals max_{γ ∈ Δ} φ(γ), φ(γ) = min_s Σ_j γ_j ℓ_j(s) + (ρ/2)‖s‖². For
# h_j = μ_j‖·‖₁ + δ_[l,u] the inner minimizer has the closed form
#
#   s(γ) = clamp(soft(x_I − v/ρ, w/ρ), l_I, u_I) − x_I,   v = Gᵀγ,  w = Σ_j γ_j μ_j,
#
# (soft-threshold with weight Σγ_jμ_j, then projection onto the box; for h ≡ 0,
# s = −v/ρ). φ is concave and differentiable with ∇φ(γ) = ℓ(s(γ)) (Danskin), and
# the duality gap at γ is
#
#   gap(γ) = ψ(s(γ)) − φ(γ) = max_j ℓ_j(s(γ)) − Σ_j γ_j ℓ_j(s(γ)) ≥ 0,
#
# so ρ/2 ‖s(γ) − s*‖² ≤ gap(γ): the gap is the KKT residual reported and tested.

"""
    SubSolution

Solution of one subproblem ([`solve_subproblem`](@ref)): step `s`, multipliers `gamma ∈ Δ`, model values `ell`
(`ℓ_j(s)`), `theta = max_j ℓ_j(s)` (the `θ_i^k` of Step 5), duality `gap`
(KKT residual, `ρ/2‖s − s*‖² ≤ gap`), number of dual iterations and the rounding
level `floor` of the gap (a gap of a few `floor` is the best floating point allows).
"""
struct SubSolution
    s::Vector{Float64}
    gamma::Vector{Float64}
    ell::Vector{Float64}
    theta::Float64
    gap::Float64
    iterations::Int
    floor::Float64      # rounding level of the gap (see `_gap_floor`)
end

# Rounding level of ℓ_j(s) = Σ_c G_jc s_c (+ ℓ₁ term): eps times the largest sum of
# |G_jc| times the size of the terms that form s_c — |s_c|, |x_c| (s_c = bound − x_c) and
# Σ_i |G_ic|/ρ (v = Gᵀγ: cancellation when the gradients nearly oppose, and γ itself is
# only known to eps, which moves ℓ by up to eps Σ_i|G_ic|/ρ per unit of |G_jc|).
function _gap_floor(G, s, xI, mu, γ, ρ)
    m, nb = size(G)
    sc = 0.0
    for j in 1:m
        t = 0.0
        for c in 1:nb
            va = 0.0
            for i in 1:m
                va += abs(G[i, c])
            end
            t += abs(G[j, c]) * (abs(s[c]) + abs(xI[c]) + va / ρ)
        end
        mu[j] > 0 && (t += mu[j] * (sum(abs, xI) + sum(abs, s)))
        sc = max(sc, t)
    end
    return eps(Float64) * sc
end

soft(y, τ) = sign(y) * max(abs(y) - τ, 0.0)

# Inner minimizer s(γ) and model values ℓ(s(γ)). Free coordinates take
# s_c = −(v_c ± w)/ρ directly (no rounding at the size of x_c); clamped or thresholded
# coordinates take s_c = bound − x_c or −x_c.
function _inner!(s, ell, G, xI, lo, hi, mu, ρ, γ, l1, l1x)
    m, nb = size(G)
    w = l1 ? dot(mu, γ) : 0.0
    @inbounds for c in 1:nb
        v = 0.0
        for j in 1:m
            v += G[j, c] * γ[j]
        end
        y = xI[c] - v / ρ
        if l1 && abs(y) <= w / ρ
            sc = -xI[c]                                   # thresholded to 0
        else
            sc = l1 ? -(v + sign(y) * w) / ρ : -v / ρ
        end
        z = xI[c] + sc
        if z < lo[c]
            sc = lo[c] - xI[c]
        elseif z > hi[c]
            sc = hi[c] - xI[c]
        end
        s[c] = sc
    end
    mul!(ell, G, s)
    if l1
        dn = 0.0
        @inbounds for c in 1:nb
            dn += abs(xI[c] + s[c])
        end
        dn -= l1x
        ell .+= mu .* dn
    end
    return s, ell
end

_gap(ell, γ) = maximum(ell) - dot(γ, ell)
_phi(ell, γ, s, ρ) = dot(γ, ell) + ρ / 2 * dot(s, s)

"""
    solve_subproblem(G, xI, lo, hi, mu, ρ; tol=1e-12, max_iter=200) -> SubSolution

Exact solution of `min_s max_j {⟨G[j,:], s⟩ + h_j(x + U s) − h_j(x)} + (ρ/2)‖s‖²`
with `h_j = mu[j]‖·‖₁ + δ_[lo,hi]` restricted to the block (`xI`, `lo`, `hi` are the
block coordinates; `G` is `m × n_i`). `x_I` must lie in the box.

Dual solvers: `m = 2`, `h ≡ 0` — minimum-norm element of the convex hull of the
rows (closed form); `m = 1` — closed form;
`m = 2` with `h` — bisection on `φ'(γ₁)` (monotone); `m ≥ 3` — active-set Newton
ascent on `φ` (exact quadratic model on each pattern, exact line search). Iterations stop when the duality gap is
at most `max(tol · max(ρ/2‖s‖², |θ|), 4 floor)`.
"""
function solve_subproblem(G::AbstractMatrix, xI::AbstractVector, lo::AbstractVector,
                          hi::AbstractVector, mu::AbstractVector, ρ::Real;
                          tol::Real=1e-12, max_iter::Int=200)
    m, nb = size(G)
    l1 = any(>(0), mu)
    box = any(isfinite, lo) || any(isfinite, hi)
    l1x = l1 ? sum(abs, xI) : 0.0
    s = zeros(nb)
    ell = zeros(m)
    inner!(γ) = _inner!(s, ell, G, xI, lo, hi, mu, ρ, γ, l1, l1x)
    target() = max(tol * max(ρ / 2 * dot(s, s), abs(maximum(ell))), 4 * _gap_floor(G, s, xI, mu, fill(1.0 / m, m), ρ),
                   floatmin(Float64))
    if m == 1
        γ = [1.0]
        inner!(γ)
        return SubSolution(copy(s), γ, copy(ell), ell[1], 0.0, 0, _gap_floor(G, s, xI, mu, γ, ρ))
    end
    if !l1 && !box && m == 2
        γ = min_norm_weights(G)
        inner!(γ)
        return SubSolution(copy(s), γ, copy(ell), maximum(ell), _gap(ell, γ), 0, _gap_floor(G, s, xI, mu, γ, ρ))
    end
    sol = m == 2 ? _bisection(inner!, s, ell, target, max_iter) :
          _newton(inner!, s, ell, target, G, xI, lo, hi, mu, ρ, max_iter)
    # m ≥ 3, Newton stalled above the target with support on an edge: polish on the edge.
    supp = findall(>(0), sol.gamma)
    if m >= 3 && length(supp) == 2 && sol.gap > target()
        alt = _bisection(inner!, s, ell, target, max_iter, m, supp[1], supp[2])
        alt.gap < sol.gap && (sol = SubSolution(alt.s, alt.gamma, alt.ell, alt.theta, alt.gap,
                                                sol.iterations + alt.iterations, NaN))
    end
    return SubSolution(sol.s, sol.gamma, sol.ell, sol.theta, sol.gap, sol.iterations,
                       _gap_floor(G, sol.s, xI, mu, sol.gamma, ρ))
end

function _finish(inner!, s, ell, γ, it)
    inner!(γ)
    return SubSolution(copy(s), γ, copy(ell), maximum(ell), _gap(ell, γ), it, NaN)
end

# Bisection on the edge {γ_p + γ_q = 1} of the simplex (m = 2: the whole simplex):
# a ↦ φ(a e_p + (1 − a) e_q) is concave with nonincreasing derivative ℓ_p − ℓ_q.
# The gap is measured over all m objectives.
function _bisection(inner!, s, ell, target, max_iter, m=2, p=1, q=2)
    best_gap = Inf
    edge(a) = (γ = zeros(m); γ[p] = a; γ[q] = 1 - a; γ)
    best = edge(1.0)
    function try!(a)
        γ = edge(a)
        inner!(γ)
        g = _gap(ell, γ)
        if g < best_gap
            best_gap = g
            best = γ
        end
        return ell[p] - ell[q], g
    end
    d1, g1 = try!(1.0)
    d1 >= 0 && return _finish(inner!, s, ell, edge(1.0), 0)     # vertex p optimal on the edge
    d0, g0 = try!(0.0)
    d0 <= 0 && return _finish(inner!, s, ell, edge(0.0), 0)     # vertex q optimal on the edge
    a, b = 0.0, 1.0
    it = 0
    while it < max_iter
        it += 1
        c = (a + b) / 2
        (c == a || c == b) && break
        dc, gc = try!(c)
        gc <= target() && break
        dc > 0 ? (a = c) : (b = c)
    end
    return _finish(inner!, s, ell, best, it)
end

# m ≥ 3: active-set Newton ascent on φ. At γ, each coordinate is either fixed
# (clamped to the box or thresholded to 0: s_c constant) or free with sign σ_c
# (s_c = −a_c·γ/ρ, a_c = G[:, c] + σ_c μ). On that pattern φ is the concave quadratic
# γ ↦ κᵀγ − ½γᵀQγ + const, Q = Σ_free a_c a_cᵀ/ρ, κ = ℓ(s(γ)) + Qγ, maximized exactly
# over the simplex by enumeration of the supports; the step towards that maximizer
# is followed by an exact line search on the concave function t ↦ φ(γ + tδ)
# (bisection on its nonincreasing derivative ℓ(s(γ + tδ))·δ, also beyond t = 1).
function _newton(inner!, s, ell, target, G, xI, lo, hi, mu, ρ, max_iter)
    m, nb = size(G)
    γ = fill(1.0 / m, m)
    best_gap = Inf
    best = copy(γ)
    it = 0
    stall = 0
    φbest = -Inf
    Q = zeros(m, m)
    a = zeros(m)
    while it < max_iter
        it += 1
        inner!(γ)
        g = _gap(ell, γ)
        if g < best_gap
            best_gap = g
            best = copy(γ)
        end
        g <= target() && break
        φγ = _phi(ell, γ, s, ρ)
        if φγ > φbest + 1e-15 * abs(φγ)              # ascent stalled at rounding level?
            φbest = φγ
            stall = 0
        else
            stall += 1
            stall >= 3 && break
        end
        # Model on the pattern at γ; if the pattern changes before the middle of the model
        # step (γ on or next to a kink), rebuild the model on the pattern of the middle.
        ℓγ = copy(ell)
        pat = _pattern(G, xI, lo, hi, mu, ρ, γ)
        γn = γ
        for _ in 1:4
            _pattern_hessian!(Q, a, G, mu, ρ, pat)
            γn = _max_concave_quadratic_simplex(Q, ℓγ .+ Q * γ)
            pmid = _pattern(G, xI, lo, hi, mu, ρ, (γ .+ γn) ./ 2)
            pmid == pat && break
            pat = pmid
        end
        δ = γn .- γ
        norm(δ, 1) <= 1e-16 && break
        # Σδ = 0 in exact arithmetic; centering ℓ removes the rounding term θ·Σδ
        deriv(t) = (inner!(γ .+ t .* δ); dot(ell, δ) - sum(ell) / m * sum(δ))
        # exact line search on [0, t_max] (t_max: γ + tδ leaves the simplex); the model
        # step t = 1 may stop short of the maximizer along the line, so look beyond it.
        neg = δ .< 0
        t_max = any(neg) ? minimum(γ[neg] ./ (-δ[neg])) : 1.0
        t_max = max(t_max, 1.0)
        t = 1.0
        d1 = deriv(1.0)
        noise = 1e3 * eps(Float64) * maximum(abs, ell) * norm(δ, 1)
        abs(d1) <= noise && (d1 = 0.0)              # derivative at rounding level: Newton step
        lo_t, hi_t = d1 < 0 ? (0.0, 1.0) : (1.0, t_max)
        if d1 > 0 && t_max > 1
            if deriv(t_max) >= 0
                t = t_max
                lo_t = hi_t = t_max
            end
        end
        if lo_t < hi_t && !(d1 == 0)
            for _ in 1:60
                mid = (lo_t + hi_t) / 2
                deriv(mid) > 0 ? (lo_t = mid) : (hi_t = mid)
            end
            t = (lo_t + hi_t) / 2
        end
        t * norm(δ, 1) <= 1e-15 && break
        γ = max.(γ .+ t .* δ, 0.0)
        γ ./= sum(γ)
    end
    return _finish(inner!, s, ell, best, it)
end

# State of each coordinate of s(γ): 0 fixed (clamped to the box or thresholded to 0),
# ±1 free with that sign; classified on the value before clamping (x + s is rounded).
function _pattern(G, xI, lo, hi, mu, ρ, γ)
    nb = size(G, 2)
    w = dot(mu, γ) / ρ
    pat = zeros(Int8, nb)
    for c in 1:nb
        y = xI[c] - dot(view(G, :, c), γ) / ρ
        z = soft(y, w)
        (abs(y) <= w || z <= lo[c] || z >= hi[c]) && continue
        pat[c] = z > 0 ? 1 : -1
    end
    return pat
end

# Q = Σ_free a_c a_cᵀ/ρ, a_c = G[:, c] + σ_c μ.
function _pattern_hessian!(Q, a, G, mu, ρ, pat)
    fill!(Q, 0.0)
    for c in eachindex(pat)
        pat[c] == 0 && continue
        for j in eachindex(a)
            a[j] = G[j, c] + pat[c] * mu[j]
        end
        BLAS.ger!(1 / ρ, a, a, Q)
    end
    return Q
end

# Bordered KKT system; LU when nonsingular (pinv drops small singular values and
# loses accuracy near Pareto critical points, where Q is nearly singular on the support).
function _solve_kkt(K, rhs)
    F = lu(K; check=false)
    issuccess(F) || return pinv(K) * rhs
    sol = F \ rhs
    all(isfinite, sol) || return pinv(K) * rhs
    return sol
end

# argmax_{γ ∈ Δ, Aγ = b} κᵀγ − ½γᵀQγ (Q ⪰ 0) by enumeration of the supports; without
# constraints the maximizer always exists, with them `nothing` if no support is feasible.
function _max_concave_quadratic_simplex(Q, κ, A=zeros(0, length(κ)), b=zeros(0))
    m = length(κ)
    r = size(A, 1)
    best_val = -Inf
    best = r == 0 ? fill(1.0 / m, m) : nothing
    for mask in 1:(2^m - 1)
        S = [j for j in 1:m if (mask >> (j - 1)) & 1 == 1]
        k = length(S)
        γS = if k == 1 && r == 0
            [1.0]
        else
            K = zeros(k + 1 + r, k + 1 + r)
            K[1:k, 1:k] .= Q[S, S]
            K[1:k, k + 1] .= 1.0
            K[k + 1, 1:k] .= 1.0
            K[1:k, k+2:end] .= A[:, S]'
            K[k+2:end, 1:k] .= A[:, S]
            rhs = vcat(κ[S], 1.0, b)
            _solve_kkt(K, rhs)[1:k]
        end
        (minimum(γS) < -1e-12 || abs(sum(γS) - 1) > 1e-9) && continue
        r > 0 && norm(A[:, S] * γS .- b) > 1e-9 * max(1, norm(b)) && continue
        γS = max.(γS, 0.0)
        γS ./= sum(γS)
        γ = zeros(m)
        γ[S] .= γS
        val = dot(κ, γ) - dot(γ, Q * γ) / 2
        if val > best_val
            best_val = val
            best = γ
        end
    end
    return best
end

# ---------------------------------------------------------------------------
# Minimum-norm element of conv{rows of G} (h ≡ 0)
# ---------------------------------------------------------------------------

"""
    min_norm_weights(G) -> γ

Weights `γ` in the unit simplex minimizing `‖Gᵀγ‖` (`G` is `m × n`). With `h ≡ 0` the subproblem
solution is `s = −Gᵀγ/ρ`. `m = 2`: closed form (used by [`solve_subproblem`](@ref)); `3 ≤ m ≤ 10`:
enumeration of the supports.
"""
function min_norm_weights(G::AbstractMatrix{<:Real})
    m = size(G, 1)
    m == 1 && return [1.0]
    m == 2 && return _min_norm_two_rows(G)
    m <= 10 || throw(ArgumentError("min_norm_weights: m ≤ 10"))
    return _min_norm_enumeration(Matrix{Float64}(G * G'))
end

# m = 2 from the rows: λ₁ = ⟨g₂, g₂ − g₁⟩/‖g₁ − g₂‖² (no cancellation in Q₁₁ − 2Q₁₂ + Q₂₂).
function _min_norm_two_rows(G)
    g1, g2 = view(G, 1, :), view(G, 2, :)
    den = 0.0
    num = 0.0
    for c in eachindex(g1)
        d = g2[c] - g1[c]
        den += d * d
        num += g2[c] * d
    end
    scale = max(dot(g1, g1), dot(g2, g2))
    den <= 1e-28 * max(scale, floatmin(Float64)) && return [1.0, 0.0]
    λ1 = clamp(num / den, 0.0, 1.0)
    return [λ1, 1.0 - λ1]
end

function _min_norm_enumeration(Q)
    m = size(Q, 1)
    best_val = Inf
    best = zeros(m)
    tol = 1e-10
    for mask in 1:(2^m - 1)
        S = [j for j in 1:m if (mask >> (j - 1)) & 1 == 1]
        k = length(S)
        λS = if k == 1
            [1.0]
        else
            K = zeros(k + 1, k + 1)
            K[1:k, 1:k] .= Q[S, S]
            K[1:k, k + 1] .= 1.0
            K[k + 1, 1:k] .= 1.0
            rhs = zeros(k + 1)
            rhs[k + 1] = 1.0
            (pinv(K) * rhs)[1:k]
        end
        (minimum(λS) < -tol || abs(sum(λS) - 1) > 1e-8) && continue
        λS = max.(λS, 0.0)
        λS ./= sum(λS)
        val = dot(λS, Q[S, S] * λS)
        if val < best_val
            best_val = val
            fill!(best, 0.0)
            best[S] .= λS
        end
    end
    return best
end
