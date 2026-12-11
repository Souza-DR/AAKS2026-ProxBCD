# ---------------------------------------------------------------------------
# Convex part h = (h_1, …, h_m) of F = f + h
# ---------------------------------------------------------------------------

"""
    HTerm(mu, lo, hi)

Convex part `h_j(x) = mu[j]‖x‖₁ + δ_[lo,hi](x)`, `j = 1, …, m`: an `ℓ₁` term with one weight per
objective (`mu[j] ≥ 0`) plus the indicator of a box common to all the objectives (entries of `lo`
and `hi` may be `-Inf` and `Inf`). It covers the three versions of the test problems: `h ≡ 0`
([`hzero`](@ref)), `h_j = μ_j‖·‖₁` ([`hl1`](@ref)) and `h_j = δ_[l,u]` ([`hbox`](@ref)). Both terms
are separable, so a block step changes `h` only on its block.
"""
struct HTerm
    mu::Vector{Float64}
    lo::Vector{Float64}
    hi::Vector{Float64}
    function HTerm(mu, lo, hi)
        length(lo) == length(hi) || throw(ArgumentError("lo and hi must have the same length"))
        all(mu .>= 0) || throw(ArgumentError("need mu ≥ 0"))
        all(lo .<= hi) || throw(ArgumentError("need lo ≤ hi"))
        return new(Vector{Float64}(mu), Vector{Float64}(lo), Vector{Float64}(hi))
    end
end

"""
    hzero(m, n) -> HTerm

`h ≡ 0` for `m` objectives and `n` variables (version V1 of the test problems).
"""
hzero(m::Integer, n::Integer) = HTerm(zeros(m), fill(-Inf, n), fill(Inf, n))

"""
    hl1(mu, n) -> HTerm

`h_j = mu[j]‖·‖₁` on `ℝⁿ` (version V2l1 of the test problems).
"""
hl1(mu::AbstractVector, n::Integer) = HTerm(mu, fill(-Inf, n), fill(Inf, n))

"""
    hbox(m, lo, hi) -> HTerm

`h_j = δ_[lo,hi]` for every `j` (version V2box of the test problems).
"""
hbox(m::Integer, lo::AbstractVector, hi::AbstractVector) = HTerm(zeros(m), lo, hi)

has_l1(H::HTerm) = any(>(0), H.mu)
has_box(H::HTerm) = any(isfinite, H.lo) || any(isfinite, H.hi)

"""
    in_box(H, x, idx) -> Bool

Whether the coordinates `idx` of `x` lie in the box of `H`.
"""
in_box(H::HTerm, x, idx) = all(i -> H.lo[i] <= x[i] <= H.hi[i], idx)

"""
    hvalues(H, x) -> Vector

`(h_1(x), …, h_m(x))`; every entry is `Inf` when `x` is outside the box.
"""
function hvalues(H::HTerm, x::AbstractVector)
    in_box(H, x, eachindex(x)) || return fill(Inf, length(H.mu))
    n1 = has_l1(H) ? sum(abs, x) : 0.0
    return H.mu .* n1
end

"""
    project_box(H, x) -> Vector

Euclidean projection of `x` onto the box of `H`.
"""
project_box(H::HTerm, x::AbstractVector) = clamp.(x, H.lo, H.hi)
