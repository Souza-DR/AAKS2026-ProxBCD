# ---------------------------------------------------------------------------
# Smooth part f of F = f + h: stateful problem interface and test problems
# ---------------------------------------------------------------------------
#
# A problem keeps the data of its *current point* (residuals, sums), so that a
# partial gradient on block I and a trial point x + U_I s cost O(cost of block I)
# instead of a full pass. Interface of `P <: SmoothPart` (see the docstring of SmoothPart):
#
#   nobj(P), nvar(P)
#   reset!(P, x)        make x the current point; return f(x)
#   jac(P, idx)         m × |idx| matrix, row j = ∇_(idx) f_j at the current point
#   trial!(P, idx, s)   f(x + U_idx s) − f(x) (vector), computed incrementally;
#                       the trial is remembered
#   accept!(P)          the last trial becomes the current point
#   cost(P, idx)        cost of a partial gradient (or of a trial) on idx, as a
#                       fraction of a full pass (default |idx|/n)
#   fvalues(P, x)       stateless f(x), for verification
#   holder(P)           (β_j, L_j bound or NaN, note) for the record of hypotheses
#
# Differences f(x + U s) − f(x) are computed directly on the touched data, not as
# a difference of two large numbers, so the Armijo test does not suffer from
# cancellation.

"""
    SmoothPart

Abstract type of the smooth part `f = (f_1, …, f_m)` of `F = f + h`. A subtype keeps the data of its
current point and implements

- `nobj(P)`, `nvar(P)`: `m` and `n`;
- `reset!(P, x)`: make `x` the current point and return `f(x)`;
- `jac(P, idx)`: the `m × |idx|` matrix whose row `j` is the partial gradient of `f_j` on the
  coordinates `idx` at the current point;
- `trial!(P, idx, s)`: `f(x + U s) − f(x)` for a step `s` on the coordinates `idx`, computed on the
  data the step touches; the trial is remembered;
- `accept!(P)`: the last trial point becomes the current point;
- `cost(P, idx)`: cost of a partial gradient or of a trial on `idx`, as a fraction of a full pass
  through the data (default `|idx|/n`);
- `separable(P)`: whether every `f_j` is a sum of functions of one variable (default `false`);
- `fvalues(P, x)`: `f(x)` computed from scratch (for verification);
- `holder(P)`: Hölder exponents `β_j` and bounds of the constants of the gradients.
"""
abstract type SmoothPart end

"""
    cost(P, idx) -> Float64

Cost of a partial gradient (or of the evaluation of a trial point) on the coordinates `idx`, as a
fraction of a full pass through the data. Default: `|idx|/n`; [`LpReg`](@ref) counts the nonzero
entries of the columns `idx`.
"""
cost(P::SmoothPart, idx) = length(idx) / nvar(P)

"""
    separable(P) -> Bool

Whether `f` is separable by coordinates (a step on a block changes no partial gradient of the
other blocks). Default `false`; `true` for [`SepPower`](@ref).
"""
separable(::SmoothPart) = false

"""
    nobj(P) -> Int

Number of objectives `m` of the [`SmoothPart`](@ref) `P`.
"""
function nobj end

"""
    nvar(P) -> Int

Number of variables `n` of the [`SmoothPart`](@ref) `P`.
"""
function nvar end

"""
    reset!(P, x) -> Vector

Make `x` the current point of `P` (recomputing the kept data from scratch) and return `f(x)`.
"""
function reset! end

"""
    jac(P, idx) -> Matrix

`m × |idx|` matrix whose row `j` is the partial gradient of `f_j` on the coordinates `idx` at the
current point of `P`.
"""
function jac end

"""
    trial!(P, idx, s) -> Vector

`f(x + U s) − f(x)` for the step `s` on the coordinates `idx` from the current point `x`, computed
on the data touched by those coordinates. The trial point is remembered for [`accept!`](@ref).
"""
function trial! end

"""
    accept!(P)

Make the last trial point of [`trial!`](@ref) the current point of `P`.
"""
function accept! end

"""
    fvalues(P, x) -> Vector

`f(x)` computed from scratch, without changing the current point of `P` (for verification).
"""
function fvalues end

"""
    holder(P) -> NamedTuple

Hölder exponents `beta` (`β_j ∈ (0, 1]`) of the gradients of the `f_j`, bounds `L` of the
constants and a `note` on their scope.
"""
function holder end

# ---------------------------------------------------------------------------
# Separable power family
#   f_j(x) = Σ_r [ a_{j,r} x_r + w_{j,r}/(1+β_j) |x_r − c_{j,r}|^{1+β_j} ]
# covers the families holder3 and linpow.
# ---------------------------------------------------------------------------

"""
    SepPower(name, a, w, c, β)

`f_j(x) = Σ_r [a[j,r] x_r + w[j,r]/(1+β_j)|x_r − c[j,r]|^{1+β_j}]` (`a`, `w`, `c` are
`m × n`, `w ≥ 0`, `β_j ∈ (0,1]`). Separable: blocks are decoupled for each objective;
the objectives are coupled only through the common descent direction.
"""
mutable struct SepPower <: SmoothPart
    name::String
    a::Matrix{Float64}
    w::Matrix{Float64}
    c::Matrix{Float64}
    β::Vector{Float64}
    x::Vector{Float64}
    tidx::Vector{Int}
    ts::Vector{Float64}
end
SepPower(name, a, w, c, β) = SepPower(name, a, w, c, Vector{Float64}(β), Float64[], Int[], Float64[])

separable(::SepPower) = true
nobj(P::SepPower) = size(P.a, 1)
nvar(P::SepPower) = size(P.a, 2)

@inline _sp_phi(P, j, r, t) = P.a[j, r] * t + P.w[j, r] / (1 + P.β[j]) * abs(t - P.c[j, r])^(1 + P.β[j])

fvalues(P::SepPower, x) = [sum(_sp_phi(P, j, r, x[r]) for r in eachindex(x)) for j in 1:nobj(P)]

function reset!(P::SepPower, x)
    P.x = Vector{Float64}(x)
    return fvalues(P, P.x)
end

function jac(P::SepPower, idx)
    m = nobj(P)
    J = zeros(m, length(idx))
    @inbounds for (k, r) in enumerate(idx), j in 1:m
        u = P.x[r] - P.c[j, r]
        J[j, k] = P.a[j, r] + P.w[j, r] * sign(u) * abs(u)^P.β[j]
    end
    return J
end

function trial!(P::SepPower, idx, s)
    m = nobj(P)
    Δ = zeros(m)
    @inbounds for (k, r) in enumerate(idx), j in 1:m
        Δ[j] += _sp_phi(P, j, r, P.x[r] + s[k]) - _sp_phi(P, j, r, P.x[r])
    end
    P.tidx = collect(idx)
    P.ts = Vector{Float64}(s)
    return Δ
end

function accept!(P::SepPower)
    P.x[P.tidx] .+= P.ts
    return nothing
end

# ∇f_j has components w sign(u)|u|^β; t ↦ sign(t)|t|^β is β-Hölder with constant
# 2^{1−β}, so ‖∇f_j(x) − ∇f_j(y)‖ ≤ max_r w_{j,r} 2^{1−β_j} n^{(1−β_j)/2} ‖x − y‖^{β_j}
# (Hölder's inequality on the sum of |·|^{2β}).
function holder(P::SepPower)
    n = nvar(P)
    L = [maximum(P.w[j, :]) * 2^(1 - P.β[j]) * n^((1 - P.β[j]) / 2) for j in 1:nobj(P)]
    return (beta=copy(P.β), L=L, note="global (separable power)")
end

"""
    holder3_problem(n; seed=1, beta=(0.3, 0.6, 0.9)) -> SepPower

Family `holder3` (`m = 3`): [`SepPower`](@ref) with `a = 0`, weights `w_{j,r} ~ U(0.5, 1.5)`,
centres `c^{(1)} = 0`, `c^{(2)} = 1`, `c^{(3)} = −1` plus `N(0, 0.1²)` noise, exponents
`1 + β_j` (random stream `MersenneTwister(seed)`). Returns the problem.
"""
function holder3_problem(n::Int; seed::Int=1, beta=(0.3, 0.6, 0.9))
    rng = MersenneTwister(seed)
    m = length(beta)
    w = 0.5 .+ rand(rng, m, n)
    base = [0.0, 1.0, -1.0]
    c = [base[mod1(j, 3)] + 0.1 * randn(rng) for j in 1:m, _ in 1:n]
    return SepPower("holder3", zeros(m, n), w, c, collect(beta))
end

"""
    linear_power_problem(n, q; p=1.5, overlap=0.0, m=2, seed=1) -> SepPower

Family `linpow`, generated as the linear-power family of the test problems of Calderón et al.
(2026): `f_i(x) = ⟨a_i, x⟩ + (1/p)Σ_l |x_l|^p`; block `k` of the contiguous partition into `q`
blocks is "owned" by objective `mod1(k, m)`: `a_i` is `N(0,1)` on its blocks and
`overlap · N(0,1)` elsewhere. With `overlap = 0` and `x = 0` every proper block is Pareto critical
while the full space is not.
"""
function linear_power_problem(n::Int, q::Int; p::Real=1.5, overlap::Real=0.0, m::Int=2, seed::Int=1)
    rng = MersenneTwister(seed)
    blocks = even_partition(n, q)
    a = zeros(m, n)
    for (k, bl) in enumerate(blocks)
        owner = mod1(k, m)
        for i in 1:m
            a[i, bl] .= i == owner ? randn(rng, length(bl)) : overlap .* randn(rng, length(bl))
        end
    end
    β = p - 1
    return SepPower("linear-power(p=$p,ω=$overlap)", a, ones(m, n), zeros(m, n), fill(β, m))
end

# ---------------------------------------------------------------------------
# FF1 (Fonseca–Fleming), a = 1/√n: nonconvex, not separable, cheap blocks
# ---------------------------------------------------------------------------

"""
    FF1(n)

Family `ff1` (Fonseca–Fleming): `f_{1,2}(x) = 1 − exp(−‖x ∓ a‖²)`, `a = 1/√n · 1`. The squared
distances are kept, so a block step costs `O(|I|)`.
"""
mutable struct FF1 <: SmoothPart
    n::Int
    a::Vector{Float64}
    x::Vector{Float64}
    S::Vector{Float64}       # ‖x − a‖², ‖x + a‖²
    tidx::Vector{Int}
    ts::Vector{Float64}
    tS::Vector{Float64}
end
FF1(n::Int) = FF1(n, fill(1 / sqrt(n), n), Float64[], zeros(2), Int[], Float64[], zeros(2))
nobj(::FF1) = 2
nvar(P::FF1) = P.n
_ff1_S(P, x) = [sum(abs2, x .- P.a), sum(abs2, x .+ P.a)]
fvalues(P::FF1, x) = 1 .- exp.(-_ff1_S(P, x))
function reset!(P::FF1, x)
    P.x = Vector{Float64}(x)
    P.S = _ff1_S(P, P.x)
    return 1 .- exp.(-P.S)
end
function jac(P::FF1, idx)
    e = exp.(-P.S)
    J = zeros(2, length(idx))
    for (k, r) in enumerate(idx)
        J[1, k] = 2 * (P.x[r] - P.a[r]) * e[1]
        J[2, k] = 2 * (P.x[r] + P.a[r]) * e[2]
    end
    return J
end
function trial!(P::FF1, idx, s)
    dS = zeros(2)
    for (k, r) in enumerate(idx)
        x, a, t = P.x[r], P.a[r], s[k]
        dS[1] += t * (2 * (x - a) + t)
        dS[2] += t * (2 * (x + a) + t)
    end
    P.tidx = collect(idx)
    P.ts = Vector{Float64}(s)
    P.tS = P.S .+ dS
    return -exp.(-P.S) .* expm1.(-dS)          # e^{−S} − e^{−S'}
end
function accept!(P::FF1)
    P.x[P.tidx] .+= P.ts
    P.S = P.tS
    return nothing
end
# Hessian e^{−S}(2I − 4uuᵀ), ‖·‖ ≤ max(2, |4S − 2|e^{−S}) ≤ 2: Lipschitz, global.
holder(::FF1) = (beta=[1.0, 1.0], L=[2.0, 2.0], note="global (bounded Hessian)")

# ---------------------------------------------------------------------------
# Multi-source ℓ_p regression  f_j(x) = (1/p_j)‖A_j x − b_j‖_{p_j}^{p_j}
# The residuals A_j x − b_j are kept: only the rows touched by the columns of a block
# are read, so the cost of a block is Σ_j nnz(A_j[:, idx]) / Σ_j nnz(A_j) of a full pass.
# ---------------------------------------------------------------------------

"""
    LpReg(name, A, b, p)

Multi-source `ℓ_p` regression `f_j(x) = (1/p_j)‖A_j x − b_j‖_{p_j}^{p_j}`, `1 < p_j ≤ 2` (gradient
`(p_j − 1)`-Hölder continuous); families `lp_sparse`, `lp_dense`, `lp_blockdiag`. `A_j` dense or
sparse (stored sparse). The residuals are kept, so a partial gradient or a trial on a block reads
only the rows touched by its columns, and [`cost`](@ref) is the fraction of the nonzero entries of
the `A_j` in those columns.
"""
mutable struct LpReg <: SmoothPart
    name::String
    A::Vector{SparseMatrixCSC{Float64,Int}}
    b::Vector{Vector{Float64}}
    p::Vector{Float64}
    nnz_total::Int
    x::Vector{Float64}
    r::Vector{Vector{Float64}}
    blocks::Dict{Vector{Int},Vector{Tuple{SparseMatrixCSC{Float64,Int},Vector{Int}}}}
    tidx::Vector{Int}
    ts::Vector{Float64}
    trows::Vector{Vector{Int}}
    tr::Vector{Vector{Float64}}
end

function LpReg(name, A::AbstractVector, b::AbstractVector, p::AbstractVector)
    all(1 .< p .<= 2) || throw(ArgumentError("need 1 < p_j ≤ 2"))
    As = [SparseMatrixCSC{Float64,Int}(sparse(Aj)) for Aj in A]
    return LpReg(name, As, [Vector{Float64}(bj) for bj in b], Vector{Float64}(p), sum(nnz, As),
                 Float64[], Vector{Float64}[], Dict{Vector{Int},Vector{Tuple{SparseMatrixCSC{Float64,Int},Vector{Int}}}}(),
                 Int[], Float64[], Vector{Int}[], Vector{Float64}[])
end

nobj(P::LpReg) = length(P.A)
nvar(P::LpReg) = size(P.A[1], 2)
_lp_rho(t, p) = abs(t)^p / p
_lp_w(t, p) = sign(t) * abs(t)^(p - 1)

fvalues(P::LpReg, x) = [sum(t -> _lp_rho(t, P.p[j]), P.A[j] * x .- P.b[j]) for j in 1:nobj(P)]

function reset!(P::LpReg, x)
    P.x = Vector{Float64}(x)
    P.r = [P.A[j] * P.x .- P.b[j] for j in 1:nobj(P)]
    return [sum(t -> _lp_rho(t, P.p[j]), P.r[j]) for j in 1:nobj(P)]
end

const _COMPACT_CACHE_MAX = 64   # entries; bounds the memory of the cache of column subsets

function _compact(P::LpReg, idx)
    key = collect(idx)
    haskey(P.blocks, key) && return P.blocks[key]
    length(P.blocks) >= _COMPACT_CACHE_MAX && empty!(P.blocks)
    return get!(P.blocks, key) do
        [begin
             Aj = P.A[j][:, idx]
             rows = sort!(unique(rowvals(Aj)))
             (Aj[rows, :], rows)
         end for j in 1:nobj(P)]
    end
end

function cost(P::LpReg, idx)
    length(idx) == nvar(P) && return 1.0
    return sum(nnz(B) for (B, _) in _compact(P, idx)) / P.nnz_total
end

function jac(P::LpReg, idx)
    blk = _compact(P, idx)
    J = zeros(nobj(P), length(idx))
    for j in 1:nobj(P)
        B, rows = blk[j]
        J[j, :] .= B' * _lp_w.(view(P.r[j], rows), P.p[j])
    end
    return J
end

function trial!(P::LpReg, idx, s)
    blk = _compact(P, idx)
    m = nobj(P)
    Δ = zeros(m)
    P.trows = Vector{Vector{Int}}(undef, m)
    P.tr = Vector{Vector{Float64}}(undef, m)
    for j in 1:m
        B, rows = blk[j]
        rold = P.r[j][rows]
        rnew = rold .+ B * s
        Δ[j] = sum(t -> _lp_rho(t, P.p[j]), rnew) - sum(t -> _lp_rho(t, P.p[j]), rold)
        P.trows[j] = rows
        P.tr[j] = rnew
    end
    P.tidx = collect(idx)
    P.ts = Vector{Float64}(s)
    return Δ
end

function accept!(P::LpReg)
    P.x[P.tidx] .+= P.ts
    for j in 1:nobj(P)
        P.r[j][P.trows[j]] .= P.tr[j]
    end
    return nothing
end

# ∇f_j = A_jᵀ w(r), w(t) = sign(t)|t|^{p−1} is (p−1)-Hölder with constant 2^{2−p};
# ‖∇f_j(x) − ∇f_j(y)‖ ≤ ‖A_j‖ 2^{2−p} M_j^{(2−p)/2} ‖A_j‖^{p−1} ‖x − y‖^{p−1}
# (M_j rows); ‖A_j‖ bounded by √(‖A_j‖₁‖A_j‖_∞).
function holder(P::LpReg)
    L = Float64[]
    for j in 1:nobj(P)
        A = P.A[j]
        nA = sqrt(maximum(sum(abs.(A); dims=1)) * maximum(sum(abs.(A); dims=2)))
        pj = P.p[j]
        push!(L, nA^pj * 2^(2 - pj) * size(A, 1)^((2 - pj) / 2))
    end
    return (beta=P.p .- 1, L=L, note="global (ℓ_p, β = p − 1)")
end

# --- instance generators ----------------------------------------------------

"""
    synthetic_matrix(rows, n; density=0.05, seed=1) -> SparseMatrixCSC

Random sparse `rows × n` matrix with `N(0,1)` entries and no zero column (one extra entry per
column), as in the test problems of Calderón et al. (2026).
"""
function synthetic_matrix(rows::Int, n::Int; density::Real=0.05, seed::Int=1)
    rng = MersenneTwister(seed)
    A = sprandn(rng, rows, n, density)
    A += sparse(rand(rng, 1:rows, n), collect(1:n), randn(rng, n), rows, n)
    return A
end

"""
    scale_blocks(A, blocks, c) -> (A D, scales)

Columns of block `j` multiplied by `10^(c(j−1)/(q−1))`, `q = length(blocks)`.
"""
function scale_blocks(A, blocks::Vector{Vector{Int}}, c::Real)
    q = length(blocks)
    scales = ones(size(A, 2))
    for (j, bl) in enumerate(blocks)
        scales[bl] .= 10.0^(c * (j - 1) / max(q - 1, 1))
    end
    return A * Diagonal(scales), scales
end

# (rows, density, size of the groups of scaled columns) of the sparse ℓ_p instances, by n.
const SYNTHETIC = Dict(50 => (200, 0.1, 5), 1000 => (3000, 0.005, 50), 2000 => (6000, 0.002, 100),
                       5000 => (15000, 0.001, 100))

"""
    lp_sparse_problem(n; c=0, p=1.5, construction=:different, seed=1) -> (P, scales)

Family `lp_sparse`, generated as the sparse synthetic instances of Calderón et al. (2026):
`(rows, density, group size) = SYNTHETIC[n]`; `A_1 = synthetic_matrix(…; seed=1)` with its column
groups scaled by up to `10^c` ([`scale_blocks`](@ref)); `construction = :different` takes `A_2`
from seed 11 (same scales) and `b_j ~ N(0,1)` from seed 2; `:split` splits the rows of `A_1` in two.
`seed = s > 1` adds `1000(s − 1)` to the three seeds (other instances of the same family).
"""
function lp_sparse_problem(n::Int; c::Real=0.0, p::Real=1.5, construction::Symbol=:different, seed::Int=1)
    rows, density, tb = SYNTHETIC[n]
    off = 1000 * (seed - 1)
    blocks = [collect(i:min(i + tb - 1, n)) for i in 1:tb:n]
    A1, scales = scale_blocks(synthetic_matrix(rows, n; density=density, seed=1 + off), blocks, c)
    if construction === :different
        A2, _ = scale_blocks(synthetic_matrix(rows, n; density=density, seed=11 + off), blocks, c)
        rng = MersenneTwister(2 + off)
        P = LpReg("lp-sparse(n=$n,c=$c,p=$p)", [A1, A2], [randn(rng, rows) for _ in 1:2], [p, p])
    elseif construction === :split
        rng = MersenneTwister(2 + off)
        perm = randperm(rng, rows)
        cuts = round.(Int, range(0, rows, length=3))
        As = [A1[perm[cuts[i]+1:cuts[i+1]], :] for i in 1:2]
        P = LpReg("lp-sparse-split(n=$n,c=$c,p=$p)", As, [randn(rng, size(Ai, 1)) for Ai in As], [p, p])
    else
        throw(ArgumentError("unknown construction $construction"))
    end
    return P, scales
end

"""
    lp_dense_problem(n; p=1.5, m=2, seed=1, param=1.0) -> P

Family `lp_dense`: `A_j` `2n × n` with `N(0, 1/(2n))` entries, `b_j ~ N(0,1)` (stream
`MersenneTwister(seed)`); `param > 1` multiplies the columns by scales growing geometrically from 1
to `param` over 10 groups of columns.
"""
function lp_dense_problem(n::Int; p::Real=1.5, m::Int=2, seed::Int=1, param::Real=1.0)
    rows = 2n
    rng = MersenneTwister(seed)
    As = [randn(rng, rows, n) ./ sqrt(rows) for _ in 1:m]
    bs = [randn(rng, rows) for _ in 1:m]
    if param != 1
        scales = zeros(n)
        for (g, idx) in enumerate(even_partition(n, 10))
            scales[idx] .= param^((g - 1) / 9)
        end
        As = [A .* scales' for A in As]
    end
    return LpReg("lp-dense(n=$n,p=$p,param=$param)", As, bs, fill(Float64(p), m))
end

"""
    lp_blockdiag_problem(n, q; spread=3, coupling=1e-3, p=1.5, m=2, seed=1) -> (P, scales)

Family `lp_blockdiag`: `A_j = (B_j + C_j) D`, `B_j` block diagonal with `q`
dense blocks `2n_i × n_i` (`N(0, 1/2n_i)` entries; block `i` owns its own rows), `C_j`
sparse coupling with density `coupling` (`N(0, 1/2n)` entries over all rows), `D` the
column scales `10^{(spread/2)(i−1)/(q−1)}` on block `i`, so the block Lipschitz constants
`L_i ∝ 10^{spread (i−1)/(q−1)}` spread over `spread` orders of magnitude. Partial gradients
and block trials touch only the rows of the block (plus the coupling entries).
"""
function lp_blockdiag_problem(n::Int, q::Int; spread::Real=3.0, coupling::Real=1e-3, p::Real=1.5,
                              m::Int=2, seed::Int=1)
    rng = MersenneTwister(seed)
    blocks = even_partition(n, q)
    rows = 2n
    scales = ones(n)
    for (i, bl) in enumerate(blocks)
        scales[bl] .= 10.0^((spread / 2) * (i - 1) / max(q - 1, 1))
    end
    As = SparseMatrixCSC{Float64,Int}[]
    bs = Vector{Float64}[]
    for _ in 1:m
        I = Int[]; J = Int[]; V = Float64[]
        r0 = 0
        for bl in blocks
            ri = 2 * length(bl)
            for c in bl, r in 1:ri
                push!(I, r0 + r); push!(J, c); push!(V, randn(rng) / sqrt(ri))
            end
            r0 += ri
        end
        B = sparse(I, J, V, rows, n)
        C = sprandn(rng, rows, n, coupling) ./ sqrt(rows)
        push!(As, (B + C) * Diagonal(scales))
        push!(bs, randn(rng, rows))
    end
    name = "lp-blockdiag(n=$n,q=$q,spread=$spread,coupling=$coupling,p=$p)"
    return LpReg(name, As, bs, fill(Float64(p), m)), scales
end

"""
    even_partition(n, q) -> Vector{Vector{Int}}

Contiguous partition of `1:n` into `q` blocks of sizes `⌈n/q⌉` or `⌊n/q⌋` (larger blocks first).
"""
function even_partition(n::Integer, q::Integer)
    1 <= q <= n || throw(ArgumentError("need 1 <= q <= n"))
    base, extra = divrem(n, q)
    blocks = Vector{Vector{Int}}(undef, q)
    start = 1
    for i in 1:q
        len = base + (i <= extra ? 1 : 0)
        blocks[i] = collect(start:(start + len - 1))
        start += len
    end
    return blocks
end
