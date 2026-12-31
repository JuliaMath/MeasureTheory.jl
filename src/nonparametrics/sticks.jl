# Stick-breaking sequences, processes, discrete choice, and marginalized predictives

export StickCCDF, StickSequence, StickBreaking, StickBreakingSuffStat, stickstat
export StickBreakingDiscrete, StickBreakingDiscreteSuffStat
export StickBreakingPredictive, StickBreakingPredictiveSuffStat, StickBreakingIIDPredictive

###############################################################################
# StickCCDF and StickSequence

"""
    StickCCDF{T<:AbstractFloat} <: AbstractInfiniteVector{T}

Lazy remaining-mass sequence `R = (R₁, R₂, ...)` with `R₁ = 1` and
`R_{k+1} = R_k * B_k`, where `B_k ~ Beta(α + k*d, 1 - d)`.

For a discount `d` that isn't small, the remaining mass goes to zero very slowly, like
`k^(-(1 - d) / d)`. So a function that needs all sticks up to a small remaining mass can
need more of them than there's memory for. Then it's an error.
"""
mutable struct StickCCDF{T<:AbstractFloat} <: AbstractInfiniteVector{T}
    const rng::Random.Xoshiro
    α::T
    d::T
    const prefix::Vector{T}

    function StickCCDF(
        rng::AbstractRNG,
        α::Real,
        d::Real,
        prefix::Vector{T},
    ) where {T<:AbstractFloat}
        return new{T}(sample_xoshiro(rng), T(α), T(d), prefix)
    end
end

function StickCCDF(rng::AbstractRNG, α::Real, prefix::Vector{T}) where {T<:AbstractFloat}
    return StickCCDF(rng, α, zero(T), prefix)
end

function StickCCDF(rng::AbstractRNG, α::Real, d::Real = 0.0)
    a, disc = promote(float(α), float(d))
    T = typeof(a)
    return StickCCDF(rng, a, disc, T[one(T)])
end

StickCCDF(α::Real, d::Real = 0.0) = StickCCDF(Random.default_rng(), α, d)

prefix(ccdf::StickCCDF) = ccdf.prefix

const MAX_STICKS = 2^27

@noinline _throw_too_many_sticks(ccdf) = throw(
    ArgumentError(
        "This needs more than $MAX_STICKS sticks, because the remaining mass is still $(last(ccdf.prefix)). " *
        "It decreases slowly for a large concentration (here $(ccdf.α)) or discount (here $(ccdf.d)).",
    ),
)

function extend!(ccdf::StickCCDF{T}) where {T}
    pref = ccdf.prefix
    k = length(pref)
    k ≤ MAX_STICKS || _throw_too_many_sticks(ccdf)
    p = if iszero(ccdf.d)
        rand(ccdf.rng, T, Beta(α = ccdf.α))
    else
        rand(ccdf.rng, T, Beta(ccdf.α + k * ccdf.d, one(T) - ccdf.d))
    end
    push!(pref, last(pref) * p)
    return ccdf
end

# Mass left after the first `k ≥ 0` sticks
@inline function _remaining_mass(ccdf::StickCCDF, k::Real)
    pref = ccdf.prefix
    k < length(pref) || return _realize_remaining_mass(ccdf, k)
    return @inbounds pref[unsafe_trunc(Int, k) + 1]
end

# Once the mass underflows to zero it stays there, so no more sticks are realized
@noinline function _realize_remaining_mass(ccdf::StickCCDF{T}, k::Real) where {T}
    pref = ccdf.prefix
    while length(pref) ≤ k && last(pref) > zero(T)
        extend!(ccdf)
    end
    return k < length(pref) ? @inbounds(pref[unsafe_trunc(Int, k) + 1]) : zero(T)
end

"""
    StickSequence{T<:AbstractFloat} <: AbstractInfiniteVector{T}

Lazy infinite simplex sequence of stick weights `W_k = R_k - R_{k+1}` backed by
a [`StickCCDF`](@ref).
"""
struct StickSequence{T<:AbstractFloat} <: AbstractInfiniteVector{T}
    ccdf::StickCCDF{T}
end

function StickSequence(rng::AbstractRNG, α::Real, d::Real = 0.0)
    return StickSequence(StickCCDF(rng, α, d))
end

StickSequence(α::Real, d::Real = 0.0) = StickSequence(Random.default_rng(), α, d)

function extend!(seq::StickSequence)
    extend!(seq.ccdf)
    return seq
end

function ensure_samples!(seq::StickSequence, n::Int)
    ensure_samples!(seq.ccdf, n + 1)
    return seq
end

function Base.getindex(seq::StickSequence, n::Int)
    n ≥ 1 || throw(BoundsError(seq, n))
    ensure_samples!(seq.ccdf, n + 1)
    pref = seq.ccdf.prefix
    return @inbounds pref[n] - pref[n + 1]
end

function Base.getindex(seq::StickSequence{T}, r::AbstractUnitRange{<:Integer}) where {T}
    isempty(r) && return T[]
    first(r) ≥ 1 || throw(BoundsError(seq, r))
    n = Int(last(r))
    ensure_samples!(seq, n)
    pref = seq.ccdf.prefix
    out = Vector{T}(undef, length(r))
    @inbounds for (i, j) in enumerate(r)
        idx = Int(j)
        out[i] = pref[idx] - pref[idx + 1]
    end
    return out
end

function Base.empty!(seq::StickSequence)
    resize!(seq.ccdf.prefix, 1)
    return seq
end

###############################################################################
# StickBreaking measure (GEM(α, d) + posterior Beta prefix)

"""
    StickBreaking{T<:Real} <: AbstractMeasure

Stick-breaking distribution `GEM(α, d)` over infinite probability weight
sequences `w = (w₁, w₂, ...)`.

- `StickBreaking(α)` constructs the standard Dirichlet process stick-breaking
  distribution (`d = 0`).
- `StickBreaking(α, d)` constructs the two-parameter Pitman-Yor / GEM
  stick-breaking distribution (`0 ≤ d < 1`, `α > -d`).
- `rand(rng, sb)` returns a lazy [`StickSequence`](@ref).
- `logdensityof(sb, w_prefix)` evaluates the exact Lebesgue cylinder-set
  log-density of any finite prefix `w_prefix = [w₁, ..., w_K]` with `w_k > 0`
  and `∑ w_k < 1`.
"""
struct StickBreaking{T<:Real} <: AbstractMeasure
    α::T
    d::T
    dα_dβ::Vector{Tuple{T,T}}

    function StickBreaking{T}(α::T, d::T, dα_dβ::Vector{Tuple{T,T}}) where {T<:Real}
        zero(T) ≤ d < one(T) ||
            throw(DomainError(d, "StickBreaking discount d must satisfy 0 ≤ d < 1"))
        (iszero(d) ? α > zero(T) : α > -d) ||
            throw(DomainError(α, "StickBreaking concentration α must satisfy α > -d (and α > 0 when d == 0)"))
        return new{T}(α, d, dα_dβ)
    end
end

function StickBreaking(α::Real, d::Real, dα_dβ::AbstractVector{<:Tuple{Real,Real}})
    T = float(promote_type(typeof(α), typeof(d)))
    pairs = Tuple{T,T}[(T(a), T(b)) for (a, b) in dα_dβ]
    return StickBreaking{T}(T(α), T(d), pairs)
end

function StickBreaking(α::Real, dα_dβ::AbstractVector{<:Tuple{Real,Real}})
    return StickBreaking(α, zero(typeof(α)), dα_dβ)
end

function StickBreaking(α::Real, d::Real = 0)
    T = float(promote_type(typeof(α), typeof(d)))
    return StickBreaking{T}(T(α), T(d), Tuple{T,T}[])
end

StickBreaking(; α = 1.0, d = 0.0) = StickBreaking(α, d)
StickBreaking(nt::NamedTuple{(:α,)}) = StickBreaking(nt.α)
StickBreaking(nt::NamedTuple{(:α, :d)}) = StickBreaking(nt.α, nt.d)

function Pretty.tile(sb::StickBreaking)
    result = Pretty.literal("StickBreaking")
    if isempty(sb.dα_dβ) && iszero(sb.d)
        return result * Pretty.literal("(") * Pretty.tile(sb.α) * Pretty.literal(")")
    elseif isempty(sb.dα_dβ)
        return result * Pretty.list_layout([Pretty.tile(sb.α), Pretty.tile(sb.d)])
    else
        return result *
               Pretty.list_layout([Pretty.tile(sb.α), Pretty.tile(sb.d), Pretty.tile(sb.dα_dβ)])
    end
end

MeasureBase.paramsof(sb::StickBreaking) = (α = sb.α, d = sb.d)
MeasureBase.massof(::StickBreaking) = static(1.0)
MeasureBase.basemeasure(::StickBreaking) = IID(LebesgueBase())

function MeasureBase.testvalue(::Type{T}, ::StickBreaking) where {T}
    FT = _float_type(T)
    return FT[FT(0.25), FT(0.25)]
end

# Neumaier compensated sum `s + c` for accurate `1 - sum(x)` remaining stick mass
@inline function _compensated_stick_sum(x::AbstractVector{<:Real})
    T = float(eltype(x))
    s = zero(T)
    c = zero(T)
    for xj_raw in x
        (isfinite(xj_raw) && xj_raw > zero(xj_raw)) || return (false, one(T), zero(T))
        xj = T(xj_raw)
        t = s + xj
        c += abs(s) ≥ abs(xj) ? ((s - t) + xj) : ((xj - t) + s)
        s = t
    end
    return (true, s, c)
end

function MeasureBase.insupportof(::StickBreaking, x::AbstractVector{<:Real})
    isempty(x) && return true
    ok, s, c = _compensated_stick_sum(x)
    return ok && (one(s) - s) > c
end
MeasureBase.insupportof(::StickBreaking, ::Any) = false
is_variate(::StickBreaking, x) = _is_real_vector(x)
describe_variate(::StickBreaking) = "a vector of numbers"

@inline _is_real_vector(x) = x isa AbstractVector && all(xj -> xj isa Real, x)

function MeasureBase.logdensity_def(
    sb::StickBreaking{T1},
    x::AbstractVector{T2},
) where {T1<:Real,T2<:Real}
    T = float(promote_type(T1, T2))
    isempty(x) && return zero(T)
    α = T(sb.α)
    d = T(sb.d)
    ℓ = zero(T)
    rem = one(T)
    m = length(sb.dα_dβ)
    n = length(x)
    @inbounds for k in 1:n
        xk = T(x[k])
        next_rem = rem - xk
        safe_rem = _pos(rem)
        bk = _unit(next_rem / safe_rem)
        if k ≤ m
            dα, dβ = sb.dα_dβ[k]
            αk = α + k * d + T(dα)
            βk = one(T) - d + T(dβ)
            ℓ += logdensityof(Beta(αk, βk), bk) - log(safe_rem)
        elseif iszero(d)
            ℓ += log(α) + _xlogy(α - one(T), bk) - log(safe_rem)
        else
            αk = α + k * d
            βk = one(T) - d
            ℓ += logdensityof(Beta(αk, βk), bk) - log(safe_rem)
        end
        rem = next_rem
    end
    return ℓ
end

"""
    rand!(rng, seq::StickSequence, sb::StickBreaking)

Replace `seq` by a new draw from `sb`, reusing its memory.
"""
function Random.rand!(rng::AbstractRNG, seq::StickSequence{T}, sb::StickBreaking) where {T<:AbstractFloat}
    ccdf = seq.ccdf
    ccdf.α, ccdf.d = sb.α, sb.d
    copy!(ccdf.rng, sample_xoshiro(rng))
    return _draw_conditioned!(empty!(seq), sb)
end

# Draw the sticks that data tell us something about. The others are made when they're needed.
function _draw_conditioned!(seq::StickSequence{T}, sb::StickBreaking) where {T}
    ccdf = seq.ccdf
    for (k, (dα, dβ)) in enumerate(sb.dα_dβ)
        b = rand(ccdf.rng, T, Beta(ccdf.α + k * ccdf.d + T(dα), one(T) - ccdf.d + T(dβ)))
        push!(ccdf.prefix, last(ccdf.prefix) * b)
    end
    return seq
end

function MeasureBase.rand_impl(ctx::GenContext, sb::StickBreaking)
    T, rng = get_precision(ctx), get_rng(ctx)
    return _draw_conditioned!(StickSequence(rng, T(sb.α), T(sb.d)), sb)
end

###############################################################################
# StickBreakingSuffStat (for α inference when d == 0)

"""
    StickBreakingSuffStat{T<:Real} <: AbstractSuffStat

Sufficient statistic `(n, num_breaks, ∑logq)` for a realized [`StickBreaking`](@ref)
prefix (when `d == 0`), conjugate with every form of [`Gamma`](@ref) as a prior on the
concentration `α` via `gamma_prior | stat`.
"""
struct StickBreakingSuffStat{T<:Real} <: AbstractSuffStat
    n::Int
    num_breaks::Int
    ∑logq::T
end

StickBreakingSuffStat{T}() where {T<:Real} = StickBreakingSuffStat{T}(0, 0, zero(T))
StickBreakingSuffStat() = StickBreakingSuffStat{Float64}()

n_obs(s::StickBreakingSuffStat) = s.n

function Base.merge(s1::StickBreakingSuffStat{S1}, s2::StickBreakingSuffStat{S2}) where {S1,S2}
    T = float(promote_type(S1, S2))
    return StickBreakingSuffStat{T}(
        s1.n + s2.n,
        s1.num_breaks + s2.num_breaks,
        T(s1.∑logq) + T(s2.∑logq),
    )
end

function _last_nonzero(A::AbstractVector)
    for i in reverse(eachindex(A))
        ai = @inbounds A[i]
        !iszero(ai) && return (i, ai)
    end
    return (1, one(eltype(A)))
end

"""
    stickstat(ccdf::StickCCDF) -> StickBreakingSuffStat
    stickstat(weights::AbstractVector{<:Real}) -> StickBreakingSuffStat

Extract the [`StickBreakingSuffStat`](@ref) `(1, K, log R_{K+1})` summarizing the
realized breaks of a stick-breaking sequence or finite weight prefix.
"""
function stickstat(ccdf::StickCCDF{T}) where {T}
    idx, prod_q = _last_nonzero(ccdf.prefix)
    return StickBreakingSuffStat{T}(1, idx - 1, log(prod_q))
end

function stickstat(weights::AbstractVector{<:Real})
    T = float(eltype(weights))
    isempty(weights) && return StickBreakingSuffStat{T}(1, 0, zero(T))
    ok, s, c = _compensated_stick_sum(weights)
    leftover = ok ? ((one(T) - s) - c) : -sum(T, weights; init = -one(T))
    if leftover > zero(T)
        return StickBreakingSuffStat{T}(1, length(weights), log(leftover))
    end
    idx, last_w = _last_nonzero(weights)
    idx ≤ 1 && return StickBreakingSuffStat{T}(1, 0, zero(T))
    return StickBreakingSuffStat{T}(1, idx - 1, log(T(last_w)))
end

function suffstat(sb::StickBreaking, ccdf::StickCCDF)
    iszero(sb.d) || throw(ArgumentError("StickBreakingSuffStat requires d == 0"))
    return stickstat(ccdf)
end

function suffstat(sb::StickBreaking, seq::StickSequence)
    return suffstat(sb, seq.ccdf)
end

function suffstat(sb::StickBreaking, weights::AbstractVector{<:Real})
    iszero(sb.d) || throw(ArgumentError("StickBreakingSuffStat requires d == 0"))
    return stickstat(weights)
end

@inline gamma_exponents(s::StickBreakingSuffStat) = (s.num_breaks, -s.∑logq)
MeasureBase.condition(prior::Gamma, s::StickBreakingSuffStat) = _gamma_posterior(prior, gamma_exponents(s))

###############################################################################
# StickBreakingDiscrete (StickChoice) & Categorical dispatch

@parameterized StickBreakingDiscrete(sticks) <: ScalarFamily

@doc """
    StickBreakingDiscrete(sticks::StickSequence)

Discrete probability distribution on positive integers `{1, 2, ...}` with
probabilities given by a [`StickSequence`](@ref). Also constructed by
`Categorical(sticks::StickSequence)`.

Sampling uses a single uniform draw followed by `O(log K)` binary search on the
monotone `StickCCDF` prefix (extending lazily only when needed).
""" StickBreakingDiscrete

@kwstruct StickBreakingDiscrete(sticks)

Categorical(sticks::StickSequence) = StickBreakingDiscrete(sticks)

@parameterized StickBreakingPredictive(sb) <: ScalarFamily

@doc """
    StickBreakingPredictive(sb::StickBreaking)

Posterior predictive distribution over `{1, 2, ...}` obtained by marginalizing
out the sticks `S ~ sb`:

    StickBreaking(α) ▷ StickBreakingDiscrete
    StickBreaking(α) ▷ Categorical

Implements `P(X = k) = (β_k / (α_k + β_k)) * ∏_{i < k} (α_i / (α_i + β_i))`,
where `B_k ~ Beta(α_k, β_k)` is the `k`-th remaining-stick survival fraction
`R_{k+1} / R_k` with `α_k = α + k*d + Δα_k` and `β_k = 1 - d + Δβ_k`.
""" StickBreakingPredictive

@kwstruct StickBreakingPredictive(sb)

const StickMeasure = Union{StickBreakingDiscrete,StickBreakingPredictive}

MeasureBase.massof(::StickMeasure) = static(1.0)
MeasureBase.basemeasure(::StickMeasure) = CountingBase()
MeasureBase.testvalue(::Type{T}, ::StickMeasure) where {T} = 1
@inline MeasureBase.insupportof(::StickMeasure, x) = _is_int(x) && x ≥ 1

support_ends(::StickMeasure) = (1, Inf)
cdfrule(::StickMeasure) = IntegerTails()

@inline function MeasureBase.logdensity_def(d::StickBreakingDiscrete, x)
    insupportof(d, x) || return _numtype(d)(-Inf)
    ccdf = d.sticks.ccdf
    after = _remaining_mass(ccdf, x)
    return log(_remaining_mass(ccdf, x - 1) - after)
end

@inline function tails(d::StickBreakingDiscrete, k)
    S = _remaining_mass(d.sticks.ccdf, k)
    return (one(S) - S, S)
end

# The search starts from the last stick that's known, so that it makes few new ones
quantile_guess(d::StickBreakingDiscrete, l) = length(d.sticks.ccdf.prefix) - 1

###############################################################################
# StickBreakingDiscreteSuffStat & posterior conditioning

"""
    StickBreakingDiscreteSuffStat <: AbstractSuffStat

Sufficient statistic wrapping a [`CountVector`](@ref) of observed stick indices
from `iid(StickBreakingDiscrete(sticks))` (observations sharing a *single*
latent stick sequence `sticks`). Supports conjugate stick-sequence posterior
updates `StickBreaking(α, d) | stat` and joint marginalized evaluation under
[`StickBreakingIIDPredictive`](@ref).

For independent draws from the marginalized zero-discount predictive
`iid(StickBreaking(α) ▷ StickBreakingDiscrete)` (where each draw marginalizes
over a *fresh* stick sequence and [`BetaPrime`](@ref) is conjugate for `α`), see
[`StickBreakingPredictiveSuffStat`](@ref).
"""
struct StickBreakingDiscreteSuffStat <: AbstractSuffStat
    counts::CountVector
end

StickBreakingDiscreteSuffStat(v::AbstractVector{<:Integer}) =
    StickBreakingDiscreteSuffStat(getcounts(v))

n_obs(s::StickBreakingDiscreteSuffStat) = sum(s.counts)

@inline check_suffstat(::IID{<:StickBreakingDiscrete}) = HasSuffStat()
is_compatible_suffstat(::StickBreakingDiscrete, s::StickBreakingDiscreteSuffStat) =
    isconsistent(s.counts)
is_compatible_suffstat(::CountingBase, ::StickBreakingDiscreteSuffStat) = true

iid_suffstat(::StickBreakingDiscrete) = StickBreakingDiscreteSuffStat(CountVector())

function iid_suffstat(::StickBreakingDiscrete, x::AbstractVector{<:Real})
    return StickBreakingDiscreteSuffStat(getcounts(_as_integers(x)))
end

function MeasureBase.logdensity_def(d::IID{<:StickBreakingDiscrete}, stat::StickBreakingDiscreteSuffStat)
    ℓ = zero(_numtype(d.parent))
    for (j, cj) in enumerate(stat.counts.prefix)
        iszero(cj) || (ℓ += cj * logdensity_def(d.parent, j))
    end
    return ℓ
end

function _update_stick_counts!(dα_dβ::Vector{Tuple{T,T}}, counts::Vector{Int}) where {T}
    rem = sum(counts; init = 0)
    m_old = length(dα_dβ)
    m_cnt = length(counts)
    m_common = min(m_old, m_cnt)
    @inbounds for j in 1:m_common
        cj = counts[j]
        rem -= cj
        dα, dβ = dα_dβ[j]
        dα_dβ[j] = (dα + T(rem), dβ + T(cj))
    end
    if m_old < m_cnt
        resize!(dα_dβ, m_cnt)
        @inbounds for j in (m_old + 1):m_cnt
            cj = counts[j]
            rem -= cj
            dα_dβ[j] = (T(rem), T(cj))
        end
    end
    return dα_dβ
end

function MeasureBase.condition(sb::StickBreaking{T}, counts::CountVector) where {T}
    dα_dβ = copy(sb.dα_dβ)
    _update_stick_counts!(dα_dβ, counts.prefix)
    return StickBreaking{T}(sb.α, sb.d, dα_dβ)
end

function MeasureBase.condition(sb::StickBreaking, stat::StickBreakingDiscreteSuffStat)
    return MeasureBase.condition(sb, stat.counts)
end

function MeasureBase.condition(::BetaPrime, ::StickBreakingDiscreteSuffStat)
    throw(
        ArgumentError(
            "BetaPrime is not conjugate to StickBreakingDiscreteSuffStat, which summarizes " *
            "draws sharing a single stick sequence (`StickBreaking(α) ▷ (iid ∘ StickBreakingDiscrete)`). " *
            "For independent draws from the marginalized geometric predictive " *
            "`iid(StickBreaking(α) ▷ StickBreakingDiscrete)` (fresh sticks per draw), " *
            "summarize with `suffstat(iid(StickBreaking(α) ▷ StickBreakingDiscrete), xs)` " *
            "(`StickBreakingPredictiveSuffStat`).",
        ),
    )
end

###############################################################################
# Marginalized Stick-Breaking Predictives (mbind / ▷)

@inline MeasureBase.mbind(::Type{StickBreakingDiscrete}, sb::StickBreaking) = StickBreakingPredictive(sb)
@inline MeasureBase.mbind(::Type{Categorical}, sb::StickBreaking) = StickBreakingPredictive(sb)

@inline _param_numtype(::StickBreaking{T}) where {T} = T

@inline function _stick_beta_params(sb::StickBreaking{T}, k::Real) where {T}
    αk = sb.α + k * sb.d
    βk = one(T) - sb.d
    if k ≤ length(sb.dα_dβ)
        dα, dβ = @inbounds sb.dα_dβ[Int(k)]
        αk += dα
        βk += dβ
    end
    return αk, βk
end

# Log-probability of passing sticks `(m + 1):(m + n)`, all beyond the pseudo-counts, for `d > 0`:
# `prod((a + i) / (b + i) for i in 0:(n - 1)) == B(a + n, b - a) / B(a, b - a)` where `b - a = (1 - d) / d`
function _stick_log_tail_pass(::Type{F}, sb::StickBreaking, m::Int, n::Real) where {F}
    d = F(sb.d)
    α1 = F(sb.α) + (m + 1) * d
    β = one(F) - d
    if n ≤ 64
        ℓ = zero(F)
        for i in 0:(Int(n) - 1)
            αi = α1 + i * d
            ℓ += log(αi / (αi + β))
        end
        return ℓ
    end
    a, b = α1 / d, (α1 + β) / d
    if n < a && a > 1e4
        # `logbeta` would lose `O(1 / d)` to cancellation: take the difference of Stirling series instead
        s(x) = (x + n - F(0.5)) * log1p(n / x) - n / (12 * x * (x + n))
        return n * log(α1 / (α1 + β)) + (s(a) - s(b))
    end
    return logbeta(a + n, β / d) - logbeta(a, β / d)
end

# `log(α / (α + 1))`, without cancellation for a large `α`, or overflow for a tiny one
@inline _stick_log_pass(α) = α > one(α) ? -log1p(inv(α)) : (log(α) - log1p(α))

"The log of the probability of being above `k`, which means passing the first `k` sticks"
function _log_passed(d::StickBreakingPredictive, k)
    F, sb = _numtype(d), d.sb
    m = length(sb.dα_dβ)
    ℓ = zero(F)
    # Pass the sticks with pseudo-counts one by one, and the rest of the tail in O(1)
    for i in 1:_to_int(min(k, m))
        αi, βi = _stick_beta_params(sb, i)
        ℓ += _stick_log_pass(F(αi) / F(βi))
    end
    k > m || return ℓ
    return ℓ + (iszero(sb.d) ? F(k - m) * _stick_log_pass(F(sb.α)) : _stick_log_tail_pass(F, sb, m, F(k - m)))
end

@inline function MeasureBase.logdensity_def(d::StickBreakingPredictive, x)
    F = _numtype(d)
    insupportof(d, x) || return F(-Inf)
    αk, βk = _stick_beta_params(d.sb, x)
    return _log_passed(d, x - 1) - F(log1p(αk / βk))
end

@inline function logtails(d::StickBreakingPredictive, k)
    lS = _log_passed(d, k)
    return (log1mexp(lS), lS)
end
@inline function tails(d::StickBreakingPredictive, k)
    lS = _log_passed(d, k)
    return (-expm1(lS), exp(lS))
end

function quantile_guess(d::StickBreakingPredictive, l)
    sb = d.sb
    m = length(sb.dα_dβ)
    # The log of the probability of passing the sticks after the first `m`
    log_above = level_logupper(l)
    ℓ = min(log_above - _log_passed(d, m), zero(log_above))
    iszero(sb.d) && return m + ℓ / _stick_log_pass(sb.α)
    # It's about `-(1 - d) / d * log(1 + n / a)`
    a = sb.α / sb.d + m + 1
    return m + a * expm1(-ℓ * sb.d / (1 - sb.d))
end

function MeasureBase.rand_impl(ctx::GenContext, d::StickBreakingPredictive)
    rng, F, sb = get_rng(ctx), _numtype(d), d.sb
    m = length(sb.dα_dβ)
    for i in 1:m
        αi, βi = _stick_beta_params(sb, i)
        rand(rng, F) * F(αi + βi) < F(βi) && return i
    end
    # The remaining tail is Geometric on {m + 1, m + 2, ...}, with pass probability α / (α + 1) if d == 0.
    # Otherwise it is a mixture: passing n sticks has probability E[Wⁿ], for W ~ Beta(α / d + m + 1, (1 - d) / d).
    # Sampling W takes O(1), where stepping through sticks has an infinite expected number of steps for d ≥ 1/2.
    log_pass = if iszero(sb.d)
        _stick_log_pass(F(sb.α))
    else
        log1p(-_rand_beta(rng, F, F((1 - sb.d) / sb.d), F(sb.α / sb.d + m + 1)))
    end
    return m + 1 + min(_to_int(-randexp(rng, F) / log_pass), typemax(Int) - (m + 1))
end

@inline _is_unconditioned_gem(sb::StickBreaking) =
    iszero(sb.d) && isempty(sb.dα_dβ)

"""
    StickBreakingPredictiveSuffStat <: AbstractSuffStat

Minimal sufficient statistic `(n, n_passes)` for independent draws from an
unconditioned zero-discount marginalized stick-breaking predictive
`iid(StickBreaking(α) ▷ StickBreakingDiscrete)` (fresh sticks per draw, yielding
the geometric law `P(X = k | α) = α^(k - 1) / (α + 1)^k` on `{1, 2, ...}`).

Supports `insert`, `delete`, `merge`, `O(1)` `logdensityof`, and exact conjugate
concentration updates `BetaPrime(a, b) | stat == BetaPrime(a + stat.n_passes, b + stat.n)`.
"""
struct StickBreakingPredictiveSuffStat <: AbstractSuffStat
    n::Int
    n_passes::Int

    function StickBreakingPredictiveSuffStat(n::Int = 0, n_passes::Int = 0)
        (n ≥ 0 && n_passes ≥ 0 && (n > 0 || n_passes == 0)) || throw(
            ArgumentError(
                "Invalid StickBreakingPredictiveSuffStat(n = $n, n_passes = $n_passes)",
            ),
        )
        return new(n, n_passes)
    end
end

function StickBreakingPredictiveSuffStat(xs::AbstractVector{<:Integer})
    n = length(xs)
    n_passes = 0
    @inbounds for x in xs
        xi = Int(x)
        xi ≥ 1 || throw(ArgumentError("Stick indices must be ≥ 1, got $xi"))
        n_passes += xi - 1
    end
    return StickBreakingPredictiveSuffStat(n, n_passes)
end

Base.isempty(s::StickBreakingPredictiveSuffStat) = iszero(s.n)
n_obs(s::StickBreakingPredictiveSuffStat) = s.n

function insert(s::StickBreakingPredictiveSuffStat, x::Integer)
    xi = Int(x)
    xi ≥ 1 || throw(ArgumentError("Stick index must be ≥ 1, got $xi"))
    return StickBreakingPredictiveSuffStat(s.n + 1, s.n_passes + (xi - 1))
end

function delete(s::StickBreakingPredictiveSuffStat, x::Integer)
    xi = Int(x)
    xi ≥ 1 || throw(ArgumentError("Stick index must be ≥ 1, got $xi"))
    s.n ≥ 1 || throw(ArgumentError("Cannot delete from empty StickBreakingPredictiveSuffStat"))
    rem_n = s.n - 1
    rem_passes = s.n_passes - (xi - 1)
    (rem_passes ≥ 0 && (rem_n > 0 || rem_passes == 0)) || throw(
        ArgumentError(
            "Observation $xi is inconsistent with StickBreakingPredictiveSuffStat(n = $(s.n), n_passes = $(s.n_passes))",
        ),
    )
    return StickBreakingPredictiveSuffStat(rem_n, rem_passes)
end

Base.merge(a::StickBreakingPredictiveSuffStat, b::StickBreakingPredictiveSuffStat) =
    StickBreakingPredictiveSuffStat(a.n + b.n, a.n_passes + b.n_passes)

@inline function check_suffstat(d::IID{<:StickBreakingPredictive})
    return _is_unconditioned_gem(d.parent.sb) ? HasSuffStat() : NoSuffStat()
end

is_compatible_suffstat(
    p::StickBreakingPredictive,
    s::StickBreakingPredictiveSuffStat,
) = _is_unconditioned_gem(p.sb) && s.n ≥ 0 && s.n_passes ≥ 0 && (s.n > 0 || s.n_passes == 0)
is_compatible_suffstat(::CountingBase, ::StickBreakingPredictiveSuffStat) = true

function iid_suffstat(p::StickBreakingPredictive, xs::AbstractVector{<:Real} = Int[])
    _check_unconditioned(p)
    return StickBreakingPredictiveSuffStat(_as_integers(xs))
end

_check_unconditioned(p) = _is_unconditioned_gem(p.sb) || throw(
    ArgumentError(
        "StickBreakingPredictiveSuffStat requires an unconditioned zero-discount StickBreaking(α) prior",
    ),
)

function MeasureBase.logdensity_def(d::IID{<:StickBreakingPredictive}, s::StickBreakingPredictiveSuffStat)
    _check_unconditioned(d.parent)
    α = _to_numtype(d.parent, d.parent.sb.α)
    iszero(s.n) && return zero(α)
    return s.n_passes * _stick_log_pass(α) - s.n * log1p(α)
end

function MeasureBase.condition(
    d::BetaPrime,
    stat::StickBreakingPredictiveSuffStat,
)
    α, β = _betaprime_ab(d)
    return BetaPrime(α + stat.n_passes, β + stat.n)
end

"""
    log_beta_ratio(x, a::Int, y, b::Int)

Compute `log(B(x + a, y + b) / B(x, y))`, a ratio of rising factorials.
"""
log_beta_ratio(x::Real, a::Int, y::Real, b::Int) =
    _log_rising(x, log(x), a) + _log_rising(y, log(y), b) - _log_rising(x + y, log(x + y), a + b)

"""
    StickBreakingIIDPredictive{T<:Real} <: AbstractMeasure

Joint marginalized distribution over finite sequences of stick choices obtained
by integrating `S ~ StickBreaking` out of `iid(StickBreakingDiscrete(S))`:

    StickBreaking(α) ▷ (iid ∘ StickBreakingDiscrete)
    StickBreaking(α) ▷ (iid ∘ Categorical)
"""
struct StickBreakingIIDPredictive{T<:Real} <: AbstractMeasure
    sb::StickBreaking{T}
end

MeasureBase.mbind(
    ::ComposedFunction{typeof(iid),<:Union{Type{StickBreakingDiscrete},Type{Categorical}}},
    sb::StickBreaking,
) = StickBreakingIIDPredictive(sb)

MeasureBase.massof(::StickBreakingIIDPredictive) = static(1.0)
MeasureBase.basemeasure(::StickBreakingIIDPredictive) = IID(CountingBase())
MeasureBase.testvalue(::Type{T}, ::StickBreakingIIDPredictive) where {T} = [1, 1]

MeasureBase.insupportof(d::StickBreakingIIDPredictive, x::AbstractVector) =
    insupportof(iid(StickBreakingPredictive(d.sb)), x)
MeasureBase.insupportof(::StickBreakingIIDPredictive, s::StickBreakingDiscreteSuffStat) =
    isconsistent(s.counts)
MeasureBase.insupportof(::StickBreakingIIDPredictive, ::Any) = false
is_variate(::StickBreakingIIDPredictive, x) = x isa StickBreakingDiscreteSuffStat || _is_real_vector(x)
describe_variate(::StickBreakingIIDPredictive) = "a vector of integers, or a `StickBreakingDiscreteSuffStat`"

function MeasureBase.logdensity_def(d::StickBreakingIIDPredictive{T}, stat::StickBreakingDiscreteSuffStat) where {T}
    counts = stat.counts.prefix
    above = sum(counts; init = 0)
    ℓ = zero(float(T))
    for (k, at) in enumerate(counts)
        above -= at
        iszero(above + at) && continue
        αk, βk = _stick_beta_params(d.sb, k)
        ℓ += log_beta_ratio(αk, above, βk, at)
    end
    return ℓ
end

function MeasureBase.logdensity_def(d::StickBreakingIIDPredictive{T}, x::AbstractVector) where {T}
    insupportof(d, x) || return float(T)(-Inf)
    return logdensity_def(d, StickBreakingDiscreteSuffStat(_as_integers(x)))
end

MeasureBase.rand_impl(ctx::GenContext, d::StickBreakingIIDPredictive) =
    rand_impl(ctx, iid(StickBreakingDiscrete(rand_impl(ctx, d.sb))))
