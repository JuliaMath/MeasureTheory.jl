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
"""
struct StickCCDF{T<:AbstractFloat} <: AbstractInfiniteVector{T}
    rng::Random.Xoshiro
    α::T
    d::T
    prefix::Vector{T}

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

function extend!(ccdf::StickCCDF{T}) where {T}
    pref = ccdf.prefix
    k = length(pref)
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

Base.:(==)(a::StickBreaking, b::StickBreaking) =
    a.α == b.α && a.d == b.d && a.dα_dβ == b.dα_dβ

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
    FT = T <: AbstractFloat ? T : Float64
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

function Random.rand!(
    rng::AbstractRNG,
    seq::StickSequence{T},
    sb::StickBreaking,
) where {T<:AbstractFloat}
    α = T(sb.α)
    d = T(sb.d)
    ccdf_prefix = seq.ccdf.prefix
    resize!(ccdf_prefix, length(sb.dα_dβ) + 1)
    rem = one(T)
    ccdf_prefix[1] = rem
    @inbounds for (k, (dα, dβ)) in enumerate(sb.dα_dβ)
        rem *= rand(rng, T, Beta(α + k * d + T(dα), one(T) - d + T(dβ)))
        ccdf_prefix[k + 1] = rem
    end
    return StickSequence(StickCCDF(rng, α, d, ccdf_prefix))
end

@inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, sb::StickBreaking)
    T = MeasureBase.get_precision(ctx)
    return rand(MeasureBase.get_rng(ctx), T, sb)
end

function Base.rand(rng::AbstractRNG, ::Type{T}, sb::StickBreaking) where {T}
    FT = T <: AbstractFloat ? T : Float64
    seq = StickSequence(rng, FT(sb.α), FT(sb.d))
    return rand!(rng, seq, sb)
end

###############################################################################
# StickBreakingSuffStat (for α inference when d == 0)

"""
    StickBreakingSuffStat{T<:Real} <: AbstractSuffStat

Sufficient statistic `(n, num_breaks, ∑logq)` for a realized [`StickBreaking`](@ref)
prefix (when `d == 0`), conjugate with `Gamma` priors on the concentration `α`
via `gamma_prior | stat`.
"""
struct StickBreakingSuffStat{T<:Real} <: AbstractSuffStat
    n::Int
    num_breaks::Int
    ∑logq::T
end

StickBreakingSuffStat{T}() where {T<:Real} = StickBreakingSuffStat{T}(0, 0, zero(T))
StickBreakingSuffStat() = StickBreakingSuffStat{Float64}()

n_obs(s::StickBreakingSuffStat) = s.n
Base.:(==)(a::StickBreakingSuffStat, b::StickBreakingSuffStat) =
    a.n == b.n && a.num_breaks == b.num_breaks && a.∑logq == b.∑logq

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

function MeasureBase.condition(d::Gamma{(:k, :λ)}, stat::StickBreakingSuffStat)
    return Gamma(k = d.k + stat.num_breaks, λ = d.λ - stat.∑logq)
end

function MeasureBase.condition(d::Gamma{(:k, :σ)}, stat::StickBreakingSuffStat)
    return Gamma(k = d.k + stat.num_breaks, σ = inv(inv(d.σ) - stat.∑logq))
end

###############################################################################
# StickBreakingDiscrete (StickChoice) & Categorical dispatch

"""
    StickBreakingDiscrete{T} <: AbstractMeasure

Discrete probability distribution on positive integers `{1, 2, ...}` with
probabilities given by a [`StickSequence`](@ref). Also constructed by
`Categorical(sticks::StickSequence)`.

Sampling uses a single uniform draw followed by `O(log K)` binary search on the
monotone `StickCCDF` prefix (extending lazily only when needed).
"""
struct StickBreakingDiscrete{T<:AbstractFloat} <: AbstractMeasure
    sticks::StickSequence{T}
end

Categorical(sticks::StickSequence) = StickBreakingDiscrete(sticks)

MeasureBase.mspace_flatsize(::Type{<:StickBreakingDiscrete}) = ()
MeasureBase.mspace_elsize(::StickBreakingDiscrete) = ()
MeasureBase.massof(::StickBreakingDiscrete) = static(1.0)
MeasureBase.basemeasure(::StickBreakingDiscrete) = CountingBase()
MeasureBase.testvalue(::Type{T}, ::StickBreakingDiscrete) where {T} = 1

@inline function MeasureBase.insupportof(::StickBreakingDiscrete, x)
    return x isa Real && isfinite(x) && isinteger(x) && x ≥ 1
end

@inline function MeasureBase.logdensity_def(sbd::StickBreakingDiscrete{T}, x) where {T}
    if x isa Real && isfinite(x) && isinteger(x) && x ≥ 1
        ccdf = sbd.sticks.ccdf
        after = _remaining_mass(ccdf, x)
        return log(_remaining_mass(ccdf, x - 1) - after)
    end
    return T(-Inf)
end

@inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, sbd::StickBreakingDiscrete)
    T = MeasureBase.get_precision(ctx)
    return rand(MeasureBase.get_rng(ctx), T, sbd)
end

function Base.rand(rng::AbstractRNG, ::Type{T}, sbd::StickBreakingDiscrete{S}) where {T,S}
    rng isa ConstantRNG && return 1
    u = one(S) - rand(rng, S)
    ccdf = sbd.sticks.ccdf
    pref = ccdf.prefix
    while last(pref) ≥ u && last(pref) > zero(S)
        prev_last = last(pref)
        extend!(ccdf)
        last(pref) == prev_last == one(S) && break
    end
    return searchsortedlast(pref, u; rev = true)
end

function MeasureBase.smf(sbd::StickBreakingDiscrete{T}, x::Real) where {T}
    isnan(x) && return T(NaN)
    x < 1 && return zero(T)
    isinf(x) && return one(T)
    return one(T) - _remaining_mass(sbd.sticks.ccdf, floor(x))
end

function MeasureBase.smf(sbd::StickBreakingDiscrete{T}, x::Real, y::Real) where {T}
    (isnan(x) || isnan(y)) && return T(NaN)
    remaining(z) =
        z < 1 ? one(T) : isinf(z) ? zero(T) : _remaining_mass(sbd.sticks.ccdf, floor(z))
    return remaining(x) - remaining(y)
end

function MeasureBase.invsmf(sbd::StickBreakingDiscrete{T}, p::Real) where {T}
    isnan(p) && return NaN
    p > one(p) && return Inf
    ccdf = sbd.sticks.ccdf
    pref = ccdf.prefix
    if p ≤ zero(p)
        while last(pref) == one(T)
            prev_len = length(pref)
            extend!(ccdf)
            last(pref) == one(T) && length(pref) > prev_len + 64 && return 1
            if length(pref) > 1024 && last(pref) == one(T)
                return 1
            end
        end
        idx0 = findfirst(<(one(T)), pref)
        return isnothing(idx0) ? 1 : max(1, idx0 - 1)
    end
    pt = T(p)
    while (one(T) - last(pref)) < pt && last(pref) > zero(T)
        prev_last = last(pref)
        extend!(ccdf)
        last(pref) == prev_last == one(T) && return Inf
    end
    # Smallest k >= 1 such that smf(sbd, k) = one(T) - pref[k + 1] >= pt
    lo = 1
    hi = max(1, length(pref) - 1)
    while lo < hi
        mid = (lo + hi) >>> 1
        if (one(T) - @inbounds pref[mid + 1]) ≥ pt
            hi = mid
        else
            lo = mid + 1
        end
    end
    return lo
end

function _sbd_first_pos(ccdf::StickCCDF{T}) where {T}
    pref = ccdf.prefix
    while last(pref) == one(T)
        extend!(ccdf)
        length(pref) > 1024 && last(pref) == one(T) && return 1
    end
    idx0 = findfirst(<(one(T)), pref)
    return isnothing(idx0) ? 1 : max(1, idx0 - 1)
end

@inline function _sbd_prev_pos(pref::Vector{T}, idx::Int, first_pos::Int) where {T}
    @inbounds for j in idx:-1:first_pos
        pref[j] > pref[j + 1] && return j
    end
    return first_pos
end

function MeasureBase.invsmf(sbd::StickBreakingDiscrete{T}, a::Real, Δp::Real) where {T}
    (isnan(a) || isnan(Δp)) && return NaN
    ccdf = sbd.sticks.ccdf
    pref = ccdf.prefix
    first_pos = _sbd_first_pos(ccdf)
    if isinf(a)
        if a < 0
            return MeasureBase.invsmf(sbd, Δp)
        end
        Δp ≥ zero(Δp) && return Inf
        mdq = -T(Δp)
        mdq ≥ one(T) && return first_pos
        while last(pref) > mdq && last(pref) > zero(T)
            prev_last = last(pref)
            extend!(ccdf)
            last(pref) == prev_last == one(T) && return Inf
        end
        lo = first_pos
        hi = max(first_pos, length(pref) - 1)
        while lo < hi
            mid = (lo + hi) >>> 1
            if @inbounds(pref[mid + 1]) ≤ mdq
                hi = mid
            else
                lo = mid + 1
            end
        end
        return @inbounds(pref[lo + 1]) == mdq && lo > first_pos ?
               _sbd_prev_pos(pref, lo - 1, first_pos) : lo
    end
    ka = a < 1 ? 0 : trunc(Int, floor(a))
    ensure_samples!(ccdf, ka + 1)
    if iszero(Δp)
        ka ≤ first_pos && return first_pos
        return _sbd_prev_pos(pref, ka, first_pos)
    elseif Δp > zero(Δp)
        dq = T(Δp)
        base_rem = @inbounds pref[ka + 1]
        dq > base_rem && return Inf
        while (base_rem - last(pref)) < dq && last(pref) > zero(T)
            prev_last = last(pref)
            extend!(ccdf)
            last(pref) == prev_last == one(T) && return Inf
        end
        lo = max(first_pos, ka + 1)
        hi = max(lo, length(pref) - 1)
        while lo < hi
            mid = (lo + hi) >>> 1
            if (base_rem - @inbounds pref[mid + 1]) ≥ dq
                hi = mid
            else
                lo = mid + 1
            end
        end
        return lo
    else
        ka ≤ first_pos && return first_pos
        mdq = -T(Δp)
        tail_rem = @inbounds pref[ka + 1]
        @inbounds for j in ka:-1:first_pos
            pj = pref[j]
            if pj > pref[j + 1]
                drop = pj - tail_rem
                if drop > mdq
                    return j
                elseif drop == mdq
                    return j == first_pos ? first_pos : _sbd_prev_pos(pref, j - 1, first_pos)
                end
            end
        end
        return first_pos
    end
end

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
Base.:(==)(a::StickBreakingDiscreteSuffStat, b::StickBreakingDiscreteSuffStat) =
    a.counts == b.counts

@inline check_suffstat(::IID{<:StickBreakingDiscrete}) = HasSuffStat()
is_compatible_suffstat(::StickBreakingDiscrete, s::StickBreakingDiscreteSuffStat) =
    isconsistent(s.counts)
is_compatible_suffstat(::CountingBase, ::StickBreakingDiscreteSuffStat) = true

iid_suffstat(::StickBreakingDiscrete) = StickBreakingDiscreteSuffStat(CountVector())

function iid_suffstat(::StickBreakingDiscrete, x::AbstractVector{<:Integer})
    return StickBreakingDiscreteSuffStat(getcounts(x))
end

function MeasureBase.logdensity_def(
    d::IID{<:StickBreakingDiscrete{T}},
    stat::StickBreakingDiscreteSuffStat,
) where {T}
    sticks = d.parent.sticks
    pref = stat.counts.prefix
    isempty(pref) && return zero(T)
    ensure_samples!(sticks, length(pref))
    ℓ = zero(T)
    @inbounds for (j, cj) in enumerate(pref)
        if cj > 0
            ℓ += _xlogy(cj, sticks[j])
        end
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

"""
    StickBreakingPredictive{T<:Real} <: AbstractMeasure

Posterior predictive distribution over `{1, 2, ...}` obtained by marginalizing
out the sticks `S ~ sb::StickBreaking`:

    StickBreaking(α) ▷ StickBreakingDiscrete
    StickBreaking(α) ▷ Categorical

Implements `P(X = k) = (β_k / (α_k + β_k)) * ∏_{i < k} (α_i / (α_i + β_i))`,
where `B_k ~ Beta(α_k, β_k)` is the `k`-th remaining-stick survival fraction
`R_{k+1} / R_k` with `α_k = α + k*d + Δα_k` and `β_k = 1 - d + Δβ_k`.
"""
struct StickBreakingPredictive{T<:Real} <: AbstractMeasure
    sb::StickBreaking{T}
end

MeasureBase.mbind(::Type{StickBreakingDiscrete}, sb::StickBreaking) =
    StickBreakingPredictive(sb)
MeasureBase.mbind(::Type{Categorical}, sb::StickBreaking) =
    StickBreakingPredictive(sb)
MeasureBase.pushfwd(::Type{StickBreakingDiscrete}, sb::StickBreaking) =
    StickBreakingPredictive(sb)
MeasureBase.pushfwd(::Type{Categorical}, sb::StickBreaking) =
    StickBreakingPredictive(sb)

MeasureBase.mspace_flatsize(::Type{<:StickBreakingPredictive}) = ()
MeasureBase.mspace_elsize(::StickBreakingPredictive) = ()
MeasureBase.massof(::StickBreakingPredictive) = static(1.0)
MeasureBase.basemeasure(::StickBreakingPredictive) = CountingBase()
MeasureBase.testvalue(::Type{T}, ::StickBreakingPredictive) where {T} = 1

@inline function MeasureBase.insupportof(::StickBreakingPredictive, x)
    return x isa Real && isfinite(x) && isinteger(x) && x ≥ 1
end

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

# Avoid catastrophic cancellation in `log(α / (α + 1))` for large `α` while remaining safe for subnormals
@inline _stick_log_pass(α::F) where {F<:Real} =
    α > one(F) ? -log1p(inv(α)) : (log(α) - log1p(α))

function MeasureBase.logdensity_def(pred::StickBreakingPredictive{T}, x) where {T}
    (x isa Real && isfinite(x) && isinteger(x) && x ≥ 1) || return float(T)(-Inf)
    sb = pred.sb
    F = float(T)
    m = length(sb.dα_dβ)
    ℓ = zero(F)
    # Pass the sticks with pseudo-counts one by one, and the rest of the tail in O(1)
    for i in 1:(x > m ? m : Int(x) - 1)
        αi, βi = _stick_beta_params(sb, i)
        ℓ += log(F(αi)) - log(F(αi + βi))
    end
    if iszero(sb.d) && x > m + 1
        # Constant-rate geometric tail
        α = F(sb.α)
        return ℓ + (x - m - 1) * _stick_log_pass(α) - log1p(α)
    end
    x > m + 1 && (ℓ += _stick_log_tail_pass(F, sb, m, x - (m + 1)))
    αk, βk = _stick_beta_params(sb, x)
    return ℓ + log(F(βk)) - log(F(αk + βk))
end

@inline function MeasureBase.rand_impl(
    ctx::MeasureBase.GenContext,
    pred::StickBreakingPredictive,
)
    T = MeasureBase.get_precision(ctx)
    return rand(MeasureBase.get_rng(ctx), T, pred)
end

function Base.rand(rng::AbstractRNG, ::Type{T}, pred::StickBreakingPredictive{S}) where {T,S}
    rng isa ConstantRNG && return 1
    sb = pred.sb
    F = float(S)
    m = length(sb.dα_dβ)
    for i in 1:m
        αi, βi = _stick_beta_params(sb, i)
        rand(rng, F) * F(αi + βi) < F(βi) && return i
    end
    # The remaining tail is Geometric on {m + 1, m + 2, ...}, with pass probability α / (α + 1) if d == 0.
    # Otherwise it is a mixture: passing n sticks has probability E[Wⁿ], for W ~ Beta(α / d + m + 1, (1 - d) / d).
    # Sampling W takes O(1), where stepping through sticks has an infinite expected number of steps for d ≥ 1/2.
    if iszero(sb.d)
        log_pass = _stick_log_pass(F(sb.α))
    else
        d = F(sb.d)
        log_pass = log1p(-_rand_beta(rng, F, (one(F) - d) / d, F(sb.α) / d + m + 1))
    end
    raw_jump = floor(-randexp(rng, F) / log_pass)
    max_jump = typemax(Int) - (m + 1)
    jump = raw_jump ≥ F(max_jump) ? max_jump : Int(raw_jump)
    return m + 1 + jump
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
Base.:(==)(a::StickBreakingPredictiveSuffStat, b::StickBreakingPredictiveSuffStat) =
    a.n == b.n && a.n_passes == b.n_passes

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

function iid_suffstat(p::StickBreakingPredictive)
    _is_unconditioned_gem(p.sb) || throw(
        ArgumentError(
            "StickBreakingPredictiveSuffStat requires an unconditioned zero-discount StickBreaking(α) prior",
        ),
    )
    return StickBreakingPredictiveSuffStat()
end

function iid_suffstat(p::StickBreakingPredictive, xs::AbstractVector{<:Integer})
    _is_unconditioned_gem(p.sb) || throw(
        ArgumentError(
            "StickBreakingPredictiveSuffStat requires an unconditioned zero-discount StickBreaking(α) prior",
        ),
    )
    return StickBreakingPredictiveSuffStat(xs)
end

function MeasureBase.logdensity_def(
    d::IID{<:StickBreakingPredictive{T}},
    s::StickBreakingPredictiveSuffStat,
) where {T}
    _is_unconditioned_gem(d.parent.sb) || throw(
        ArgumentError(
            "StickBreakingPredictiveSuffStat requires an unconditioned zero-discount StickBreaking(α) prior",
        ),
    )
    F = float(T)
    iszero(s.n) && return zero(F)
    α = F(d.parent.sb.α)
    return _xlogy(s.n_passes, α) - F(s.n_passes + s.n) * log1p(α)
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

Compute `log(B(x + a, y + b) / B(x, y)) = log((x^ā * y^b̄) / (x + y)^(a + b)̄)`
accurately, switching between an exact product loop for small integer counts and
`SpecialFunctions.logbeta` for larger counts.
"""
function log_beta_ratio(x::Real, a::Int, y::Real, b::Int)
    T = float(promote_type(typeof(x), typeof(y)))
    (a == 0 && b == 0) && return zero(T)
    if a + b ≤ 64
        fx = T(x)
        fy = T(y)
        r = one(T)
        for i in 0:(a - 1)
            xk = fx + i
            r *= xk / (xk + fy)
        end
        x_a = fx + a
        for j in 0:(b - 1)
            yj = fy + j
            r *= yj / (x_a + yj)
        end
        if r > floatmin(T) * T(1024)
            return log(r)
        end
    end
    return T(logbeta(T(x) + a, T(y) + b) - logbeta(T(x), T(y)))
end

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
    ::ComposedFunction{typeof(iid),Type{StickBreakingDiscrete}},
    sb::StickBreaking,
) = StickBreakingIIDPredictive(sb)

MeasureBase.mbind(
    ::ComposedFunction{typeof(iid),Type{Categorical}},
    sb::StickBreaking,
) = StickBreakingIIDPredictive(sb)

MeasureBase.massof(::StickBreakingIIDPredictive) = static(1.0)
MeasureBase.basemeasure(::StickBreakingIIDPredictive) = IID(CountingBase())
MeasureBase.testvalue(::Type{T}, ::StickBreakingIIDPredictive) where {T} = [1, 1]

function MeasureBase.insupportof(::StickBreakingIIDPredictive, x::AbstractVector)
    return all(xj -> xj isa Real && isfinite(xj) && isinteger(xj) && xj ≥ 1, x)
end
MeasureBase.insupportof(::StickBreakingIIDPredictive, s::StickBreakingDiscreteSuffStat) =
    isconsistent(s.counts)
MeasureBase.insupportof(::StickBreakingIIDPredictive, ::Any) = false

function MeasureBase.logdensity_def(
    pred::StickBreakingIIDPredictive{T},
    stat::StickBreakingDiscreteSuffStat,
) where {T}
    counts = stat.counts.prefix
    F = float(T)
    isempty(counts) && return zero(F)
    sb = pred.sb
    rem = sum(counts; init = 0)
    ℓ = zero(F)
    @inbounds for (k, bk) in enumerate(counts)
        rem -= bk
        ak = rem
        (ak == 0 && bk == 0) && continue
        αk, βk = _stick_beta_params(sb, k)
        ℓ += log_beta_ratio(F(αk), ak, F(βk), bk)
    end
    return ℓ
end

function MeasureBase.logdensity_def(
    pred::StickBreakingIIDPredictive{T},
    x::AbstractVector,
) where {T}
    F = float(T)
    isempty(x) && return zero(F)
    insupportof(pred, x) || return F(-Inf)
    counts = getcounts(Int[Int(xj) for xj in x])
    return logdensity_def(pred, StickBreakingDiscreteSuffStat(counts))
end

@inline function MeasureBase.rand_impl(
    ctx::MeasureBase.GenContext,
    pred::StickBreakingIIDPredictive,
)
    T = MeasureBase.get_precision(ctx)
    return rand(MeasureBase.get_rng(ctx), T, pred)
end

function Base.rand(
    rng::AbstractRNG,
    ::Type{T},
    pred::StickBreakingIIDPredictive,
) where {T}
    sticks = rand(rng, T, pred.sb)
    return rand(rng, T, iid(StickBreakingDiscrete(sticks)))
end
