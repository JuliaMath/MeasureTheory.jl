# Stick-breaking sequences, processes, discrete choice, and marginalized predictives

export StickCCDF, StickSequence, StickBreaking, StickBreakingSuffStat, stickstat
export StickBreakingDiscrete, StickBreakingDiscreteSuffStat
export StickBreakingPredictive, StickBreakingIIDPredictive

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

function MeasureBase.insupportof(::StickBreaking, x::AbstractVector{<:Real})
    isempty(x) && return true
    T = float(eltype(x))
    s = zero(T)
    for xj in x
        (isfinite(xj) && xj > zero(xj)) || return false
        s += T(xj)
    end
    return s < one(T)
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

function stickstat(ccdf::StickCCDF{T}) where {T}
    idx, prod_q = _last_nonzero(ccdf.prefix)
    return StickBreakingSuffStat{T}(1, idx - 1, log(prod_q))
end

function stickstat(weights::AbstractVector{<:Real})
    T = float(eltype(weights))
    isempty(weights) && return StickBreakingSuffStat{T}(1, 0, zero(T))
    # Accumulate remaining mass from right to left for accuracy near underflow
    leftover = -sum(T, weights; init = -one(T))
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
        return log(sbd.sticks[Int(x)])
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
    k = trunc(Int, floor(x))
    ensure_samples!(sbd.sticks.ccdf, k + 1)
    return one(T) - @inbounds sbd.sticks.ccdf.prefix[k + 1]
end

function MeasureBase.invsmf(sbd::StickBreakingDiscrete{T}, p::Real) where {T}
    isnan(p) && return NaN
    p ≤ zero(p) && return 1
    u = one(T) - T(p)
    ccdf = sbd.sticks.ccdf
    pref = ccdf.prefix
    u ≤ zero(T) && return max(1, length(pref) - 1)
    while last(pref) > u && last(pref) > zero(T)
        prev_last = last(pref)
        extend!(ccdf)
        last(pref) == prev_last == one(T) && break
    end
    idx = searchsortedfirst(pref, u; rev = true)
    return max(1, idx - 1)
end

###############################################################################
# StickBreakingDiscreteSuffStat & posterior conditioning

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

function MeasureBase.condition(d::BetaPrime{(:α, :β)}, stat::StickBreakingDiscreteSuffStat)
    α, β = paramsof(d)
    Δα = 0
    Δβ = 0
    @inbounds for (j, cj) in enumerate(stat.counts.prefix)
        Δα += (j - 1) * cj
        Δβ += cj
    end
    return BetaPrime(α + Δα, β + Δβ)
end

###############################################################################
# Marginalized Stick-Breaking Predictives (mbind / ▷)

"""
    StickBreakingPredictive{T<:Real} <: AbstractMeasure

Posterior predictive distribution over `{1, 2, ...}` obtained by marginalizing
out the sticks `S ~ sb::StickBreaking`:

    StickBreaking(α) ▷ StickBreakingDiscrete
    StickBreaking(α) ▷ Categorical

Implements `P(X = k | α, β) = (β_k / (α_k + β_k)) * ∏_{i < k} (α_i / (α_i + β_i))`.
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

@inline function _stick_beta_params(sb::StickBreaking{T}, k::Int) where {T}
    αk = sb.α + k * sb.d
    βk = one(T) - sb.d
    if k ≤ length(sb.dα_dβ)
        dα, dβ = @inbounds sb.dα_dβ[k]
        αk += dα
        βk += dβ
    end
    return αk, βk
end

function MeasureBase.logdensity_def(pred::StickBreakingPredictive{T}, x) where {T}
    (x isa Real && isfinite(x) && isinteger(x) && x ≥ 1) || return float(T)(-Inf)
    k = Int(x)
    sb = pred.sb
    F = float(T)
    m = length(sb.dα_dβ)
    ℓ = zero(F)

    if iszero(sb.d) && k > m + 1
        # Accumulate prefix 1:m, then evaluate constant-rate geometric tail in O(1)
        for i in 1:m
            αi, βi = _stick_beta_params(sb, i)
            ℓ += log(F(αi)) - log(F(αi + βi))
        end
        α = F(sb.α)
        log_ap1 = log1p(α)
        n_tail_pass = k - m - 1
        return ℓ + n_tail_pass * (log(α) - log_ap1) - log_ap1
    end

    for i in 1:(k - 1)
        αi, βi = _stick_beta_params(sb, i)
        ℓ += log(F(αi)) - log(F(αi + βi))
    end
    αk, βk = _stick_beta_params(sb, k)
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
    if iszero(sb.d)
        # Remaining tail is Geometric on {m + 1, m + 2, ...} with pass prob α / (α + 1)
        α = F(sb.α)
        log_pass = log(α) - log1p(α)
        jump = floor(Int, -randexp(rng, F) / log_pass)
        return m + 1 + jump
    else
        k = m + 1
        while true
            αk, βk = _stick_beta_params(sb, k)
            rand(rng, F) * F(αk + βk) < F(βk) && return k
            k += 1
        end
    end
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
