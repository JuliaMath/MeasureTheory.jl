# Beta-Binomial distribution

export BetaBinomial
import Base
using SpecialFunctions

@parameterized BetaBinomial(n, α, β)

@doc """
    BetaBinomial(n, α, β)
    BetaBinomial(n = n, μ = μ, ν = ν)
    BetaBinomial(n = n, logitμ = logitμ, ν = ν)

Beta-binomial compound count distribution on `{0, 1, ..., n}` obtained by
integrating `p ~ Beta(α, β)` out of `Binomial(n, p)`.
Keyword aliases: `a` / `alpha` → `α`, `b` / `beta` → `β`,
`df` / `nu` / `κ` / `kappa` → `ν`.
""" BetaBinomial

MeasureBase.mspace_flatsize(::Type{<:BetaBinomial}) = ()
MeasureBase.mspace_elsize(::BetaBinomial) = ()
MeasureBase.massof(::BetaBinomial) = static(1.0)
MeasureBase.basemeasure(d::BetaBinomial) = CountingBase()

MeasureBase.testvalue(::Type{T}, ::BetaBinomial) where {T} = 0

@kwstruct BetaBinomial(n, α, β)
@kwstruct BetaBinomial(n, μ, ν)
@kwstruct BetaBinomial(n, logitμ, ν)

@kwalias BetaBinomial [
    a     => α
    alpha => α
    b     => β
    beta  => β
    df    => ν
    nu    => ν
    κ     => ν
    kappa => ν
]

@inline _betabinom_ab(d::BetaBinomial{(:n, :α, :β)}) = (d.α, d.β)
@inline _betabinom_ab(d::BetaBinomial{(:n, :μ, :ν)}) = (d.μ * d.ν, (one(d.μ) - d.μ) * d.ν)
@inline _betabinom_ab(d::BetaBinomial{(:n, :logitμ, :ν)}) =
    (logistic(d.logitμ) * d.ν, logistic(-d.logitμ) * d.ν)

@inline function _betabinom_logab_s(d::BetaBinomial{(:n, :α, :β)})
    α, β = d.α, d.β
    return (α, β, log(α), log(β), α + β)
end
@inline function _betabinom_logab_s(d::BetaBinomial{(:n, :μ, :ν)})
    (α, β) = _betabinom_ab(d)
    lν = log(d.ν)
    return (α, β, log(d.μ) + lν, log1p(-d.μ) + lν, d.ν)
end
@inline function _betabinom_logab_s(d::BetaBinomial{(:n, :logitμ, :ν)})
    (α, β) = _betabinom_ab(d)
    lν = log(d.ν)
    return (
        α,
        β,
        lν - LogExpFunctions.log1pexp(-d.logitμ),
        lν - LogExpFunctions.log1pexp(d.logitμ),
        d.ν,
    )
end

function Base.rand(rng::AbstractRNG, ::Type{T}, d::BetaBinomial) where {T}
    (α, β) = _betabinom_ab(d)
    k = rand(rng, T, Beta(α, β))
    return rand(rng, T, Binomial(d.n, k))
end

@inline function MeasureBase.insupportof(d::BetaBinomial, x)
    _isnonneg_int(x) && x ≤ d.n
end

@inline function MeasureBase.logdensity_def(d::BetaBinomial, y)
    n = d.n
    (α, β, logα, logβ, s) = _betabinom_logab_s(d)
    _y = _clamp_count(y, n)
    rem = n - _y
    T = float(promote_type(typeof(n), typeof(α), typeof(β), typeof(logα), typeof(logβ), typeof(_y)))
    logbinom = T(-log1p(n) - logbeta(_y + 1, rem + 1))
    term_a =
        iszero(_y) ? zero(T) :
        (isinf(logα) && signbit(logα) ? oftype(zero(T), -Inf) : T(logα + loggamma(_y + α) - loggamma(α + one(α))))
    term_b =
        iszero(rem) ? zero(T) :
        (isinf(logβ) && signbit(logβ) ? oftype(zero(T), -Inf) : T(logβ + loggamma(rem + β) - loggamma(β + one(β))))
    return logbinom + term_a + term_b + T(loggamma(s) - loggamma(n + s))
end

Statistics.mean(d::BetaBinomial{(:n, :α, :β)}) = d.n * d.α / (d.α + d.β)
Statistics.mean(d::BetaBinomial{(:n, :μ, :ν)}) = d.n * d.μ
Statistics.mean(d::BetaBinomial{(:n, :logitμ, :ν)}) = d.n * logistic(d.logitμ)

function Statistics.var(d::BetaBinomial)
    (α0, β0) = _betabinom_ab(d)
    T = float(promote_type(typeof(d.n), typeof(α0), typeof(β0)))
    n, α, β = T(d.n), T(α0), T(β0)
    s = α + β
    return (n * α * β * (s + n)) / (s^2 * (s + one(T)))
end
Statistics.std(d::BetaBinomial) = sqrt(var(d))

function MeasureBase.smf(d::BetaBinomial, x)
    (α, β) = _betabinom_ab(d)
    T = float(promote_type(typeof(d.n), typeof(α), typeof(β), typeof(x)))
    isnan(x) && return T(NaN)
    _primal_val(x) < 0 && return zero(T)
    _primal_val(x) >= d.n && return one(T)
    n_i = trunc(Int, d.n)
    kmax = trunc(Int, floor(_primal_val(x)))
    if kmax <= (n_i >> 1)
        lse = T(-Inf)
        for k in 0:kmax
            lse = LogExpFunctions.logaddexp(lse, T(logdensity_def(d, k)))
        end
        return clamp(exp(lse), zero(T), one(T))
    else
        lse = T(-Inf)
        for k in (kmax + 1):n_i
            lse = LogExpFunctions.logaddexp(lse, T(logdensity_def(d, k)))
        end
        return clamp(one(T) - exp(lse), zero(T), one(T))
    end
end

@inline function _betabinom_thresh(target::Real, scale::Real)
    tf = float(target)
    tol = 8 * eps(float(scale))
    return tf <= zero(tf) ? tf : max(tf - tol, tf / 2, nextfloat(zero(tf)))
end

function _betabinom_bsearch(d::BetaBinomial, thresh::Real)
    lo = 0
    hi = trunc(Int, d.n)
    while lo < hi
        mid = (lo + hi) >> 1
        if smf(d, mid) >= thresh
            hi = mid
        else
            lo = mid + 1
        end
    end
    return lo
end

function MeasureBase.invsmf(d::BetaBinomial, p::Real)
    isnan(p) && return NaN
    n = trunc(Int, d.n)
    p ≤ zero(p) && return 0
    p ≥ one(p) && return n
    return _betabinom_bsearch(d, _betabinom_thresh(p, p))
end

function MeasureBase.invsmf(d::BetaBinomial, a::Real, Δp::Real)
    (isnan(a) || isnan(Δp)) && return NaN
    fa = smf(d, a)
    iszero(Δp) && return invsmf(d, fa)
    n = trunc(Int, d.n)
    target = fa + Δp
    target ≤ zero(target) && return 0
    target ≥ one(target) && return n
    thresh = _betabinom_thresh(target, max(abs(fa), abs(Δp), abs(target)))
    return _betabinom_bsearch(d, thresh)
end
