# Beta-Binomial distribution

export BetaBinomial
import Base
using SpecialFunctions

@parameterized BetaBinomial(n, α, β)

MeasureBase.mspace_flatsize(::Type{<:BetaBinomial}) = ()
MeasureBase.mspace_elsize(::BetaBinomial) = ()
MeasureBase.massof(::BetaBinomial) = static(1.0)
MeasureBase.basemeasure(d::BetaBinomial) = CountingBase()

MeasureBase.testvalue(::Type{T}, ::BetaBinomial) where {T} = 0

@kwstruct BetaBinomial(n, α, β)

function Base.rand(rng::AbstractRNG, ::Type{T}, d::BetaBinomial{(:n, :α, :β)}) where {T}
    k = rand(rng, T, Beta(d.α, d.β))
    return rand(rng, T, Binomial(d.n, k))
end

@inline function MeasureBase.insupportof(d::BetaBinomial, x)
    _isnonneg_int(x) && x ≤ d.n
end

@inline function MeasureBase.logdensity_def(d::BetaBinomial{(:n, :α, :β)}, y)
    (n, α, β) = (d.n, d.α, d.β)
    _y = _clamp_count(y, n)
    logbinom = -log1p(n) - logbeta(_y + 1, n - _y + 1)
    lognum = logbeta(_y + α, n - _y + β)
    logdenom = logbeta(α, β)
    return logbinom + lognum - logdenom
end

distproxy(d::BetaBinomial{(:n, :α, :β)}) = Dists.BetaBinomial(d.n, d.α, d.β)

Statistics.mean(d::BetaBinomial{(:n, :α, :β)}) = d.n * d.α / (d.α + d.β)
function Statistics.var(d::BetaBinomial{(:n, :α, :β)})
    s = d.α + d.β
    return (d.n * d.α * d.β * (s + d.n)) / (s^2 * (s + one(s)))
end
