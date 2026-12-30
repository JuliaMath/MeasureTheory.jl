# Weibull distribution

export Weibull

@parameterized Weibull(k, σ)

@doc """
    Weibull()
    Weibull(k)
    Weibull(k, σ)
    Weibull(; kwargs...)

Weibull distribution on `(0, ∞)` with shape `k > 0` (default `1`, recovering
`Exponential()`) and scale `σ > 0` (`λ = 1/σ`, `logσ`, `logλ`, default `σ = 1`),
having survival function `exp(-(x / σ)^k)`.
Keyword aliases: `shape` / `α` / `alpha` → `k`, `scale` → `σ`, `rate` → `λ`.
""" Weibull

@kwalias Weibull [
    shape => k
    α     => k
    alpha => k
    scale => σ
    rate  => λ
]

MeasureBase.mspace_flatsize(::Type{<:Weibull}) = ()
MeasureBase.mspace_elsize(::Weibull) = ()
MeasureBase.massof(::Weibull) = static(1.0)
MeasureBase.insupportof(::Weibull, x) = _ispos_real(x)

@kwstruct Weibull()

MeasureBase.proxy(::Weibull{()}) = Exponential()
@inline MeasureBase.basemeasure(::Weibull{()}) = LebesgueBase()
@inline MeasureBase.logdensity_def(::Weibull{()}, x::Real) = x == Inf ? oftype(float(x), -Inf) : -_pos(x)
@inline MeasureBase.logdensity_def(::Weibull{()}, x) = -_pos(x)
Base.rand(rng::AbstractRNG, ::Type{T}, ::Weibull{()}) where {T} = randexp(rng, T)

@kwstruct Weibull(k)
Weibull(k) = Weibull((k = k,))

@inline MeasureBase.basemeasure(d::Weibull{(:k,)}) = weightedmeasure(log(d.k), LebesgueBase())

@inline function MeasureBase.logdensity_def(d::Weibull{(:k,)}, x::Real)
    x == Inf && return oftype(float(d.k * x), -Inf)
    _x = _pos(x)
    return _xlogy(d.k - 1, _x) - _x^d.k
end
@inline MeasureBase.logdensity_def(d::Weibull{(:k,)}, x) = _xlogy(d.k - 1, x) - x^d.k

function Base.rand(rng::AbstractRNG, ::Type{T}, d::Weibull{(:k,)}) where {T}
    rng isa ConstantRNG && return one(T <: AbstractFloat ? T : Float64)
    FT = T <: AbstractFloat ? T : Float64
    return randexp(rng, FT)^inv(d.k)
end

@kwstruct Weibull(k, σ)
MeasureBase.proxy(d::Weibull{(:k, :σ)}) = affine((σ = d.σ,), Weibull((k = d.k,)))
@useproxy Weibull{(:k, :σ)}

@kwstruct Weibull(k, λ)
MeasureBase.proxy(d::Weibull{(:k, :λ)}) = affine((λ = d.λ,), Weibull((k = d.k,)))
@useproxy Weibull{(:k, :λ)}

@kwstruct Weibull(k, logσ)
MeasureBase.proxy(d::Weibull{(:k, :logσ)}) = affine((σ = exp(d.logσ),), Weibull((k = d.k,)))
@useproxy Weibull{(:k, :logσ)}

@kwstruct Weibull(k, logλ)
MeasureBase.proxy(d::Weibull{(:k, :logλ)}) = affine((λ = exp(d.logλ),), Weibull((k = d.k,)))
@useproxy Weibull{(:k, :logλ)}

Base.rand(rng::AbstractRNG, ::Type{T}, d::Weibull) where {T} = rand(rng, T, proxy(d))

Statistics.mean(::Weibull{()}) = 1.0
Statistics.var(::Weibull{()}) = 1.0
Statistics.std(::Weibull{()}) = 1.0
Statistics.mean(d::Weibull{(:k,)}) = SpecialFunctions.gamma(1 + inv(d.k))
function Statistics.var(d::Weibull{(:k,)})
    T = float(typeof(d.k))
    if _primal_val(d.k) > 1e6
        ik = inv(T(d.k))
        c2 = T(π)^2 / 6
        c3 = -2 * T(1.2020569031595942) - T(Base.MathConstants.eulergamma) * T(π)^2 / 3
        return ik^2 * (c2 + c3 * ik)
    end
    ik = inv(d.k)
    m = SpecialFunctions.gamma(1 + ik)
    return max(zero(m), SpecialFunctions.gamma(1 + 2 * ik) - m^2)
end
Statistics.std(d::Weibull{(:k,)}) = sqrt(var(d))
Statistics.mean(d::Weibull) = mean(proxy(d))
Statistics.var(d::Weibull) = var(proxy(d))
Statistics.std(d::Weibull) = std(proxy(d))

MeasureBase.smf(::Weibull{()}, x) = smf(MeasureBase.StdExponential(), x)
MeasureBase.csmf(::Weibull{()}, x) = MeasureBase.csmf(MeasureBase.StdExponential(), x)
MeasureBase.invsmf(::Weibull{()}, p) = invsmf(MeasureBase.StdExponential(), p)
MeasureBase.invcsmf(::Weibull{()}, q) = MeasureBase.invcsmf(MeasureBase.StdExponential(), q)

function MeasureBase.smf(d::Weibull{(:k,)}, x::Real)
    T = float(promote_type(typeof(d.k), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ zero(x) && return zero(T)
    isinf(x) && return one(T)
    return convert(T, -expm1(-(x^d.k)))
end

function MeasureBase.csmf(d::Weibull{(:k,)}, x::Real)
    T = float(promote_type(typeof(d.k), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ zero(x) && return one(T)
    isinf(x) && return zero(T)
    return convert(T, exp(-(x^d.k)))
end

function MeasureBase.invsmf(d::Weibull{(:k,)}, p::Real)
    T = float(promote_type(typeof(d.k), typeof(p)))
    (isnan(p) || p < zero(p) || p > one(p)) && return T(NaN)
    iszero(p) && return zero(T)
    isone(p) && return T(Inf)
    return convert(T, (-log1p(-p))^inv(d.k))
end

function MeasureBase.invcsmf(d::Weibull{(:k,)}, q::Real)
    T = float(promote_type(typeof(d.k), typeof(q)))
    (isnan(q) || q < zero(q) || q > one(q)) && return T(NaN)
    iszero(q) && return T(Inf)
    isone(q) && return zero(T)
    return convert(T, (-log(q))^inv(d.k))
end

MeasureBase.preferred_stdmeasure(::Type{<:Weibull}) = MeasureBase.StdExponential

@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdExponential}, d::Weibull{()}, x) =
    MeasureBase._nan_outside(d, x, float(x))
@inline function MeasureBase.transport_from_std(::Type{MeasureBase.StdExponential}, ::Weibull{()}, e)
    fe = float(e)
    return (isnan(fe) || fe ≤ zero(fe)) ? oftype(fe, NaN) : fe
end

@inline function MeasureBase.transport_to_std(
    ::Type{MeasureBase.StdExponential},
    d::Weibull{(:k,)},
    x,
)
    MeasureBase._nan_outside(d, x, float(_pos(x)^d.k))
end
@inline function MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdExponential},
    d::Weibull{(:k,)},
    e,
)
    fe = float(e)
    T = float(promote_type(typeof(d.k), typeof(fe)))
    (isnan(fe) || fe ≤ zero(fe)) && return T(NaN)
    return convert(T, fe^inv(d.k))
end

@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdExponential}, d::Weibull, x) =
    MeasureBase.transport_to_std(MeasureBase.StdExponential, proxy(d), x)
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdExponential}, d::Weibull, e) =
    MeasureBase.transport_from_std(MeasureBase.StdExponential, proxy(d), e)
