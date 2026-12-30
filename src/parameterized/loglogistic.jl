# LogLogistic (Fisk) distribution on (0, ∞)

export LogLogistic

@parameterized LogLogistic(k, σ)

@doc """
    LogLogistic()
    LogLogistic(k)
    LogLogistic(k, σ)
    LogLogistic(; kwargs...)

Log-logistic (Fisk) distribution on `(0, ∞)` (`X = σ exp(L / k)` for
`L ~ Logistic()`) with shape `k > 0` (default `1`) and scale `σ > 0`
(or inverse-scale `λ = 1/σ > 0`, default `1`).
Keyword aliases: `shape` / `α` / `alpha` → `k`, `scale` → `σ`, `rate` → `λ`.
""" LogLogistic

@kwalias LogLogistic [
    shape => k
    α     => k
    alpha => k
    scale => σ
    rate  => λ
]

MeasureBase.mspace_flatsize(::Type{<:LogLogistic}) = ()
MeasureBase.mspace_elsize(::LogLogistic) = ()
MeasureBase.massof(::LogLogistic) = static(1.0)
MeasureBase.insupportof(::LogLogistic, x) = _ispos_real(x)

@kwstruct LogLogistic()
@kwstruct LogLogistic(k)
@kwstruct LogLogistic(k, σ)
@kwstruct LogLogistic(k, λ)

LogLogistic(k) = LogLogistic((k = k,))

@inline _loglogistic_ks(::LogLogistic{()}) = (1.0, 1.0)
@inline _loglogistic_ks(d::LogLogistic{(:k,)}) = (d.k, one(float(d.k)))
@inline _loglogistic_ks(d::LogLogistic{(:k, :σ)}) = (d.k, d.σ)
@inline _loglogistic_ks(d::LogLogistic{(:k, :λ)}) = (d.k, inv(d.λ))

@inline function MeasureBase.basemeasure(d::LogLogistic)
    (k, σ) = _loglogistic_ks(d)
    weightedmeasure(log(k) - log(σ), LebesgueBase())
end

@inline function MeasureBase.logdensity_def(d::LogLogistic, x::Real)
    (k, σ) = _loglogistic_ks(d)
    x == Inf && return oftype(float(k * σ * x), -Inf)
    _x = _pos(x)
    lx = log(_x) - log(σ)
    kl = k * lx
    akl = ifelse(kl < zero(kl), -kl, kl)
    return -akl - lx - 2 * _log1pexp(-akl)
end
@inline function MeasureBase.logdensity_def(d::LogLogistic, x)
    (k, σ) = _loglogistic_ks(d)
    lx = log(x) - log(σ)
    return (k - 1) * lx - 2 * _log1pexp(k * lx)
end

function Base.rand(rng::AbstractRNG, ::Type{T}, d::LogLogistic) where {T}
    (k, σ) = _loglogistic_ks(d)
    FT = T <: AbstractFloat ? T : Float64
    rng isa ConstantRNG && return convert(FT, σ)
    l = rand(rng, FT, Logistic())
    return convert(FT, σ * exp(l / k))
end

function MeasureBase.testvalue(::Type{T}, d::LogLogistic) where {T}
    (_, σ) = _loglogistic_ks(d)
    return _convert_realtype(T, σ)
end

function Statistics.mean(d::LogLogistic)
    (k, σ) = _loglogistic_ks(d)
    T = float(promote_type(typeof(k), typeof(σ)))
    return k > one(k) ? T(σ * (π / k) / sinpi(inv(k))) : T(Inf)
end

function Statistics.var(d::LogLogistic)
    (k, σ) = _loglogistic_ks(d)
    T = float(promote_type(typeof(k), typeof(σ)))
    k > 2 || return T(Inf)
    if _primal_val(k) > 1e4
        u2 = (T(π) / T(k))^2
        return T(σ^2 * (u2 / 3) * (one(T) + 7 * u2 / 15))
    end
    b1 = (π / k) / sinpi(inv(k))
    b2 = (2 * π / k) / sinpi(2 / k)
    return T(σ^2 * max(zero(b1), b2 - b1^2))
end
Statistics.std(d::LogLogistic) = sqrt(var(d))

function MeasureBase.smf(d::LogLogistic, x::Real)
    (k, σ) = _loglogistic_ks(d)
    T = float(promote_type(typeof(k), typeof(σ), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ zero(x) && return zero(T)
    isinf(x) && return one(T)
    return convert(T, logistic(k * (log(T(x)) - log(T(σ)))))
end

function MeasureBase.csmf(d::LogLogistic, x::Real)
    (k, σ) = _loglogistic_ks(d)
    T = float(promote_type(typeof(k), typeof(σ), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ zero(x) && return one(T)
    isinf(x) && return zero(T)
    return convert(T, logistic(-k * (log(T(x)) - log(T(σ)))))
end

function MeasureBase.invsmf(d::LogLogistic, p::Real)
    (k, σ) = _loglogistic_ks(d)
    T = float(promote_type(typeof(k), typeof(σ), typeof(p)))
    (isnan(p) || p < zero(p) || p > one(p)) && return T(NaN)
    iszero(p) && return zero(T)
    isone(p) && return T(Inf)
    return convert(T, σ * exp((log(p) - log1p(-p)) / k))
end

function MeasureBase.invcsmf(d::LogLogistic, q::Real)
    (k, σ) = _loglogistic_ks(d)
    T = float(promote_type(typeof(k), typeof(σ), typeof(q)))
    (isnan(q) || q < zero(q) || q > one(q)) && return T(NaN)
    iszero(q) && return T(Inf)
    isone(q) && return zero(T)
    return convert(T, σ * exp((log1p(-q) - log(q)) / k))
end

MeasureBase.preferred_stdmeasure(::Type{<:LogLogistic}) = MeasureBase.StdLogistic

@inline function MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::LogLogistic, x)
    (k, σ) = _loglogistic_ks(d)
    MeasureBase._nan_outside(d, x, float(k * (log(_pos(x)) - log(σ))))
end

@inline function MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, d::LogLogistic, l)
    (k, σ) = _loglogistic_ks(d)
    fl = float(l)
    T = float(promote_type(typeof(k), typeof(σ), typeof(fl)))
    isnan(fl) && return T(NaN)
    return convert(T, σ * exp(fl / k))
end
