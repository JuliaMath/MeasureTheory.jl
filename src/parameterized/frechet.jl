# Fréchet (Type II extreme value) distribution

export Frechet

@parameterized Frechet(k, σ) <: ScalarFamily

@doc """
    Frechet()
    Frechet(k)
    Frechet(k, σ)
    Frechet(k, μ, σ)
    Frechet(; kwargs...)

Fréchet (Type II extreme value) distribution on `(μ, ∞)` with shape `k > 0`
(default `1`), lower threshold `μ` (default `0`), and scale `σ > 0`
(or inverse-scale `λ = 1/σ > 0`, default `σ = 1`), having CDF `exp(-((x - μ) / σ)^(-k))`.
Keyword aliases: `shape` / `α` / `alpha` → `k`, `location` / `mu` → `μ`,
`scale` / `sigma` → `σ`, `rate` → `λ`.
""" Frechet

@kwstruct Frechet()
@kwstruct Frechet(k)
@kwstruct Frechet(k, σ)
@kwstruct Frechet(k, λ)
@kwstruct Frechet(k, μ, σ)

Frechet(k) = Frechet((k = k,))
Frechet(k, μ, σ) = Frechet((k = k, μ = μ, σ = σ))

@kwalias Frechet [
    shape    => k
    α        => k
    alpha    => k
    location => μ
    mu       => μ
    scale    => σ
    sigma    => σ
    rate     => λ
]

@inline shapeof(::Frechet{()}) = 1
@inline shapeof(d::Frechet) = _to_numtype(d, d.k)
valid_params(d::Frechet) = _ispos_real(shapeof(d)) && valid_scale(scaleof(d)) && _isfinite_real(locationof(d))

MeasureBase.massof(::Frechet) = static(1.0)
MeasureBase.insupportof(d::Frechet, x) = _isfinite_real(x) && x > locationof(d)

@inline MeasureBase.basemeasure(d::Frechet) =
    weightedmeasure(log(shapeof(d)) - logscale(scaleof(d)), LebesgueBase())
MeasureBase.basemeasure(::Frechet{()}) = LebesgueBase()

@inline function MeasureBase.logdensity_def(d::Frechet, x)
    k = shapeof(d)
    _, logy = unscaled_with_log(scaleof(d), _centered(x, locationof(d)))
    return -(k + 1) * logy - exp(-k * logy)
end

function MeasureBase.testvalue(::Type{T}, d::Frechet) where {T}
    return _convert_realtype(T, float(locationof(d) + scalevalue(scaleof(d))))
end

# E[((X - μ) / σ)^m] = Γ(1 - m / k). In Float32, `1 - m / k` would lose digits close to `k = m`.
function Statistics.mean(d::Frechet)
    T = _numtype(d)
    t = inv(first(_widened(shapeof(d))))
    t < 1 || return T(Inf)
    return T(locationof(d) + scaled(scaleof(d), SpecialFunctions.gamma(1 - t)))
end
Statistics.var(d::Frechet) = std(d)^2
function Statistics.std(d::Frechet)
    T = _numtype(d)
    t = inv(first(_widened(shapeof(d))))
    2t < 1 || return T(Inf)
    return T(scaled(scaleof(d), SpecialFunctions.gamma(1 - t) * sqrt(expm1(_loggamma_curvature(1 - t, t)))))
end

MeasureBase.preferred_stdmeasure(::Type{<:Frechet}) = StdExponential
support_ends(d::Frechet) = (locationof(d), Inf)
cdfrule(::Frechet) = ReversedImageOf(StdExponential())
@inline tosource(d::Frechet, x) = _frechet_ratio(d, x)^-shapeof(d)
@inline fromsource(d::Frechet, z) = fromlogsource(d, log(z))
@inline logtosource(d::Frechet, x) = -shapeof(d) * log(_frechet_ratio(d, x))
@inline _source_input(::Frechet, x::Integer) = x
@inline function _frechet_ratio(d, x)
    dx = _centered(x, locationof(d))
    return unscaled(scaleof(d), max(dx, zero(dx)))
end
@inline fromlogsource(d::Frechet, lz) = locationof(d) + scaled(scaleof(d), exp(-lz / shapeof(d)))
