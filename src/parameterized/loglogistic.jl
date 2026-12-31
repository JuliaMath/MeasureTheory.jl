# LogLogistic (Fisk) distribution on (0, ∞)

export LogLogistic, Fisk

@parameterized LogLogistic(k, σ) <: ScalarFamily

@doc """
    LogLogistic()
    LogLogistic(k)
    LogLogistic(k, σ)
    LogLogistic(; kwargs...)

Log-logistic distribution on `(0, ∞)` (`X = σ exp(L / k)` for
`L ~ Logistic()`) with shape `k > 0` (default `1`) and scale `σ > 0`
(or inverse-scale `λ = 1/σ > 0`, default `1`).
`Fisk` is another name for `LogLogistic`. Keyword aliases: `shape` / `α` / `alpha` → `k`, `scale` → `σ`, `rate` → `λ`.
""" LogLogistic

const Fisk = LogLogistic

@kwalias LogLogistic [
    shape => k
    α     => k
    alpha => k
    scale => σ
    rate  => λ
]

@kwstruct LogLogistic()
@kwstruct LogLogistic(k)
@kwstruct LogLogistic(k, σ)
@kwstruct LogLogistic(k, λ)

LogLogistic(k) = LogLogistic((k = k,))

MeasureBase.massof(::LogLogistic) = static(1.0)
MeasureBase.insupportof(::LogLogistic, x) = _ispos_real(x)

@inline shapeof(::LogLogistic{()}) = 1
@inline shapeof(d::LogLogistic) = d.k
valid_params(d::LogLogistic) = _ispos_real(shapeof(d)) && valid_scale(scaleof(d))

MeasureBase.basemeasure(::LogLogistic{()}) = LebesgueBase()
@inline MeasureBase.basemeasure(d::LogLogistic) =
    weightedmeasure(log(shapeof(d)) - logscale(scaleof(d)), LebesgueBase())

# The standard logistic log-density at `k * log(x / σ)`, minus `log(x / σ)`
@inline function MeasureBase.logdensity_def(d::LogLogistic, x)
    _, logy = unscaled_with_log(scaleof(d), x)
    a = abs(shapeof(d) * logy)
    return -a - 2 * _log1pexp(-a) - logy
end

function MeasureBase.testvalue(::Type{T}, d::LogLogistic) where {T}
    return _convert_realtype(T, float(scalevalue(scaleof(d))))
end

# E[(X / σ)^m] = (m π / k) / sin(m π / k). In Float32, the sine would lose digits close to `k = m`.
function Statistics.mean(d::LogLogistic)
    T = _numtype(d)
    k, _ = _widened(shapeof(d))
    return k > 1 ? T(scaled(scaleof(d), inv(sinc(inv(k))))) : T(Inf)
end
Statistics.var(d::LogLogistic) = std(d)^2
function Statistics.std(d::LogLogistic)
    T = _numtype(d)
    k, _ = _widened(shapeof(d))
    k > 2 || return T(Inf)
    # With u = π / k, the variance for σ = 1 is 2u / sin(2u) - (u / sin(u))^2 = (tan(u) / u - 1) (u / sin(u))^2
    u = π / k
    return T(scaled(scaleof(d), sqrt(_tan_ratio_minus_one(u)) * u / sin(u)))
end

# tan(u) / u - 1
@inline function _tan_ratio_minus_one(u)
    u < 0.1 || return tan(u) / u - 1
    return u^2 * evalpoly(u^2, map(typeof(u), (1 / 3, 2 / 15, 17 / 315, 62 / 2835, 1382 / 155925)))
end

MeasureBase.preferred_stdmeasure(::Type{<:LogLogistic}) = StdLogistic
support_ends(::LogLogistic) = (0, Inf)
cdfrule(::LogLogistic) = ImageOf(StdLogistic())
@inline tosource(d::LogLogistic, x) = shapeof(d) * log(unscaled(scaleof(d), max(x, zero(x))))
@inline fromsource(d::LogLogistic, l) = scaled(scaleof(d), exp(l / shapeof(d)))
