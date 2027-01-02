# Pareto (Type I on [a, ∞)) and Lomax (Pareto Type II on [0, ∞)) distributions

export Pareto, Lomax

###############################################################################
# Pareto(k, a) — Type I Pareto on [a, ∞), a > 0, shape k > 0

@parameterized Pareto(k, a) <: ScalarFamily

@doc """
    Pareto()
    Pareto(k)
    Pareto(k, a)
    Pareto(; kwargs...)

Type I Pareto distribution on `[a, ∞)` with tail shape `k > 0` (default `1`)
and lower threshold / scale `a > 0` (default `1`), having survival function `(a / x)^k`.
Keyword aliases: `shape` / `α` / `alpha` → `k`, `scale` / `xm` / `x₀` → `a`.
""" Pareto

@kwstruct Pareto()
@kwstruct Pareto(k)
@kwstruct Pareto(k, a)

Pareto(k) = Pareto((k = k,))

@kwalias Pareto [
    shape => k
    α     => k
    alpha => k
    scale => a
    xm    => a
    x₀    => a
]

@inline _pareto_ka(::Pareto{()}) = (1, true)
@inline _pareto_ka(d::Pareto{(:k,)}) = (float(d.k), true)
@inline _pareto_ka(d::Pareto{(:k, :a)}) = map(_numtype(d), (d.k, d.a))
valid_params(d::Pareto) = _both(_ispos_real, _pareto_ka(d))

MeasureBase.massof(::Pareto) = static(1.0)
MeasureBase.insupportof(d::Pareto, x) = _isfinite_real(x) && x ≥ last(_pareto_ka(d))

@inline function MeasureBase.basemeasure(d::Pareto)
    (k, a) = _pareto_ka(d)
    T = _numtype(d)
    return weightedmeasure(log(T(k)) - log(T(a)), LebesgueBase())
end
MeasureBase.basemeasure(::Pareto{()}) = LebesgueBase()

@inline function MeasureBase.logdensity_def(d::Pareto, x)
    (k, a) = _pareto_ka(d)
    return -(k + 1) * _logratio(_pos(x), a)
end

function MeasureBase.testvalue(::Type{T}, d::Pareto) where {T}
    return _convert_realtype(T, float(2 * last(_pareto_ka(d))))
end

function Statistics.mean(d::Pareto)
    (k, a) = map(_numtype(d), _pareto_ka(d))
    return k > 1 ? a * (k / (k - 1)) : oftype(a, Inf)
end
Statistics.var(d::Pareto) = std(d)^2
function Statistics.std(d::Pareto)
    (k, a) = map(_numtype(d), _pareto_ka(d))
    return k > 2 ? a / (k - 1) * sqrt(k / (k - 2)) : oftype(a, Inf)
end

MeasureBase.preferred_stdmeasure(::Type{<:Pareto}) = StdExponential
support_ends(d::Pareto) = (last(_pareto_ka(d)), Inf)
cdfrule(::Pareto) = ImageOf(StdExponential())
@inline function tosource(d::Pareto, x)
    (k, a) = _pareto_ka(d)
    r = (max(x, a) - a) / a
    # `log1p` is accurate close to `a`, but `r` can overflow
    return k * (isfinite(r) ? log1p(r) : log(x) - log(oftype(r, a)))
end
@inline function fromsource(d::Pareto, z)
    (k, a) = _pareto_ka(d)
    t = z / k
    # exp(t) can round to 1 even when the quantile rounds above a.
    _is_flat(t) && return muladd(a, expm1(t), a)
    factor = exp(t)
    isfinite(_primal_val(factor)) && return a * factor
    # A subnormal a can keep the product finite even when exp(t/2)
    # overflows. Apply the scale before multiplying the factors.
    step = exp(t / 4)
    return a * step * step * step * step
end

###############################################################################
# Lomax(k, σ) — Pareto Type II on [0, ∞), shape k > 0, scale σ > 0 (or rate λ > 0)

@parameterized Lomax(k, σ) <: ScalarFamily

@doc """
    Lomax()
    Lomax(k)
    Lomax(k, σ)
    Lomax(; kwargs...)

Lomax (Pareto Type II) distribution on `[0, ∞)` with tail shape `k > 0`
(default `1`) and scale `σ > 0` (or inverse-scale `λ = 1/σ > 0`, default `σ = 1`),
having survival function `(1 + x / σ)^(-k)`.
Keyword aliases: `shape` / `α` / `alpha` → `k`, `scale` → `σ`, `rate` → `λ`.
""" Lomax

@kwstruct Lomax()
@kwstruct Lomax(k)
@kwstruct Lomax(k, σ)
@kwstruct Lomax(k, λ)

Lomax(k) = Lomax((k = k,))

@kwalias Lomax [
    shape => k
    α     => k
    alpha => k
    scale => σ
    rate  => λ
]

@inline shapeof(::Lomax{()}) = 1
@inline shapeof(d::Lomax) = _to_numtype(d, d.k)
valid_params(d::Lomax) = _ispos_real(shapeof(d)) && valid_scale(scaleof(d))

MeasureBase.massof(::Lomax) = static(1.0)
MeasureBase.insupportof(::Lomax, x) = _isnonneg_real(x)

MeasureBase.basemeasure(::Lomax{()}) = LebesgueBase()
@inline MeasureBase.basemeasure(d::Lomax) =
    weightedmeasure(log(shapeof(d)) - logscale(scaleof(d)), LebesgueBase())

@inline function MeasureBase.logdensity_def(d::Lomax, x)
    y = float(_nonneg(x))
    s = scaleof(d)
    z = unscaled(s, y)
    return -(shapeof(d) + 1) * (isinf(_primal_val(z)) ? log(y) - logscale(s) : log1p(z))
end

function Statistics.mean(d::Lomax)
    T = _numtype(d)
    k = T(shapeof(d))
    return k > 1 ? T(scaled(scaleof(d), inv(k - 1))) : T(Inf)
end
Statistics.var(d::Lomax) = std(d)^2
function Statistics.std(d::Lomax)
    T = _numtype(d)
    k = T(shapeof(d))
    return k > 2 ? T(scaled(scaleof(d), sqrt(k / (k - 2)) / (k - 1))) : T(Inf)
end

MeasureBase.preferred_stdmeasure(::Type{<:Lomax}) = StdExponential
support_ends(::Lomax) = (0, Inf)
cdfrule(::Lomax) = ImageOf(StdExponential())
@inline tosource(d::Lomax, x) = shapeof(d) * log1p(unscaled(scaleof(d), max(x, zero(x))))
@inline fromsource(d::Lomax, z) = scaled(scaleof(d), expm1(z / shapeof(d)))
# Close to zero, `z ≈ α x / σ`
@inline logtosource(d::Lomax, x) = log(shapeof(d)) + log(max(x, zero(x))) - logscale(scaleof(d))
@inline fromlogsource(d::Lomax, lz) = exp(lz - log(shapeof(d)) + logscale(scaleof(d)))
