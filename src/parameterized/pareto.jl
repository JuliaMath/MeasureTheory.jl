# Pareto (Type I on [a, ∞)) and Lomax (Pareto Type II on [0, ∞)) distributions

export Pareto, Lomax

###############################################################################
# Pareto(k, a) — Type I Pareto on [a, ∞), a > 0, shape k > 0

@parameterized Pareto(k, a)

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

@inline _pareto_ka(::Pareto{()}) = (1.0, 1.0)
@inline _pareto_ka(d::Pareto{(:k,)}) = (d.k, one(float(d.k)))
@inline _pareto_ka(d::Pareto{(:k, :a)}) = (d.k, d.a)

MeasureBase.mspace_flatsize(::Type{<:Pareto}) = ()
MeasureBase.mspace_elsize(::Pareto) = ()
MeasureBase.massof(::Pareto) = static(1.0)

@inline function MeasureBase.insupportof(d::Pareto, x)
    (_, a) = _pareto_ka(d)
    return x isa Real && isfinite(x) && x ≥ a
end

@inline function MeasureBase.basemeasure(d::Pareto)
    (k, a) = _pareto_ka(d)
    weightedmeasure(log(k) + k * log(a), LebesgueBase())
end

@inline function MeasureBase.logdensity_def(d::Pareto, x::Real)
    (k, a) = _pareto_ka(d)
    x == Inf && return oftype(float(k * a * x), -Inf)
    _x = _pos(x)
    return -(k + 1) * log(_x)
end
@inline function MeasureBase.logdensity_def(d::Pareto, x)
    (k, _) = _pareto_ka(d)
    return -(k + 1) * log(x)
end

function Base.rand(rng::AbstractRNG, ::Type{T}, d::Pareto) where {T}
    (k, a) = _pareto_ka(d)
    FT = T <: AbstractFloat ? T : Float64
    rng isa ConstantRNG && return convert(FT, 2 * a)
    return convert(FT, a * exp(randexp(rng, FT) / k))
end

function MeasureBase.testvalue(::Type{T}, d::Pareto) where {T}
    (_, a) = _pareto_ka(d)
    return _convert_realtype(T, 2 * a)
end

function Statistics.mean(d::Pareto)
    (k, a) = _pareto_ka(d)
    T = float(promote_type(typeof(k), typeof(a)))
    return k > one(k) ? T(k * a / (k - one(k))) : T(Inf)
end

function Statistics.var(d::Pareto)
    (k, a) = _pareto_ka(d)
    T = float(promote_type(typeof(k), typeof(a)))
    return k > 2 ? T(a^2 * k / ((k - one(k))^2 * (k - 2))) : T(Inf)
end
Statistics.std(d::Pareto) = sqrt(var(d))

function MeasureBase.smf(d::Pareto, x::Real)
    (k, a) = _pareto_ka(d)
    T = float(promote_type(typeof(k), typeof(a), typeof(x)))
    isnan(x) && return T(NaN)
    x < a && return zero(T)
    isinf(x) && return one(T)
    return convert(T, -expm1(-k * (log(T(x)) - log(T(a)))))
end

function MeasureBase.csmf(d::Pareto, x::Real)
    (k, a) = _pareto_ka(d)
    T = float(promote_type(typeof(k), typeof(a), typeof(x)))
    isnan(x) && return T(NaN)
    x < a && return one(T)
    isinf(x) && return zero(T)
    return convert(T, exp(-k * (log(T(x)) - log(T(a)))))
end

function MeasureBase.invsmf(d::Pareto, p::Real)
    (k, a) = _pareto_ka(d)
    T = float(promote_type(typeof(k), typeof(a), typeof(p)))
    (isnan(p) || p < zero(p) || p > one(p)) && return T(NaN)
    iszero(p) && return convert(T, a)
    isone(p) && return T(Inf)
    return convert(T, a * exp(-log1p(-p) / k))
end

function MeasureBase.invcsmf(d::Pareto, q::Real)
    (k, a) = _pareto_ka(d)
    T = float(promote_type(typeof(k), typeof(a), typeof(q)))
    (isnan(q) || q < zero(q) || q > one(q)) && return T(NaN)
    iszero(q) && return T(Inf)
    isone(q) && return convert(T, a)
    return convert(T, a * exp(-log(q) / k))
end

MeasureBase.preferred_stdmeasure(::Type{<:Pareto}) = MeasureBase.StdExponential

@inline function MeasureBase.transport_to_std(::Type{MeasureBase.StdExponential}, d::Pareto, x)
    (k, a) = _pareto_ka(d)
    MeasureBase._nan_outside(d, x, float(k * (log(_pos(x)) - log(a))))
end

@inline function MeasureBase.transport_from_std(::Type{MeasureBase.StdExponential}, d::Pareto, e)
    (k, a) = _pareto_ka(d)
    MeasureBase._nan_outside(
        MeasureBase.StdExponential(),
        e,
        float(a * exp(_nonneg(e) / k)),
    )
end

###############################################################################
# Lomax(k, σ) — Pareto Type II on [0, ∞), shape k > 0, scale σ > 0 (or rate λ > 0)

@parameterized Lomax(k, σ)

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

@inline _lomax_ks(::Lomax{()}) = (1.0, 1.0)
@inline _lomax_ks(d::Lomax{(:k,)}) = (d.k, one(float(d.k)))
@inline _lomax_ks(d::Lomax{(:k, :σ)}) = (d.k, d.σ)
@inline _lomax_ks(d::Lomax{(:k, :λ)}) = (d.k, inv(d.λ))

MeasureBase.mspace_flatsize(::Type{<:Lomax}) = ()
MeasureBase.mspace_elsize(::Lomax) = ()
MeasureBase.massof(::Lomax) = static(1.0)
MeasureBase.insupportof(::Lomax, x) = _isnonneg_real(x)

@inline function MeasureBase.basemeasure(d::Lomax)
    (k, σ) = _lomax_ks(d)
    weightedmeasure(log(k) - log(σ), LebesgueBase())
end

@inline function MeasureBase.logdensity_def(d::Lomax, x::Real)
    (k, σ) = _lomax_ks(d)
    x == Inf && return oftype(float(k * σ * x), -Inf)
    _x = _nonneg(x)
    return -(k + 1) * log1p(_x / σ)
end
@inline function MeasureBase.logdensity_def(d::Lomax, x)
    (k, σ) = _lomax_ks(d)
    return -(k + 1) * log1p(x / σ)
end

function Base.rand(rng::AbstractRNG, ::Type{T}, d::Lomax) where {T}
    (k, σ) = _lomax_ks(d)
    FT = T <: AbstractFloat ? T : Float64
    rng isa ConstantRNG && return convert(FT, σ)
    return convert(FT, σ * expm1(randexp(rng, FT) / k))
end

function Statistics.mean(d::Lomax)
    (k, σ) = _lomax_ks(d)
    T = float(promote_type(typeof(k), typeof(σ)))
    return k > one(k) ? T(σ / (k - one(k))) : T(Inf)
end

function Statistics.var(d::Lomax)
    (k, σ) = _lomax_ks(d)
    T = float(promote_type(typeof(k), typeof(σ)))
    return k > 2 ? T(σ^2 * k / ((k - one(k))^2 * (k - 2))) : T(Inf)
end
Statistics.std(d::Lomax) = sqrt(var(d))

function MeasureBase.smf(d::Lomax, x::Real)
    (k, σ) = _lomax_ks(d)
    T = float(promote_type(typeof(k), typeof(σ), typeof(x)))
    isnan(x) && return T(NaN)
    x < zero(x) && return zero(T)
    isinf(x) && return one(T)
    return convert(T, -expm1(-k * log1p(x / σ)))
end

function MeasureBase.csmf(d::Lomax, x::Real)
    (k, σ) = _lomax_ks(d)
    T = float(promote_type(typeof(k), typeof(σ), typeof(x)))
    isnan(x) && return T(NaN)
    x < zero(x) && return one(T)
    isinf(x) && return zero(T)
    return convert(T, exp(-k * log1p(x / σ)))
end

function MeasureBase.invsmf(d::Lomax, p::Real)
    (k, σ) = _lomax_ks(d)
    T = float(promote_type(typeof(k), typeof(σ), typeof(p)))
    (isnan(p) || p < zero(p) || p > one(p)) && return T(NaN)
    iszero(p) && return zero(T)
    isone(p) && return T(Inf)
    return convert(T, σ * expm1(-log1p(-p) / k))
end

function MeasureBase.invcsmf(d::Lomax, q::Real)
    (k, σ) = _lomax_ks(d)
    T = float(promote_type(typeof(k), typeof(σ), typeof(q)))
    (isnan(q) || q < zero(q) || q > one(q)) && return T(NaN)
    iszero(q) && return T(Inf)
    isone(q) && return zero(T)
    return convert(T, σ * expm1(-log(q) / k))
end

MeasureBase.preferred_stdmeasure(::Type{<:Lomax}) = MeasureBase.StdExponential

@inline function MeasureBase.transport_to_std(::Type{MeasureBase.StdExponential}, d::Lomax, x)
    (k, σ) = _lomax_ks(d)
    MeasureBase._nan_outside(d, x, float(k * log1p(_nonneg(x) / σ)))
end

@inline function MeasureBase.transport_from_std(::Type{MeasureBase.StdExponential}, d::Lomax, e)
    (k, σ) = _lomax_ks(d)
    MeasureBase._nan_outside(
        MeasureBase.StdExponential(),
        e,
        float(σ * expm1(_nonneg(e) / k)),
    )
end
