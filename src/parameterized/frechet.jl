# Fréchet (Type II extreme value) distribution

export Frechet

@parameterized Frechet(k, σ)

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

@inline _frechet_kms(::Frechet{()}) = (1.0, 0.0, 1.0)
@inline _frechet_kms(d::Frechet{(:k,)}) = (d.k, zero(float(d.k)), one(float(d.k)))
@inline _frechet_kms(d::Frechet{(:k, :σ)}) = (d.k, zero(float(promote_type(typeof(d.k), typeof(d.σ)))), d.σ)
@inline _frechet_kms(d::Frechet{(:k, :λ)}) = (d.k, zero(float(promote_type(typeof(d.k), typeof(d.λ)))), inv(d.λ))
@inline _frechet_kms(d::Frechet{(:k, :μ, :σ)}) = (d.k, d.μ, d.σ)

MeasureBase.mspace_flatsize(::Type{<:Frechet}) = ()
MeasureBase.mspace_elsize(::Frechet) = ()
MeasureBase.massof(::Frechet) = static(1.0)

@inline function MeasureBase.insupportof(d::Frechet, x)
    (_, μ, _) = _frechet_kms(d)
    return x isa Real && isfinite(x) && x > μ
end

@inline function MeasureBase.basemeasure(d::Frechet)
    (k, _, σ) = _frechet_kms(d)
    weightedmeasure(log(k) - log(σ), LebesgueBase())
end

@inline function MeasureBase.logdensity_def(d::Frechet, x::Real)
    (k, μ, σ) = _frechet_kms(d)
    (!isfinite(x) || x - μ == Inf) && return oftype(float(k * (x - μ) / σ), -Inf)
    lz = log(_pos(x - μ)) - log(σ)
    return -(k + 1) * lz - exp(-k * lz)
end
@inline function MeasureBase.logdensity_def(d::Frechet, x)
    (k, μ, σ) = _frechet_kms(d)
    lz = log(x - μ) - log(σ)
    return -(k + 1) * lz - exp(-k * lz)
end

function Base.rand(rng::AbstractRNG, ::Type{T}, d::Frechet) where {T}
    (k, μ, σ) = _frechet_kms(d)
    FT = T <: AbstractFloat ? T : Float64
    rng isa ConstantRNG && return convert(FT, μ + σ)
    return convert(FT, μ + σ * randexp(rng, FT)^(-inv(k)))
end

function MeasureBase.testvalue(::Type{T}, d::Frechet) where {T}
    (_, μ, σ) = _frechet_kms(d)
    return _convert_realtype(T, μ + σ)
end

function Statistics.mean(d::Frechet)
    (k, μ, σ) = _frechet_kms(d)
    T = float(promote_type(typeof(k), typeof(μ), typeof(σ)))
    return k > one(k) ? T(μ + σ * SpecialFunctions.gamma(1 - inv(k))) : T(Inf)
end

function Statistics.var(d::Frechet)
    (k, μ, σ) = _frechet_kms(d)
    T = float(promote_type(typeof(k), typeof(μ), typeof(σ)))
    k > 2 || return T(Inf)
    if _primal_val(k) > 1e6
        ik = inv(T(k))
        # Γ(1 - 2/k) - Γ(1 - 1/k)^2 = (π^2 / 6)/k^2 + (2*ζ(3) + γ*π^2/3)/k^3 + O(k^-4)
        c2 = T(π)^2 / 6
        c3 = 2 * T(1.2020569031595942) + T(Base.MathConstants.eulergamma) * T(π)^2 / 3
        return T(σ^2 * ik^2 * (c2 + c3 * ik))
    end
    g1 = SpecialFunctions.gamma(1 - inv(k))
    g2 = SpecialFunctions.gamma(1 - 2 / k)
    return T(σ^2 * max(zero(g1), g2 - g1^2))
end
Statistics.std(d::Frechet) = sqrt(var(d))

function MeasureBase.smf(d::Frechet, x::Real)
    (k, μ, σ) = _frechet_kms(d)
    T = float(promote_type(typeof(k), typeof(μ), typeof(σ), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ μ && return zero(T)
    (isinf(x) || x - μ == Inf) && return one(T)
    lz = log(T(x - μ)) - log(T(σ))
    return convert(T, exp(-exp(-k * lz)))
end

function MeasureBase.csmf(d::Frechet, x::Real)
    (k, μ, σ) = _frechet_kms(d)
    T = float(promote_type(typeof(k), typeof(μ), typeof(σ), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ μ && return one(T)
    (isinf(x) || x - μ == Inf) && return zero(T)
    lz = log(T(x - μ)) - log(T(σ))
    return convert(T, -expm1(-exp(-k * lz)))
end

function MeasureBase.invsmf(d::Frechet, p::Real)
    (k, μ, σ) = _frechet_kms(d)
    T = float(promote_type(typeof(k), typeof(μ), typeof(σ), typeof(p)))
    (isnan(p) || p < zero(p) || p > one(p)) && return T(NaN)
    iszero(p) && return convert(T, μ)
    isone(p) && return T(Inf)
    return convert(T, μ + σ * (-log(p))^(-inv(k)))
end

function MeasureBase.invcsmf(d::Frechet, q::Real)
    (k, μ, σ) = _frechet_kms(d)
    T = float(promote_type(typeof(k), typeof(μ), typeof(σ), typeof(q)))
    (isnan(q) || q < zero(q) || q > one(q)) && return T(NaN)
    iszero(q) && return T(Inf)
    isone(q) && return convert(T, μ)
    return convert(T, μ + σ * (-log1p(-q))^(-inv(k)))
end

MeasureBase.preferred_stdmeasure(::Type{<:Frechet}) = MeasureBase.StdExponential

@inline function MeasureBase.transport_to_std(::Type{MeasureBase.StdExponential}, d::Frechet, x)
    (k, μ, σ) = _frechet_kms(d)
    val = (x isa Real && x - μ == Inf) ? zero(float(k * (x - μ) / σ)) :
          exp(-k * (log(_pos(x - μ)) - log(σ)))
    MeasureBase._nan_outside(d, x, float(val))
end

@inline function MeasureBase.transport_from_std(::Type{MeasureBase.StdExponential}, d::Frechet, e)
    (k, μ, σ) = _frechet_kms(d)
    fe = float(e)
    T = float(promote_type(typeof(k), typeof(μ), typeof(σ), typeof(fe)))
    (isnan(fe) || fe ≤ zero(fe)) && return T(NaN)
    return convert(T, μ + σ * fe^(-inv(k)))
end
