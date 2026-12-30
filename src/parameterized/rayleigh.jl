# Rayleigh distribution on (0, ∞)

export Rayleigh

@parameterized Rayleigh(σ)

@doc """
    Rayleigh()
    Rayleigh(σ)
    Rayleigh(; kwargs...)

Rayleigh distribution on `(0, ∞)` with scale `σ > 0` (or inverse-scale `λ = 1/σ > 0`,
default `σ = 1`) and density `(x / σ²) exp(-x² / (2 σ²))`.
Keyword aliases: `scale` / `sigma` → `σ`, `rate` → `λ`.
""" Rayleigh

@kwstruct Rayleigh()
@kwstruct Rayleigh(σ)
@kwstruct Rayleigh(λ)

@kwalias Rayleigh [
    scale => σ
    sigma => σ
    rate  => λ
]

@inline _rayleigh_sigma(::Rayleigh{()}) = 1.0
@inline _rayleigh_sigma(d::Rayleigh{(:σ,)}) = d.σ
@inline _rayleigh_sigma(d::Rayleigh{(:λ,)}) = inv(d.λ)

MeasureBase.mspace_flatsize(::Type{<:Rayleigh}) = ()
MeasureBase.mspace_elsize(::Rayleigh) = ()
MeasureBase.massof(::Rayleigh) = static(1.0)
MeasureBase.insupportof(::Rayleigh, x) = _ispos_real(x)

@inline MeasureBase.basemeasure(::Rayleigh{()}) = LebesgueBase()
@inline MeasureBase.basemeasure(d::Rayleigh{(:σ,)}) =
    weightedmeasure(-2 * log(d.σ), LebesgueBase())
@inline MeasureBase.basemeasure(d::Rayleigh{(:λ,)}) =
    weightedmeasure(2 * log(d.λ), LebesgueBase())

@inline function MeasureBase.logdensity_def(d::Rayleigh, x::Real)
    σ = _rayleigh_sigma(d)
    x == Inf && return oftype(float(σ * x), -Inf)
    _x = _pos(x)
    return log(_x) - 0.5 * (_x / σ)^2
end
@inline function MeasureBase.logdensity_def(d::Rayleigh, x)
    σ = _rayleigh_sigma(d)
    return log(x) - 0.5 * (x / σ)^2
end

function Base.rand(rng::AbstractRNG, ::Type{T}, d::Rayleigh) where {T}
    σ = _rayleigh_sigma(d)
    FT = T <: AbstractFloat ? T : Float64
    rng isa ConstantRNG && return convert(FT, σ)
    return convert(FT, σ * sqrt(2 * randexp(rng, FT)))
end

Statistics.mean(d::Rayleigh) = _rayleigh_sigma(d) * sqrt(π / 2)
Statistics.var(d::Rayleigh) = ((4 - π) / 2) * _rayleigh_sigma(d)^2
Statistics.std(d::Rayleigh) = sqrt(var(d))

function MeasureBase.smf(d::Rayleigh, x::Real)
    σ = _rayleigh_sigma(d)
    T = float(promote_type(typeof(σ), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ zero(x) && return zero(T)
    isinf(x) && return one(T)
    return convert(T, -expm1(-0.5 * (x / σ)^2))
end

function MeasureBase.csmf(d::Rayleigh, x::Real)
    σ = _rayleigh_sigma(d)
    T = float(promote_type(typeof(σ), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ zero(x) && return one(T)
    isinf(x) && return zero(T)
    return convert(T, exp(-0.5 * (x / σ)^2))
end

function MeasureBase.invsmf(d::Rayleigh, p::Real)
    σ = _rayleigh_sigma(d)
    T = float(promote_type(typeof(σ), typeof(p)))
    (isnan(p) || p < zero(p) || p > one(p)) && return T(NaN)
    iszero(p) && return zero(T)
    isone(p) && return T(Inf)
    return convert(T, σ * sqrt(-2 * log1p(-p)))
end

function MeasureBase.invcsmf(d::Rayleigh, q::Real)
    σ = _rayleigh_sigma(d)
    T = float(promote_type(typeof(σ), typeof(q)))
    (isnan(q) || q < zero(q) || q > one(q)) && return T(NaN)
    iszero(q) && return T(Inf)
    isone(q) && return zero(T)
    return convert(T, σ * sqrt(-2 * log(q)))
end

MeasureBase.preferred_stdmeasure(::Type{<:Rayleigh}) = MeasureBase.StdExponential

@inline function MeasureBase.transport_to_std(::Type{MeasureBase.StdExponential}, d::Rayleigh, x)
    σ = _rayleigh_sigma(d)
    MeasureBase._nan_outside(d, x, float(0.5 * (_pos(x) / σ)^2))
end

@inline function MeasureBase.transport_from_std(::Type{MeasureBase.StdExponential}, d::Rayleigh, e)
    σ = _rayleigh_sigma(d)
    fe = float(e)
    T = float(promote_type(typeof(σ), typeof(fe)))
    (isnan(fe) || fe ≤ zero(fe)) && return T(NaN)
    return convert(T, σ * sqrt(2 * fe))
end
