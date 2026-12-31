# Logistic distribution

export Logistic, HalfLogistic

@parameterized Logistic(μ, σ)

@doc """
    Logistic()
    Logistic(μ, σ)
    Logistic(; kwargs...)

Logistic distribution on `ℝ` with location `μ` (default `0`) and scale `σ > 0`
(or inverse-scale `λ = 1/σ > 0`, default `σ = 1`), having CDF `logistic((x - μ) / σ)`.
Keyword aliases: `location` / `mean` / `mu` → `μ`, `scale` / `sigma` → `σ`, `rate` → `λ`.
""" Logistic

@kwstruct Logistic()
@kwstruct Logistic(μ)
@kwstruct Logistic(σ)
@kwstruct Logistic(μ, σ)
@kwstruct Logistic(λ)
@kwstruct Logistic(μ, λ)

@kwalias Logistic [
    location => μ
    mean     => μ
    mu       => μ
    scale    => σ
    sigma    => σ
    rate     => λ
]

MeasureBase.mspace_flatsize(::Type{<:Logistic}) = ()
MeasureBase.mspace_elsize(::Logistic) = ()
MeasureBase.massof(::Logistic) = static(1.0)
MeasureBase.insupportof(::Logistic, x) = _isfinite_real(x)
MeasureBase.insupportof(::Logistic) = _isfinite_real
MeasureBase.basemeasure(::Logistic{()}) = LebesgueBase()

MeasureBase._symmetric_about_zero(::Logistic{()}) = True()
MeasureBase._symmetric_about_zero(d::Logistic) = MeasureBase._symmetric_about_zero(proxy(d))

for N in AFFINEPARS
    @eval begin
        MeasureBase.proxy(d::Logistic{$N}) = affine(paramsof(d), Logistic())
        @useproxy Logistic{$N}
    end
end

@inline function MeasureBase.logdensity_def(::Logistic{()}, x::Real)
    (isnan(x) || isinf(x)) && return oftype(float(x), -Inf)
    ax = abs(float(x))
    return -ax - 2 * _log1pexp(-ax)
end
@inline MeasureBase.logdensity_def(::Logistic{()}, x) = -x - 2 * _log1pexp(-x)

function Base.rand(rng::AbstractRNG, ::Type{T}, ::Logistic{()}) where {T}
    rng isa ConstantRNG && return zero(T <: AbstractFloat ? T : Float64)
    FT = T <: AbstractFloat ? T : Float64
    u = clamp(rand(rng, FT), eps(FT) / 2, one(FT) - eps(FT) / 2)
    return log(u) - log1p(-u)
end
Base.rand(rng::AbstractRNG, ::Type{T}, d::Logistic) where {T} = rand(rng, T, proxy(d))

@half Logistic
HalfLogistic(σ) = HalfLogistic((σ = σ,))

@doc """
    HalfLogistic()
    HalfLogistic(σ)
    HalfLogistic(; kwargs...)

Half-logistic distribution on `[0, ∞)` constructed as `Half(Logistic(...))`.
""" HalfLogistic

Statistics.mean(::Logistic{()}) = 0.0
Statistics.var(::Logistic{()}) = π^2 / 3
Statistics.std(::Logistic{()}) = π / sqrt(3.0)
Statistics.mean(d::Logistic) = mean(proxy(d))
Statistics.var(d::Logistic) = var(proxy(d))
Statistics.std(d::Logistic) = std(proxy(d))

MeasureBase.smf(::Logistic{()}, x) = logistic(float(x))
MeasureBase.csmf(::Logistic{()}, x) = logistic(-float(x))
MeasureBase.logsmf(::Logistic{()}, x) = -LogExpFunctions.log1pexp(-float(x))
MeasureBase.logcsmf(::Logistic{()}, x) = -LogExpFunctions.log1pexp(x)

function MeasureBase.invsmf(::Logistic{()}, p)
    T = float(typeof(p))
    (isnan(p) || p < zero(p) || p > one(p)) && return T(NaN)
    iszero(p) && return T(-Inf)
    isone(p) && return T(Inf)
    return log(p) - log1p(-p)
end

function MeasureBase.invcsmf(::Logistic{()}, q)
    T = float(typeof(q))
    (isnan(q) || q < zero(q) || q > one(q)) && return T(NaN)
    iszero(q) && return T(Inf)
    isone(q) && return T(-Inf)
    return log1p(-q) - log(q)
end

MeasureBase.preferred_stdmeasure(::Type{<:Logistic}) = MeasureBase.StdLogistic

@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::Logistic{()}, x) =
    MeasureBase._nan_outside(d, x, float(x))
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, ::Logistic{()}, l) =
    float(l)
@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::Logistic, x) =
    MeasureBase.transport_to_std(MeasureBase.StdLogistic, proxy(d), x)
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, d::Logistic, l) =
    MeasureBase.transport_from_std(MeasureBase.StdLogistic, proxy(d), l)
