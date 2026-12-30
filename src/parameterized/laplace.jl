
# Laplace distribution

export Laplace, HalfLaplace

@parameterized Laplace(μ, σ)

@doc """
    Laplace()
    Laplace(μ, σ)
    Laplace(; kwargs...)

Laplace (double-exponential) distribution on `ℝ` with standard density
`exp(-|x|) / 2` (`Laplace()`) and optional affine parameterizations `(μ,)`,
`(σ,)`, `(μ, σ)`, `(λ,)`, or `(μ, λ)`, where `σ > 0` is the scale parameter
(`exp(-|x - μ| / σ) / (2σ)`, so `Var(X) = 2σ²`) and `λ = 1/σ > 0` is the rate.
""" Laplace

@kwstruct Laplace()
@kwstruct Laplace(μ)
@kwstruct Laplace(σ)
@kwstruct Laplace(μ, σ)
@kwstruct Laplace(λ)
@kwstruct Laplace(μ, λ)

Statistics.mean(::Laplace{()}) = 0.0
Statistics.var(::Laplace{()}) = 2.0
Statistics.std(::Laplace{()}) = sqrt(2.0)
Statistics.mean(d::Laplace) = mean(proxy(d))
Statistics.var(d::Laplace) = var(proxy(d))
Statistics.std(d::Laplace) = std(proxy(d))

@half Laplace
HalfLaplace(σ) = HalfLaplace((σ = σ,))

@doc """
    HalfLaplace()
    HalfLaplace(σ)
    HalfLaplace(; kwargs...)

Half-Laplace distribution on `[0, ∞)` constructed as `Half(Laplace(...))`
(equivalent to an [`Exponential`](@ref) distribution with scale `σ` or rate `λ`).
""" HalfLaplace

MeasureBase.mspace_flatsize(::Type{<:Laplace}) = ()
MeasureBase.mspace_elsize(::Laplace) = ()
MeasureBase.massof(::Laplace) = static(1.0)
MeasureBase._symmetric_about_zero(::Laplace{()}) = True()
MeasureBase._symmetric_about_zero(d::Laplace) = MeasureBase._symmetric_about_zero(proxy(d))

for N in AFFINEPARS
    @eval begin
        MeasureBase.proxy(d::Laplace{$N}) = affine(paramsof(d), Laplace())
        @useproxy Laplace{$N}
    end
end

MeasureBase.insupportof(::Laplace, x) = _isfinite_real(x)

@inline function MeasureBase.logdensity_def(d::Laplace{()}, x)
    return -abs(x)
end

MeasureBase.basemeasure(::Laplace{()}) = WeightedMeasure(static(-logtwo), LebesgueBase())

# @affinepars Laplace

function Base.rand(rng::AbstractRNG, ::Type{T}, μ::Laplace{()}) where {T}
    sign = rand(rng, Bool)
    absx = randexp(rng, T)
    sign == true ? absx : -absx
end

Base.rand(rng::AbstractRNG, ::Type{T}, μ::Laplace) where {T} = Base.rand(rng, T, proxy(μ))

function MeasureBase.smf(::Laplace{()}, x)
    T = float(typeof(x))
    isnan(x) && return T(NaN)
    x < zero(x) ? T(0.5) * exp(x) : one(T) - T(0.5) * exp(-x)
end

function MeasureBase.csmf(::Laplace{()}, x)
    T = float(typeof(x))
    isnan(x) && return T(NaN)
    x > zero(x) ? T(0.5) * exp(-x) : one(T) - T(0.5) * exp(x)
end

function MeasureBase.invsmf(::Laplace{()}, p)
    T = float(typeof(p))
    (isnan(p) || p < zero(p) || p > one(p)) && return T(NaN)
    p ≤ T(0.5) ? log(2 * p) : -log(2 * (one(T) - p))
end

function MeasureBase.invcsmf(::Laplace{()}, q)
    T = float(typeof(q))
    (isnan(q) || q < zero(q) || q > one(q)) && return T(NaN)
    q ≤ T(0.5) ? -log(2 * q) : log(2 * (one(T) - q))
end

MeasureBase.preferred_stdmeasure(::Type{<:Laplace}) = MeasureBase.StdLogistic

@inline function MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::Laplace{()}, x)
    z = float(x)
    a = ifelse(isfinite(z), abs(z), zero(z))
    g = ifelse(
        a < one(a),
        log1p(2 * expm1(min(a, one(a)))),
        a + float(logtwo) + log1p(-exp(-a) / 2),
    )
    MeasureBase._nan_outside(d, x, ifelse(z < zero(z), -g, g))
end

@inline function MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, ::Laplace{()}, l)
    fl = float(l)
    b = abs(fl)
    a = ifelse(
        b < one(b),
        log1p(expm1(min(b, one(b))) / 2),
        LogExpFunctions.log1pexp(b) - float(logtwo),
    )
    ifelse(isnan(fl), oftype(a, NaN), ifelse(fl < zero(fl), -a, a))
end

@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::Laplace, x) =
    MeasureBase.transport_to_std(MeasureBase.StdLogistic, proxy(d), x)
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, d::Laplace, l) =
    MeasureBase.transport_from_std(MeasureBase.StdLogistic, proxy(d), l)
