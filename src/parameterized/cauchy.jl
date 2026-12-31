
# Cauchy distribution

export Cauchy, HalfCauchy

@parameterized Cauchy(μ, σ)

@doc """
    Cauchy()
    Cauchy(μ, σ)
    Cauchy(; kwargs...)

Cauchy distribution on `ℝ` with standard density `1 / (π (1 + x²))` and optional
affine parameterizations `(μ,)`, `(σ,)`, `(μ, σ)`, `(λ,)`, or `(μ, λ)`.
""" Cauchy

@kwstruct Cauchy()
@kwstruct Cauchy(μ)
@kwstruct Cauchy(σ)
@kwstruct Cauchy(μ, σ)
@kwstruct Cauchy(λ)
@kwstruct Cauchy(μ, λ)

MeasureBase.logdensity_def(d::Cauchy, x) = logdensity_def(proxy(d), x)

MeasureBase.basemeasure(d::Cauchy) = WeightedMeasure(static(-logπ), LebesgueBase())
MeasureBase.massof(::Cauchy) = static(1.0)
MeasureBase.mspace_flatsize(::Type{<:Cauchy}) = ()
MeasureBase.mspace_elsize(::Cauchy) = ()
MeasureBase._symmetric_about_zero(::Cauchy{()}) = True()
MeasureBase._symmetric_about_zero(d::Cauchy) = MeasureBase._symmetric_about_zero(proxy(d))

# @affinepars Cauchy

@inline function MeasureBase.logdensity_def(d::Cauchy{()}, x)
    return -log1p(abs2(float(x)))
end

Base.rand(rng::AbstractRNG, ::Type{T}, μ::Cauchy{()}) where {T} = randn(rng, T) / randn(rng, T)

Base.rand(::ConstantRNG, ::Type{T}, ::Cauchy{()}) where {T} = zero(T)

for N in AFFINEPARS
    @eval begin
        MeasureBase.proxy(d::Cauchy{$N}) = affine(paramsof(d), Cauchy())
        @useproxy Cauchy{$N}
        function Base.rand(rng::AbstractRNG, ::Type{T}, d::Cauchy{$N}) where {T}
            rand(rng, T, affine(paramsof(d), Cauchy()))
        end
    end
end

@half Cauchy

HalfCauchy(σ) = HalfCauchy(σ = σ)

@doc """
    HalfCauchy()
    HalfCauchy(σ)
    HalfCauchy(; kwargs...)

Half-Cauchy distribution on `[0, ∞)` constructed as `Half(Cauchy(...))`, commonly
used as a weakly informative prior for scale parameters.
""" HalfCauchy

Base.rand(::ConstantRNG, ::Type{T}, μ::Half{<:Cauchy}) where {T} = one(T)

MeasureBase.insupportof(::Cauchy, x) = _isfinite_real(x)

function MeasureBase.smf(::Cauchy{()}, x)
    invπ * atan(x) + 0.5
end

MeasureBase.csmf(::Cauchy{()}, x) = invπ * atan(one(float(x)), float(x))

function MeasureBase.invcsmf(::Cauchy{()}, q)
    MeasureBase._nan_outside(MeasureBase.StdUniform(), q, cospi(q) / sinpi(q))
end

function MeasureBase.invsmf(::Cauchy{()}, p)
    MeasureBase._nan_outside(MeasureBase.StdUniform(), p, tan(π * (p - 0.5)))
end

MeasureBase.preferred_stdmeasure(::Type{<:Cauchy}) = MeasureBase.StdLogistic

@inline function MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::Cauchy{()}, x)
    z = float(x)
    zf = ifelse(isfinite(z), z, zero(z))
    p = atan(one(zf), -zf) * invπ
    q = atan(one(zf), zf) * invπ
    l = log(MeasureBase._positive_prob(p)) - log(MeasureBase._positive_prob(q))
    MeasureBase._nan_outside(d, x, l)
end

@inline function MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, ::Cauchy{()}, l)
    fl = float(l)
    p, q = logistic(fl), logistic(-fl)
    lower = p < q
    r = MeasureBase._unit_interior(ifelse(lower, p, q))
    t = cospi(r) / sinpi(r)
    ifelse(isnan(fl), oftype(t, NaN), ifelse(lower, -t, t))
end

@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::Cauchy, x) =
    MeasureBase.transport_to_std(MeasureBase.StdLogistic, proxy(d), x)
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, d::Cauchy, l) =
    MeasureBase.transport_from_std(MeasureBase.StdLogistic, proxy(d), l)
