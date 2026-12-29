
# Uniform distribution

export Uniform

@parameterized Uniform(a, b)
@kwstruct Uniform()
@kwstruct Uniform(a, b)

###############################################################################
# Standard Uniform

MeasureBase.mspace_flatsize(::Type{<:Uniform}) = ()
MeasureBase.mspace_elsize(::Uniform) = ()
MeasureBase.massof(::Uniform) = static(1.0)

MeasureBase.insupportof(::Uniform{()}) = in𝕀
MeasureBase.insupportof(::Uniform{()}, x) = in𝕀(x)

@inline MeasureBase.basemeasure(::Uniform{()}) = LebesgueBase()

MeasureBase.logdensity_def(d::Uniform{()}, x) = 0.0

Base.rand(rng::AbstractRNG, T::Type, μ::Uniform{()}) = rand(rng, T)

###############################################################################
# Uniform

MeasureBase.proxy(d::Uniform{(:a, :b)}) = affine((μ = d.a, σ = d.b - d.a), Uniform())
@useproxy Uniform{(:a, :b)}
@inline MeasureBase.insupportof(d::Uniform{(:a, :b)}, x::Real) = isfinite(x) && d.a ≤ x ≤ d.b
Base.rand(rng::Random.AbstractRNG, ::Type{T}, μ::Uniform) where {T} = rand(rng, T, proxy(μ))

Statistics.mean(::Uniform{()}) = 0.5
Statistics.var(::Uniform{()}) = 1 / 12
Statistics.std(::Uniform{()}) = sqrt(1 / 12)
Statistics.mean(d::Uniform) = mean(proxy(d))
Statistics.var(d::Uniform) = var(proxy(d))
Statistics.std(d::Uniform) = std(proxy(d))

MeasureBase.smf(::Uniform{()}, x) = smf(StdUniform(), x)
MeasureBase.invsmf(::Uniform{()}, p) = invsmf(StdUniform(), p)
@inline function MeasureBase.invsmf(d::Uniform{(:a, :b)}, p::Real)
    q = invsmf(proxy(d), p)
    d.a ≤ d.b && zero(p) ≤ p ≤ one(p) ? clamp(q, oftype(q, d.a), oftype(q, d.b)) : q
end

distproxy(::Uniform{()}) = Dists.Uniform()
distproxy(d::Uniform{(:a, :b)}) = Dists.Uniform(d.a, d.b)

MeasureBase.preferred_stdmeasure(::Type{<:Uniform}) = MeasureBase.StdUniform
@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdUniform}, d::Uniform{()}, x) =
    MeasureBase._nan_outside(d, x, float(x))
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdUniform}, ::Uniform{()}, u) =
    MeasureBase._nan_outside(MeasureBase.StdUniform(), u, float(u))
@inline function MeasureBase.transport_to_std(
    ::Type{MeasureBase.StdUniform},
    d::Uniform{(:a, :b)},
    x,
)
    MeasureBase._nan_outside(d, x, float((x - d.a) / (d.b - d.a)))
end
@inline function MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdUniform},
    d::Uniform{(:a, :b)},
    u,
)
    y = float(muladd(d.b - d.a, u, d.a))
    clamped = d.a ≤ d.b ? clamp(y, oftype(y, d.a), oftype(y, d.b)) : y
    MeasureBase._nan_outside(MeasureBase.StdUniform(), u, clamped)
end
