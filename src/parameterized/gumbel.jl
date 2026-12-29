# Gumbel distribution

export Gumbel

@parameterized Gumbel(μ, β)

MeasureBase.basemeasure(::Gumbel{()}) = LebesgueBase()

@kwstruct Gumbel()

@kwstruct Gumbel(β)

@kwstruct Gumbel(μ, β)

MeasureBase.mspace_flatsize(::Type{<:Gumbel}) = ()
MeasureBase.mspace_elsize(::Gumbel) = ()
MeasureBase.massof(::Gumbel) = static(1.0)

# map affine names to those more common for Gumbel
for N in [(:μ,), (:σ,), (:μ, :σ)]
    G = tuple(replace(collect(N), :σ => :β)...)
    @eval begin
        MeasureBase.proxy(d::Gumbel{$G}) = affine(NamedTuple{$N}(values(paramsof(d))), Gumbel())
        MeasureBase.logdensity_def(d::Gumbel{$G}, x) = logdensity_def(proxy(d), x)
        MeasureBase.basemeasure(d::Gumbel{$G}) = basemeasure(proxy(d))
    end
end

@inline function MeasureBase.logdensity_def(d::Gumbel{()}, x::Real)
    (isnan(x) || isinf(x)) && return oftype(float(x), -Inf)
    return -exp(-x) - x
end
@inline MeasureBase.logdensity_def(d::Gumbel{()}, x) = -exp(-x) - x

import Base

function Base.rand(rng::AbstractRNG, ::Type{T}, d::Gumbel{()}) where {T}
    u = rand(rng, T)
    -log(-log(u))
end

Base.rand(rng::AbstractRNG, ::Type{T}, d::Gumbel) where {T} = rand(rng, T, proxy(d))

MeasureBase.insupportof(::Gumbel, x) = _isfinite_real(x)

MeasureBase.proxy(::Gumbel{()}) = Dists.Gumbel()
