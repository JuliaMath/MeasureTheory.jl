# Gumbel distribution

export Gumbel

@parameterized Gumbel(μ, β)

MeasureBase.basemeasure(::Gumbel{()}) = LebesgueBase()

@kwstruct Gumbel()

@kwstruct Gumbel(μ)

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
        @useproxy Gumbel{$G}
    end
end

@inline function MeasureBase.logdensity_def(d::Gumbel{()}, x::Real)
    (isnan(x) || isinf(x)) && return oftype(float(x), -Inf)
    return -exp(-x) - x
end
@inline MeasureBase.logdensity_def(d::Gumbel{()}, x) = -exp(-x) - x

import Base

function Base.rand(rng::AbstractRNG, ::Type{T}, d::Gumbel{()}) where {T}
    FT = T <: AbstractFloat ? T : Float64
    -log(randexp(rng, FT))
end

Base.rand(rng::AbstractRNG, ::Type{T}, d::Gumbel) where {T} = rand(rng, T, proxy(d))

MeasureBase.insupportof(::Gumbel, x) = _isfinite_real(x)

function MeasureBase.smf(::Gumbel{()}, x)
    T = float(typeof(x))
    isnan(x) && return T(NaN)
    exp(-exp(-x))
end

function MeasureBase.invsmf(::Gumbel{()}, p)
    T = float(typeof(p))
    (isnan(p) || p < zero(p) || p > one(p)) && return T(NaN)
    iszero(p) && return T(-Inf)
    isone(p) && return T(Inf)
    -log(-log(p))
end

distproxy(::Gumbel{()}) = Dists.Gumbel()
