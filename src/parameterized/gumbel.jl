# Gumbel distribution

export Gumbel

@parameterized Gumbel(μ, β)

@doc """
    Gumbel()
    Gumbel(μ, β)
    Gumbel(; kwargs...)

Gumbel (Type-I extreme value) distribution on `ℝ` with standard log-density
`-x - exp(-x)` (`Gumbel()`) and optional location `μ` and scale `β > 0`
parameterizations `(μ,)`, `(β,)`, or `(μ, β)`.
""" Gumbel

MeasureBase.basemeasure(::Gumbel{()}) = LebesgueBase()

@kwstruct Gumbel()

@kwstruct Gumbel(μ)

@kwstruct Gumbel(β)

@kwstruct Gumbel(μ, β)

MeasureBase.mspace_flatsize(::Type{<:Gumbel}) = ()
MeasureBase.mspace_elsize(::Gumbel) = ()
MeasureBase.massof(::Gumbel) = static(1.0)

Statistics.mean(::Gumbel{()}) = Float64(Base.MathConstants.eulergamma)
Statistics.var(::Gumbel{()}) = π^2 / 6
Statistics.std(::Gumbel{()}) = π / sqrt(6.0)
Statistics.mean(d::Gumbel) = mean(proxy(d))
Statistics.var(d::Gumbel) = var(proxy(d))
Statistics.std(d::Gumbel) = std(proxy(d))

# map affine names to those more common for Gumbel
for N in [(:μ,), (:σ,), (:μ, :σ)]
    G = tuple(replace(collect(N), :σ => :β)...)
    @eval begin
        MeasureBase.proxy(d::Gumbel{$G}) = affine(NamedTuple{$N}(values(paramsof(d))), Gumbel())
        @useproxy Gumbel{$G}
    end
end

@inline function MeasureBase.logdensity_def(d::Gumbel{()}, x::Real)
    fx = float(x)
    isfinite(fx) || return oftype(fx, -Inf)
    return -exp(-fx) - fx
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
    exp(-exp(-float(x)))
end

function MeasureBase.invsmf(::Gumbel{()}, p)
    T = float(typeof(p))
    (isnan(p) || p < zero(p) || p > one(p)) && return T(NaN)
    iszero(p) && return T(-Inf)
    isone(p) && return T(Inf)
    -log(-log(p))
end

MeasureBase.preferred_stdmeasure(::Type{<:Gumbel}) = MeasureBase.StdExponential

@inline function MeasureBase.transport_to_std(::Type{MeasureBase.StdExponential}, d::Gumbel{()}, x)
    fx = float(x)
    T = float(MeasureBase._logd_realtype(typeof(fx)))
    e = min(exp(-ifelse(isfinite(fx), fx, zero(fx))), floatmax(T))
    MeasureBase._nan_outside(d, x, e)
end

@inline function MeasureBase.transport_from_std(::Type{MeasureBase.StdExponential}, ::Gumbel{()}, z)
    fz = float(z)
    MeasureBase._nan_outside(
        MeasureBase.StdExponential(),
        z,
        -log(MeasureBase._positive_prob(abs(fz))),
    )
end

@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdExponential}, d::Gumbel, x) =
    MeasureBase.transport_to_std(MeasureBase.StdExponential, proxy(d), x)
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdExponential}, d::Gumbel, z) =
    MeasureBase.transport_from_std(MeasureBase.StdExponential, proxy(d), z)
