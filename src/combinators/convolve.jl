export Convolution, convolve

"""
    Convolution(μ, ν)

Fallback measure representing the distribution of `X + Y` for independent
`X ~ μ` and `Y ~ ν` (supporting sampling, `testvalue`, `massof`, and moments).
Prefer calling [`convolve`](@ref)`(μ, ν)`, which simplifies algebraically for
closed-form families before falling back to `Convolution(μ, ν)`.
"""
struct Convolution{M,N} <: AbstractMeasure
    μ::M
    ν::N
end

"""
    convolve(μ, ν)

Construct the convolution of measures `μ` and `ν` (the distribution of `X + Y`
for independent `X ~ μ` and `Y ~ ν`).

Closed-form algebraic simplifications are provided for `Dirac`, `Normal`,
`MvNormal`, `CompoundNormal` (of matching dimension), `ChiSq`, `Poisson`,
`Skellam`, common-scale/rate `Gamma` & `Exponential`, common-probability
`Binomial` & `Bernoulli`, and common-ratio `NegativeBinomial` & `Geometric`;
other pairs return [`Convolution`](@ref)`(μ, ν)`.
"""
convolve(μ, ν) = Convolution(μ, ν)

function Base.rand(rng::AbstractRNG, ::Type{T}, d::Convolution) where {T}
    x = rand(rng, T, d.μ)
    y = rand(rng, T, d.ν)
    return x + y
end

Base.:(==)(a::Convolution, b::Convolution) = a.μ == b.μ && a.ν == b.ν
Base.isequal(a::Convolution, b::Convolution) = isequal(a.μ, b.μ) && isequal(a.ν, b.ν)

@inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, d::Convolution)
    T = MeasureBase.get_precision(ctx)
    _convert_realtype(T, rand(ctx, d.μ) + rand(ctx, d.ν))
end

function MeasureBase.testvalue(::Type{T}, d::Convolution) where {T}
    _convert_realtype(T, testvalue(T, d.μ) + testvalue(T, d.ν))
end
MeasureBase.massof(d::Convolution) = massof(d.μ) * massof(d.ν)
MeasureBase.mspace_flatsize(d::Convolution) = mspace_flatsize(d.μ)
MeasureBase.mspace_elsize(d::Convolution) = mspace_elsize(d.μ)
MeasureBase.mspace_ndims(::Type{Convolution{M,N}}) where {M,N} = mspace_ndims(M)
MeasureBase.stream_ndims(::Type{Convolution{M,N}}) where {M,N} = MeasureBase.stream_ndims(M)

Statistics.mean(d::Convolution) = mean(d.μ) + mean(d.ν)
Statistics.var(d::Convolution) = var(d.μ) + var(d.ν)
Statistics.std(d::Convolution) = hypot.(std(d.μ), std(d.ν))
Statistics.cov(d::Convolution) = cov(d.μ) + cov(d.ν)

convolve(a::Dirac, b::Dirac) = Dirac(a.x + b.x)
convolve(a::Dirac, ν::AbstractMeasure) = affine((μ = a.x,), ν)
convolve(μ::AbstractMeasure, b::Dirac) = affine((μ = b.x,), μ)
