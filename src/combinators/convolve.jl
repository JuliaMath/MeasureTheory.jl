export Convolution, convolve

"""
    Convolution(μ, ν)

The sum of independent draws from `μ` and `ν`, if there's no formula for its density. You can draw from it, and get its
mean and variance. Use [`convolve`](@ref) to create one, since it knows many sums that have a formula.
"""
struct Convolution{M,N} <: AbstractMeasure
    μ::M
    ν::N
end

Pretty.tile(d::Convolution) = Pretty.list_layout([Pretty.tile(d.μ), Pretty.tile(d.ν)]; prefix = :Convolution)

"""
    convolve(μ, ν)

The measure of the sum of two independent draws from `μ` and `ν`. If there's a formula, the result is one of the known
families, or a shifted measure if one of the two is a `Dirac`. Otherwise, it's a [`Convolution`](@ref), which has no
density.

```jldoctest
julia> convolve(Normal(1.0, 3.0), Normal(2.0, 4.0))
Normal(μ = 3.0, σ = 5.0)

julia> convolve(Poisson(2.0), Poisson(3.5))
Poisson(λ = 5.5,)
```

There are formulas for sums within these groups: `Normal`; `MvNormal`; `CompoundNormal` of the same length; `ChiSq`;
`Poisson` and `Skellam`; `Gamma` and `Exponential` with the same scale; `Binomial` and `Bernoulli` with the same
probability; `NegativeBinomial` and `Geometric` with the same probability.
"""
convolve(μ, ν) = Convolution(μ, ν)

Base.:(==)(a::Convolution, b::Convolution) = a.μ == b.μ && a.ν == b.ν
Base.isequal(a::Convolution, b::Convolution) = isequal(a.μ, b.μ) && isequal(a.ν, b.ν)

@inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, d::Convolution)
    T = MeasureBase.get_precision(ctx)
    _convert_realtype(T, rand(ctx, d.μ) + rand(ctx, d.ν))
end

MeasureBase.logdensity_def(d::Convolution, x) = _throw_no_convolution_density(d)
MeasureBase.logdensityof_impl(d::Convolution, x) = _throw_no_convolution_density(d)
MeasureBase.basemeasure(d::Convolution) = _throw_no_convolution_density(d)
@noinline _throw_no_convolution_density(d) = throw(
    ArgumentError(
        "a `Convolution` has no density here. `convolve` finds one if it knows a closed form, " *
        "but not for $(nameof(typeof(d.μ))) and $(nameof(typeof(d.ν)))",
    ),
)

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
