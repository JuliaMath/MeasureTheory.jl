
# InverseGamma distribution

export InverseGamma

@parameterized InverseGamma(shape)

@kwstruct InverseGamma(shape)

@kwstruct InverseGamma(shape, σ)

MeasureBase.mspace_flatsize(::Type{<:InverseGamma}) = ()
MeasureBase.mspace_elsize(::Type{<:InverseGamma}) = ()
massof(::InverseGamma) = static(1.0)
insupportof(::InverseGamma{(:shape,)}, x) = _ispos_real(x)

basemeasure(::InverseGamma) = LebesgueBase()

@inline function logdensity_def(μ::InverseGamma{(:shape,)}, x)
    α = μ.shape
    xinv = inv(_pos(x))

    -loggamma(α) + _xlogy(α + 1, xinv) - xinv
end

function Base.rand(rng::AbstractRNG, T::Type, μ::InverseGamma{(:shape,)})
    _dist_rand(rng, T, Dists.InverseGamma(μ.shape, one(μ.shape)))
end

InverseGamma(shape, σ) = InverseGamma((shape = shape, σ = σ))

proxy(d::InverseGamma{(:shape, :σ)}) = affine((σ = d.σ,), InverseGamma(d.shape))

function Base.rand(rng::AbstractRNG, T::Type, d::InverseGamma{(:shape, :σ)})
    rand(rng, T, proxy(d))
end

@useproxy InverseGamma{(:shape, :σ)}
