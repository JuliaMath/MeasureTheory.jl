
# InverseGamma distribution

export InverseGamma

@parameterized InverseGamma(shape)

@kwstruct InverseGamma(shape)

@kwstruct InverseGamma(shape, σ)

MeasureBase.mspace_flatsize(::Type{<:InverseGamma}) = ()
MeasureBase.mspace_elsize(::InverseGamma) = ()
MeasureBase.massof(::InverseGamma) = static(1.0)
MeasureBase.insupportof(::InverseGamma{(:shape,)}, x) = _ispos_real(x)

MeasureBase.basemeasure(::InverseGamma) = LebesgueBase()

@inline function MeasureBase.logdensity_def(μ::InverseGamma{(:shape,)}, x)
    α = μ.shape
    x isa Real && x == Inf && return oftype(float(α * x), -Inf)
    _x = _pos(x)

    -loggamma(α) - (α + 1) * log(_x) - inv(_x)
end

function Base.rand(rng::AbstractRNG, T::Type, μ::InverseGamma{(:shape,)})
    _dist_rand(rng, T, Dists.InverseGamma(μ.shape, one(μ.shape)))
end

InverseGamma(shape, σ) = InverseGamma((shape = shape, σ = σ))

MeasureBase.proxy(d::InverseGamma{(:shape, :σ)}) = affine((σ = d.σ,), InverseGamma(d.shape))

function Base.rand(rng::AbstractRNG, T::Type, d::InverseGamma{(:shape, :σ)})
    rand(rng, T, proxy(d))
end

@useproxy InverseGamma{(:shape, :σ)}

distproxy(d::InverseGamma{(:shape,)}) = Dists.InverseGamma(d.shape, one(d.shape))
distproxy(d::InverseGamma{(:shape, :σ)}) = Dists.InverseGamma(d.shape, d.σ)

MeasureBase.preferred_stdmeasure(::Type{<:InverseGamma}) = MeasureBase.StdLogistic

@inline function MeasureBase.transport_to_std(
    ::Type{MeasureBase.StdLogistic},
    d::InverseGamma{(:shape,)},
    x,
)
    MeasureBase.transport_to_std(
        MeasureBase.StdLogistic,
        Dists.InverseGamma(d.shape, one(d.shape); check_args = false),
        x,
    )
end
@inline function MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdLogistic},
    d::InverseGamma{(:shape,)},
    l,
)
    MeasureBase.transport_from_std(
        MeasureBase.StdLogistic,
        Dists.InverseGamma(d.shape, one(d.shape); check_args = false),
        l,
    )
end

@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::InverseGamma, x) =
    MeasureBase.transport_to_std(MeasureBase.StdLogistic, proxy(d), x)
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, d::InverseGamma, l) =
    MeasureBase.transport_from_std(MeasureBase.StdLogistic, proxy(d), l)
