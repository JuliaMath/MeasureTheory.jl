
# Snedecor's F distribution

export SnedecorF

@parameterized SnedecorF(ν1, ν2)

@kwstruct SnedecorF(ν1, ν2)

@inline function MeasureBase.logdensity_def(d::SnedecorF{(:ν1, :ν2)}, y)
    ν1, ν2 = d.ν1, d.ν2
    _y = _pos(y)
    ν1ν2 = ν1 / ν2
    val = (_xlogy(ν1, ν1ν2) + _xlogy(ν1 - 2, _y) - _xlogy(ν1 + ν2, 1 + ν1ν2 * _y)) / 2
    return val
end

@inline function MeasureBase.basemeasure(d::SnedecorF{(:ν1, :ν2)})
    ℓ = -logbeta(d.ν1 / 2, d.ν2 / 2)
    weightedmeasure(ℓ, LebesgueBase())
end

MeasureBase.mspace_flatsize(::Type{<:SnedecorF}) = ()
MeasureBase.mspace_elsize(::Type{<:SnedecorF}) = ()
MeasureBase.massof(::SnedecorF) = static(1.0)

Base.rand(rng::AbstractRNG, T::Type, d::SnedecorF) = _dist_rand(rng, T, proxy(d))

MeasureBase.proxy(d::SnedecorF{(:ν1, :ν2)}) = Dists.FDist(d.ν1, d.ν2)

MeasureBase.insupportof(::SnedecorF, x) = _ispos_real(x)

# cdf(d::SnedecorF, x) = StatsFuns.fdistcdf(d.ν1, d.ν2, x)
# ccdf(d::SnedecorF, x) = StatsFuns.fdistccdf(d.ν1, d.ν2, x)
