
# Snedecor's F distribution

export SnedecorF

@parameterized SnedecorF(ν1, ν2)

@kwstruct SnedecorF(ν1, ν2)

@inline function MeasureBase.logdensity_def(d::SnedecorF{(:ν1, :ν2)}, y)
    ν1, ν2 = d.ν1, d.ν2
    _y = _pos(y)
    ν1ν2 = ν1 / ν2
    p = ν1ν2 * _y
    log1p_p = p isa Real && isinf(p) ? log(ν1ν2) + log(_y) : log1p(p)
    val = (_xlogy(ν1, ν1ν2) + _xlogy(ν1 - 2, _y) - (ν1 + ν2) * log1p_p) / 2
    return val
end

@inline function MeasureBase.basemeasure(d::SnedecorF{(:ν1, :ν2)})
    ℓ = -logbeta(d.ν1 / 2, d.ν2 / 2)
    weightedmeasure(ℓ, LebesgueBase())
end

MeasureBase.mspace_flatsize(::Type{<:SnedecorF}) = ()
MeasureBase.mspace_elsize(::SnedecorF) = ()
MeasureBase.massof(::SnedecorF) = static(1.0)

Base.rand(rng::AbstractRNG, T::Type, d::SnedecorF) = _dist_rand(rng, T, distproxy(d))

distproxy(d::SnedecorF{(:ν1, :ν2)}) = Dists.FDist(d.ν1, d.ν2)

MeasureBase.insupportof(::SnedecorF, x) = _ispos_real(x)

# cdf(d::SnedecorF, x) = StatsFuns.fdistcdf(d.ν1, d.ν2, x)
# ccdf(d::SnedecorF, x) = StatsFuns.fdistccdf(d.ν1, d.ν2, x)

MeasureBase.preferred_stdmeasure(::Type{<:SnedecorF}) = MeasureBase.StdLogistic

@inline function MeasureBase.transport_to_std(
    ::Type{MeasureBase.StdLogistic},
    d::SnedecorF{(:ν1, :ν2)},
    x,
)
    MeasureBase.transport_to_std(
        MeasureBase.StdLogistic,
        Dists.FDist(d.ν1, d.ν2; check_args = false),
        x,
    )
end
@inline function MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdLogistic},
    d::SnedecorF{(:ν1, :ν2)},
    l,
)
    MeasureBase.transport_from_std(
        MeasureBase.StdLogistic,
        Dists.FDist(d.ν1, d.ν2; check_args = false),
        l,
    )
end
