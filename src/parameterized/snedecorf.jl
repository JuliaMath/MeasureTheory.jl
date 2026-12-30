
# Snedecor's F distribution

export SnedecorF

@parameterized SnedecorF(ν1, ν2)

@kwstruct SnedecorF(ν1, ν2)

@kwalias SnedecorF [
    df1 => ν1
    nu1 => ν1
    df2 => ν2
    nu2 => ν2
]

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

function Statistics.mean(d::SnedecorF{(:ν1, :ν2)})
    T = float(promote_type(typeof(d.ν1), typeof(d.ν2)))
    ν2 = T(d.ν2)
    return ν2 > 2 ? ν2 / (ν2 - 2) : T(NaN)
end

function Statistics.var(d::SnedecorF{(:ν1, :ν2)})
    T = float(promote_type(typeof(d.ν1), typeof(d.ν2)))
    ν1, ν2 = T(d.ν1), T(d.ν2)
    return ν2 > 4 ? 2 * ν2^2 * (ν1 + ν2 - 2) / (ν1 * (ν2 - 2)^2 * (ν2 - 4)) : T(NaN)
end
Statistics.std(d::SnedecorF) = sqrt(var(d))

function MeasureBase.smf(d::SnedecorF{(:ν1, :ν2)}, x::Real)
    T = float(promote_type(typeof(d.ν1), typeof(d.ν2), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ zero(x) && return zero(T)
    return convert(T, StatsFuns.fdistcdf(d.ν1, d.ν2, x))
end

function MeasureBase.csmf(d::SnedecorF{(:ν1, :ν2)}, x::Real)
    T = float(promote_type(typeof(d.ν1), typeof(d.ν2), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ zero(x) && return one(T)
    return convert(T, StatsFuns.fdistccdf(d.ν1, d.ν2, x))
end

MeasureBase.invsmf(d::SnedecorF{(:ν1, :ν2)}, p::Real) = StatsFuns.fdistinvcdf(d.ν1, d.ν2, p)
MeasureBase.invcsmf(d::SnedecorF{(:ν1, :ν2)}, q::Real) = StatsFuns.fdistinvccdf(d.ν1, d.ν2, q)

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
