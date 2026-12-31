# Snedecor's F distribution

export SnedecorF

@parameterized SnedecorF(ν1, ν2)

@doc """
    SnedecorF(ν1, ν2)
    SnedecorF(; ν1, ν2)

Snedecor's ``F``-distribution on `(0, ∞)` with numerator and denominator degrees
of freedom `ν1 > 0` and `ν2 > 0`.
Keyword aliases: `df1` / `nu1` → `ν1`, `df2` / `nu2` → `ν2`.
""" SnedecorF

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
    return (_xlogy(ν1, ν1ν2) + _xlogy(ν1 - 2, _y) - (ν1 + ν2) * log1p_p) / 2
end

@inline function MeasureBase.basemeasure(d::SnedecorF{(:ν1, :ν2)})
    ℓ = -logbeta(d.ν1 / 2, d.ν2 / 2)
    weightedmeasure(ℓ, LebesgueBase())
end

MeasureBase.mspace_flatsize(::Type{<:SnedecorF}) = ()
MeasureBase.mspace_elsize(::SnedecorF) = ()
MeasureBase.massof(::SnedecorF) = static(1.0)

Base.rand(rng::AbstractRNG, ::Type{T}, d::SnedecorF) where {T} = _rand_fdist(rng, T, d.ν1, d.ν2)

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
    _primal_val(x) <= 0 && return zero(T)
    isinf(_primal_val(x)) && return one(T)
    return convert(T, first(_betaratio_tails(d.ν1 / 2, d.ν2 / 2, d.ν1, d.ν2, x)))
end

function MeasureBase.csmf(d::SnedecorF{(:ν1, :ν2)}, x::Real)
    T = float(promote_type(typeof(d.ν1), typeof(d.ν2), typeof(x)))
    isnan(x) && return T(NaN)
    _primal_val(x) <= 0 && return one(T)
    isinf(_primal_val(x)) && return zero(T)
    return convert(T, last(_betaratio_tails(d.ν1 / 2, d.ν2 / 2, d.ν1, d.ν2, x)))
end

function MeasureBase.invsmf(d::SnedecorF{(:ν1, :ν2)}, p::Real)
    T = float(promote_type(typeof(d.ν1), typeof(d.ν2), typeof(p)))
    (isnan(p) || _primal_val(p) < 0 || _primal_val(p) > 1) && return T(NaN)
    iszero(_primal_val(p)) && return zero(T)
    isone(_primal_val(p)) && return T(Inf)
    y, c = _mt_beta_quantiles(d.ν1 / 2, d.ν2 / 2, p, one(p) - p)
    return convert(T, _mt_capped((d.ν2 * y) / (d.ν1 * c)))
end

function MeasureBase.invcsmf(d::SnedecorF{(:ν1, :ν2)}, q::Real)
    T = float(promote_type(typeof(d.ν1), typeof(d.ν2), typeof(q)))
    (isnan(q) || _primal_val(q) < 0 || _primal_val(q) > 1) && return T(NaN)
    iszero(_primal_val(q)) && return T(Inf)
    isone(_primal_val(q)) && return zero(T)
    y, c = _mt_beta_quantiles(d.ν1 / 2, d.ν2 / 2, one(q) - q, q)
    return convert(T, _mt_capped((d.ν2 * y) / (d.ν1 * c)))
end

MeasureBase.preferred_stdmeasure(::Type{<:SnedecorF}) = MeasureBase.StdLogistic

@inline MeasureBase.transport_to_std(
    ::Type{MeasureBase.StdLogistic},
    d::SnedecorF{(:ν1, :ν2)},
    x,
) = MeasureBase._nan_outside(d, x, _betaratio_to_stdlogistic(d.ν1 / 2, d.ν2 / 2, d.ν1, d.ν2, x))

@inline MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdLogistic},
    d::SnedecorF{(:ν1, :ν2)},
    l,
) = _betaratio_from_stdlogistic(d.ν1 / 2, d.ν2 / 2, d.ν1, d.ν2, l)
