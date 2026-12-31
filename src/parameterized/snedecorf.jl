# Snedecor's F distribution

export SnedecorF

@parameterized SnedecorF(ν1, ν2) <: ScalarFamily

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

MeasureBase.massof(::SnedecorF) = static(1.0)
MeasureBase.insupportof(::SnedecorF, x) = _ispos_real(x)
MeasureBase.testvalue(::Type{T}, ::SnedecorF) where {T} = one(T)

# X * ν1 / ν2 has this distribution
@inline _odds(d::SnedecorF) = BetaPrime(d.ν1 / 2, d.ν2 / 2)
valid_params(d::SnedecorF) = _ispos_real(d.ν1) && _ispos_real(d.ν2)

@inline MeasureBase.basemeasure(d::SnedecorF) = weightedmeasure(-logbeta(d.ν1 / 2, d.ν2 / 2), LebesgueBase())

@inline function MeasureBase.logdensity_def(d::SnedecorF, x)
    ν1, ν2 = map(_numtype(d), (d.ν1, d.ν2))
    _x = _pos(x)
    c = ν1 / ν2
    r = c * _x
    # log(r / (1 + r)) as -log1p(1 / r) when r is large. Multiplying
    # rounded differences of logs by a large ν1 would lose the whole density.
    logx = log(_x)
    if _primal_val(r) > 1
        log1p_r = isinf(_primal_val(r)) ? log(c) + logx : log1p(r)
        return -(ν1 * log1p(inv(r)) + ν2 * log1p_r) / 2 - logx
    end
    return (ν1 * log(c) + (ν1 - 2) * logx - (ν1 + ν2) * log1p(r)) / 2
end

Statistics.mean(d::SnedecorF) = fromsource(d, mean(_odds(d)))
Statistics.var(d::SnedecorF) = std(d)^2
Statistics.std(d::SnedecorF) = fromsource(d, std(_odds(d)))

MeasureBase.preferred_stdmeasure(::Type{<:SnedecorF}) = StdLogistic
support_ends(::SnedecorF) = (0, Inf)
cdfrule(d::SnedecorF) = ImageOf(_odds(d))
@inline tosource(d::SnedecorF, x) = max(x, zero(x)) * (d.ν1 / d.ν2)
@inline fromsource(d::SnedecorF, z) = z * (d.ν2 / d.ν1)
