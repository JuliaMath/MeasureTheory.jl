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

# When both shapes are large the normalizing constant and the kernel
# almost cancel. Center the kernel at x = 1 and move its value to the base.
@inline _center_f(d::SnedecorF) = min(_primal_val(d.ν1), _primal_val(d.ν2)) > 4096
@inline function MeasureBase.basemeasure(d::SnedecorF)
    a, b = d.ν1 / 2, d.ν2 / 2
    weight = _center_f(d) ? _log_beta_peak(a, b) : -logbeta(a, b)
    return weightedmeasure(weight, LebesgueBase())
end

function _centered_f_kernel(ν1, ν2, x, c, r)
    # If p = r / (1+r), u and v are the relative changes in p and 1-p
    # since x = 1. The terms linear in u and v cancel exactly.
    u = (x - 1) / (1 + r)
    v = -c * u
    if isinf(_primal_val(r))
        u, v = inv(c), -one(r)
    end
    logx = log(x)
    ratio = log1p(c) - (isinf(_primal_val(r)) ? log(c) + logx : log1p(r))
    a = 2u < -1 ? u - (ratio + logx) : -LogExpFunctions.log1pmx(u)
    b = 2v < -1 ? v - ratio : -LogExpFunctions.log1pmx(v)
    return -(ν1 * a + ν2 * b) / 2 - logx
end

@inline function MeasureBase.logdensity_def(d::SnedecorF, x)
    ν1, ν2 = map(_numtype(d), (d.ν1, d.ν2))
    _x = _pos(x)
    c = ν1 / ν2
    r = c * _x
    _center_f(d) && return _centered_f_kernel(ν1, ν2, _x, c, r)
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
