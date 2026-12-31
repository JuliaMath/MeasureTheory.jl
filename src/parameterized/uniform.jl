# Uniform distribution

export Uniform

@parameterized Uniform(a, b) <: ScalarFamily

@doc """
    Uniform()
    Uniform(a, b)
    Uniform(; a, b)

Continuous uniform distribution on `[0, 1]` (`Uniform()`) or `[a, b]`
(`Uniform(a, b)` with finite `a < b`).
""" Uniform

@kwstruct Uniform()
@kwstruct Uniform(a, b)

MeasureBase.massof(::Uniform) = static(1.0)

@inline support_ends(::Uniform{()}) = (false, true)
@inline support_ends(d::Uniform) = map(_numtype(d), (d.a, d.b))
@inline valid_params(::Uniform{()}) = true
@inline valid_params(d::Uniform) = _isfinite_real(d.a) && _isfinite_real(d.b) && _primal_val(d.a) < _primal_val(d.b)

MeasureBase.insupportof(::Uniform{()}, x) = in𝕀(x)
MeasureBase.insupportof(::Uniform{()}) = in𝕀
@inline MeasureBase.insupportof(d::Uniform, x) = x isa Real && valid_params(d) && d.a ≤ x ≤ d.b

MeasureBase.basemeasure(::Uniform{()}) = LebesgueBase()
@inline function MeasureBase.basemeasure(d::Uniform)
    a, b = support_ends(d)
    w = valid_params(d) ? b - a : one(b - a)
    ℓ = isinf(_primal_val(w)) ? log(b / 2 - a / 2) + oftype(w, logtwo) : log(w)
    return weightedmeasure(-ℓ, LebesgueBase())
end
@inline MeasureBase.logdensity_def(::Uniform, x) = zero(MeasureBase._logd_numtype(x))

Statistics.mean(d::Uniform) = ((a, b) = support_ends(d); a / 2 + b / 2)
Statistics.var(d::Uniform) = -(support_ends(d)...)^2 / _numtype(d)(12)
Statistics.std(d::Uniform) = sqrt(var(d))

MeasureBase.preferred_stdmeasure(::Type{<:Uniform}) = StdUniform
cdfrule(::Uniform) = FromTails()
@inline function tails(d::Uniform, x)
    (a, b) = support_ends(d)
    if isinf(_primal_val(b - a))
        a, b, x = a / 2, b / 2, x / 2
    end
    return ((x - a) / (b - a), (b - x) / (b - a))
end
@inline _loglower(d::Uniform, x) = _log_of_tail(_lower, _upper, d, x)
@inline _logupper(d::Uniform, x) = _log_of_tail(_upper, _lower, d, x)
@inline function fromtails(d::Uniform, p, q)
    (a, b) = support_ends(d)
    w = b - a
    isinf(_primal_val(w)) && return q * a + p * b
    return p < q ? a + p * w : b - q * w
end

drawrule(::Uniform) = ImageOf(StdUniform())
@inline fromsource(::Uniform{()}, u) = u
@inline fromsource(d::Uniform, u) = min(fromtails(d, u, one(u) - u), d.b)
