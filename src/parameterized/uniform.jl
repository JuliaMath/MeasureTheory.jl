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
@inline support_ends(d::Uniform) = (d.a, d.b)
@inline valid_params(::Uniform{()}) = true
@inline valid_params(d::Uniform) = _isfinite_real(d.a) && _isfinite_real(d.b) && _primal_val(d.a) < _primal_val(d.b)

MeasureBase.insupportof(::Uniform{()}, x) = in𝕀(x)
MeasureBase.insupportof(::Uniform{()}) = in𝕀
@inline MeasureBase.insupportof(d::Uniform, x) = x isa Real && valid_params(d) && d.a ≤ x ≤ d.b

MeasureBase.basemeasure(::Uniform{()}) = LebesgueBase()
@inline MeasureBase.basemeasure(d::Uniform) =
    weightedmeasure(-log(valid_params(d) ? d.b - d.a : one(d.b - d.a)), LebesgueBase())
@inline MeasureBase.logdensity_def(::Uniform, x) = zero(MeasureBase._logd_numtype(x))

Statistics.mean(d::Uniform) = +(support_ends(d)...) / _numtype(d)(2)
Statistics.var(d::Uniform) = -(support_ends(d)...)^2 / _numtype(d)(12)
Statistics.std(d::Uniform) = sqrt(var(d))

MeasureBase.preferred_stdmeasure(::Type{<:Uniform}) = StdUniform
cdfrule(::Uniform) = FromTails()
@inline function tails(d::Uniform, x)
    (a, b) = support_ends(d)
    return ((x - a) / (b - a), (b - x) / (b - a))
end
@inline _loglower(d::Uniform, x) = _log_of_tail(_lower, _upper, d, x)
@inline _logupper(d::Uniform, x) = _log_of_tail(_upper, _lower, d, x)
@inline function fromtails(d::Uniform, p, q)
    (a, b) = support_ends(d)
    return p < q ? a + p * (b - a) : b - q * (b - a)
end

drawrule(::Uniform) = ImageOf(StdUniform())
@inline fromsource(::Uniform{()}, u) = u
@inline fromsource(d::Uniform, u) = min(d.a + u * (d.b - d.a), d.b)
