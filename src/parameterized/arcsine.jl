# Arcsine distribution on (a, b)

export Arcsine

@parameterized Arcsine(a, b) <: ScalarFamily

@doc """
    Arcsine()
    Arcsine(a, b)
    Arcsine(; a, b)

Arcsine distribution on the open interval `(0, 1)` (`Arcsine()`) or `(a, b)`
(`a < b`), with density `1 / (π √((x - a)(b - x)))`.
""" Arcsine

@kwstruct Arcsine()
@kwstruct Arcsine(a, b)

MeasureBase.massof(::Arcsine) = static(1.0)

support_ends(::Arcsine{()}) = (false, true)
support_ends(d::Arcsine) = map(_numtype(d), (d.a, d.b))
valid_params(d::Arcsine) = _both(_isfinite_real, support_ends(d)) && <(support_ends(d)...)

@inline function MeasureBase.insupportof(d::Arcsine, x)
    (a, b) = support_ends(d)
    return x isa Real && a < x < b
end

MeasureBase.basemeasure(::Arcsine{()}) = weightedmeasure(static(-float(logπ)), LebesgueBase())
@inline function MeasureBase.basemeasure(d::Arcsine)
    (a, b) = support_ends(d)
    return weightedmeasure(-logπ - log(_pos(b - a)), LebesgueBase())
end

@inline MeasureBase.logdensity_def(::Arcsine{()}, x) = log(_pos(x * (1 - x))) / (-2)
@inline function MeasureBase.logdensity_def(d::Arcsine, x)
    (a, b) = support_ends(d)
    w = b - a
    return log(_pos(((x - a) / w) * ((b - x) / w))) / (-2)
end

function MeasureBase.testvalue(::Type{T}, d::Arcsine) where {T}
    return _convert_realtype(T, mean(d))
end

Statistics.mean(d::Arcsine) = +(support_ends(d)...) / _numtype(d)(2)
Statistics.var(d::Arcsine) = -(support_ends(d)...)^2 / _numtype(d)(8)
Statistics.std(d::Arcsine) = sqrt(var(d))

MeasureBase.preferred_stdmeasure(::Type{<:Arcsine}) = StdUniform
cdfrule(::Arcsine) = FromTails()
@inline tails(d::Arcsine, x) = (_lower(d, x), _upper(d, x))
@inline _lower(d::Arcsine, x) = ((a, b) = support_ends(d); 2 * (invπ * atan(sqrt(x - a), sqrt(b - x))))
@inline _upper(d::Arcsine, x) = ((a, b) = support_ends(d); 2 * (invπ * atan(sqrt(b - x), sqrt(x - a))))
@inline _loglower(d::Arcsine, x) = _log_of_tail(_lower, _upper, d, x)
@inline _logupper(d::Arcsine, x) = _log_of_tail(_upper, _lower, d, x)
@inline function fromtails(d::Arcsine, p, q)
    (a, b) = support_ends(d)
    return p < q ? a + (b - a) * sinpi(p / 2)^2 : b - (b - a) * sinpi(q / 2)^2
end
