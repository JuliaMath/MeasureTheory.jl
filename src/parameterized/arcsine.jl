# Arcsine distribution on (a, b)

export Arcsine

@parameterized Arcsine(a, b)

@doc """
    Arcsine()
    Arcsine(a, b)
    Arcsine(; a, b)

Arcsine distribution on the open interval `(0, 1)` (`Arcsine()`) or `(a, b)`
(`a < b`), with density `1 / (π √((x - a)(b - x)))`.
""" Arcsine

@kwstruct Arcsine()
@kwstruct Arcsine(a, b)

@inline _arcsine_ab(::Arcsine{()}) = (0.0, 1.0)
@inline _arcsine_ab(d::Arcsine{(:a, :b)}) = (d.a, d.b)

MeasureBase.mspace_flatsize(::Type{<:Arcsine}) = ()
MeasureBase.mspace_elsize(::Arcsine) = ()
MeasureBase.massof(::Arcsine) = static(1.0)

@inline function MeasureBase.insupportof(d::Arcsine, x)
    (a, b) = _arcsine_ab(d)
    return x isa Real && isfinite(x) && a < b && a < x < b
end

@inline MeasureBase.basemeasure(::Arcsine) =
    weightedmeasure(static(-float(logπ)), LebesgueBase())

@inline function MeasureBase.logdensity_def(d::Arcsine, x)
    (a, b) = _arcsine_ab(d)
    return -0.5 * (log(_pos(x - a)) + log(_pos(b - x)))
end

function Base.rand(rng::AbstractRNG, ::Type{T}, d::Arcsine) where {T}
    (a, b) = _arcsine_ab(d)
    FT = T <: AbstractFloat ? T : Float64
    af, bf = FT(a), FT(b)
    af < bf || throw(DomainError((a, b), "Arcsine requires a < b"))
    rng isa ConstantRNG && return convert(FT, (af + bf) / 2)
    u = rand(rng, FT)
    s2 = clamp(sinpi(u / 2)^2, nextfloat(zero(FT)), prevfloat(one(FT)))
    return clamp(af + (bf - af) * s2, nextfloat(af), prevfloat(bf))
end

function MeasureBase.testvalue(::Type{T}, d::Arcsine) where {T}
    (a, b) = _arcsine_ab(d)
    return _convert_realtype(T, (a + b) / 2)
end

function Statistics.mean(d::Arcsine)
    (a, b) = _arcsine_ab(d)
    return (a + b) / 2
end

function Statistics.var(d::Arcsine)
    (a, b) = _arcsine_ab(d)
    return (b - a)^2 / 8
end
Statistics.std(d::Arcsine) = sqrt(var(d))

function MeasureBase.smf(d::Arcsine, x::Real)
    (a, b) = _arcsine_ab(d)
    T = float(promote_type(typeof(a), typeof(b), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ a && return zero(T)
    x ≥ b && return one(T)
    return convert(T, (2 / π) * atan(sqrt(_pos(x - a)), sqrt(_pos(b - x))))
end

function MeasureBase.csmf(d::Arcsine, x::Real)
    (a, b) = _arcsine_ab(d)
    T = float(promote_type(typeof(a), typeof(b), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ a && return one(T)
    x ≥ b && return zero(T)
    return convert(T, (2 / π) * atan(sqrt(_pos(b - x)), sqrt(_pos(x - a))))
end

function MeasureBase.invsmf(d::Arcsine, p::Real)
    (a, b) = _arcsine_ab(d)
    T = float(promote_type(typeof(a), typeof(b), typeof(p)))
    (isnan(p) || p < zero(p) || p > one(p)) && return T(NaN)
    return convert(T, a + (b - a) * sinpi(p / 2)^2)
end

function MeasureBase.invcsmf(d::Arcsine, q::Real)
    (a, b) = _arcsine_ab(d)
    T = float(promote_type(typeof(a), typeof(b), typeof(q)))
    (isnan(q) || q < zero(q) || q > one(q)) && return T(NaN)
    return convert(T, b - (b - a) * sinpi(q / 2)^2)
end

MeasureBase.preferred_stdmeasure(::Type{<:Arcsine}) = MeasureBase.StdUniform

@inline function MeasureBase.transport_to_std(::Type{MeasureBase.StdUniform}, d::Arcsine, x)
    (a, b) = _arcsine_ab(d)
    MeasureBase._nan_outside(
        d,
        x,
        float((2 / π) * atan(sqrt(_pos(x - a)), sqrt(_pos(b - x)))),
    )
end

@inline function MeasureBase.transport_from_std(::Type{MeasureBase.StdUniform}, d::Arcsine, p)
    (a, b) = _arcsine_ab(d)
    fp = float(p)
    T = float(promote_type(typeof(a), typeof(b), typeof(fp)))
    (isnan(fp) || fp ≤ zero(fp) || fp ≥ one(fp)) && return T(NaN)
    R = float(typeof(_primal_val(zero(T))))
    s2 = clamp(sinpi(fp / 2)^2, nextfloat(zero(R)), prevfloat(one(R)))
    return convert(T, a + (b - a) * s2)
end
