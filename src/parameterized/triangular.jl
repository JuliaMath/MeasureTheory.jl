# TriangularDist distribution on [a, b] with mode c (a <= c <= b, a < b)

export TriangularDist

@parameterized TriangularDist(a, b, c)

@doc """
    TriangularDist(a, b)
    TriangularDist(a, b, c)
    TriangularDist(; a, b, c)

Triangular distribution on `[a, b]` (`a < b`) with mode `c ∈ [a, b]`
(defaulting to the symmetric midpoint `c = (a + b) / 2` for `TriangularDist(a, b)`).
Keyword aliases: `lo` → `a`, `hi` → `b`, `mode` → `c`.
""" TriangularDist

@kwstruct TriangularDist(a, b)
@kwstruct TriangularDist(a, b, c)

TriangularDist(a, b) = TriangularDist((a = a, b = b))

@kwalias TriangularDist [
    lo   => a
    hi   => b
    mode => c
]

@inline _tri_abc(d::TriangularDist{(:a, :b)}) = (d.a, d.b, (d.a + d.b) / 2)
@inline _tri_abc(d::TriangularDist{(:a, :b, :c)}) = (d.a, d.b, d.c)

MeasureBase.mspace_flatsize(::Type{<:TriangularDist}) = ()
MeasureBase.mspace_elsize(::TriangularDist) = ()
MeasureBase.massof(::TriangularDist) = static(1.0)

@inline function MeasureBase.insupportof(d::TriangularDist, x)
    (a, b, c) = _tri_abc(d)
    if !(x isa Real && isfinite(x) && a < b && a ≤ c ≤ b)
        return false
    end
    lo_ok = a < c ? (x > a) : (x ≥ a)
    hi_ok = c < b ? (x < b) : (x ≤ b)
    return lo_ok && hi_ok
end

@inline function MeasureBase.basemeasure(d::TriangularDist)
    (a, b, _) = _tri_abc(d)
    weightedmeasure(static(float(logtwo)) - log(_pos(b - a)), LebesgueBase())
end

@inline function MeasureBase.logdensity_def(d::TriangularDist, x)
    (a, b, c) = _tri_abc(d)
    T = float(promote_type(typeof(a), typeof(b), typeof(c), MeasureBase._logd_numtype(x)))
    _x = _finite(x)
    if _x ≤ c
        _same_param(c, a) && return zero(T)
        return convert(T, log(_pos(_x - a)) - log(_pos(c - a)))
    else
        _same_param(b, c) && return zero(T)
        return convert(T, log(_pos(b - _x)) - log(_pos(b - c)))
    end
end

function Base.rand(rng::AbstractRNG, ::Type{T}, d::TriangularDist) where {T}
    FT = T <: AbstractFloat ? T : Float64
    rng isa ConstantRNG && return testvalue(FT, d)
    return convert(FT, invsmf(d, rand(rng, FT)))
end

function MeasureBase.testvalue(::Type{T}, d::TriangularDist) where {T}
    (a, b, c) = _tri_abc(d)
    return _convert_realtype(T, (a + b + 2 * c) / 4)
end

function Statistics.mean(d::TriangularDist)
    (a, b, c) = _tri_abc(d)
    return (a + b + c) / 3
end

function Statistics.var(d::TriangularDist)
    (a, b, c) = _tri_abc(d)
    return (a^2 + b^2 + c^2 - a * b - a * c - b * c) / 18
end
Statistics.std(d::TriangularDist) = sqrt(var(d))

function MeasureBase.smf(d::TriangularDist, x::Real)
    (a, b, c) = _tri_abc(d)
    T = float(promote_type(typeof(a), typeof(b), typeof(c), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ a && return zero(T)
    x ≥ b && return one(T)
    if x ≤ c
        return convert(T, (x - a)^2 / ((b - a) * (c - a)))
    else
        return convert(T, one(T) - (b - x)^2 / ((b - a) * (b - c)))
    end
end

function MeasureBase.csmf(d::TriangularDist, x::Real)
    (a, b, c) = _tri_abc(d)
    T = float(promote_type(typeof(a), typeof(b), typeof(c), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ a && return one(T)
    x ≥ b && return zero(T)
    if x ≤ c
        return convert(T, one(T) - (x - a)^2 / ((b - a) * (c - a)))
    else
        return convert(T, (b - x)^2 / ((b - a) * (b - c)))
    end
end

function MeasureBase.invsmf(d::TriangularDist, p::Real)
    (a, b, c) = _tri_abc(d)
    T = float(promote_type(typeof(a), typeof(b), typeof(c), typeof(p)))
    (isnan(p) || p < zero(p) || p > one(p)) && return T(NaN)
    iszero(p) && return convert(T, a)
    isone(p) && return convert(T, b)
    fc = (c - a) / (b - a)
    if p ≤ fc
        return convert(T, a + sqrt(p * (b - a) * (c - a)))
    else
        return convert(T, b - sqrt((one(T) - p) * (b - a) * (b - c)))
    end
end

function MeasureBase.invcsmf(d::TriangularDist, q::Real)
    (a, b, c) = _tri_abc(d)
    T = float(promote_type(typeof(a), typeof(b), typeof(c), typeof(q)))
    (isnan(q) || q < zero(q) || q > one(q)) && return T(NaN)
    iszero(q) && return convert(T, b)
    isone(q) && return convert(T, a)
    qc = (b - c) / (b - a)
    if q ≤ qc
        return convert(T, b - sqrt(q * (b - a) * (b - c)))
    else
        return convert(T, a + sqrt((one(T) - q) * (b - a) * (c - a)))
    end
end

MeasureBase.preferred_stdmeasure(::Type{<:TriangularDist}) = MeasureBase.StdUniform

@inline function MeasureBase.transport_to_std(::Type{MeasureBase.StdUniform}, d::TriangularDist, x)
    MeasureBase._nan_outside(d, x, float(smf(d, _finite(x))))
end

@inline function MeasureBase.transport_from_std(::Type{MeasureBase.StdUniform}, d::TriangularDist, u)
    fu = float(u)
    (a, b, c) = _tri_abc(d)
    T = float(promote_type(typeof(a), typeof(b), typeof(c), typeof(fu)))
    (isnan(fu) || fu ≤ zero(fu) || fu ≥ one(fu)) && return T(NaN)
    return convert(T, invsmf(d, fu))
end
