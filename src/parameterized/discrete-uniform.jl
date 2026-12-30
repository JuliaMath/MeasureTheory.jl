# DiscreteUniform distribution on integers a:b (a <= b)

export DiscreteUniform

@parameterized DiscreteUniform(a, b)

@doc """
    DiscreteUniform(b::Integer)
    DiscreteUniform(a, b)
    DiscreteUniform(; a, b)

Discrete uniform distribution over the integer range `a:b` (`a ≤ b`, with
`DiscreteUniform(b)` defaulting to `1:b`).
Keyword aliases: `lo` → `a`, `hi` → `b`.
""" DiscreteUniform

@kwstruct DiscreteUniform(a, b)
@kwstruct DiscreteUniform(b)

function DiscreteUniform(b::Integer)
    b isa Bool &&
        throw(ArgumentError("DiscreteUniform bound b must be an integer, not Bool"))
    return DiscreteUniform((b = b,))
end

@kwalias DiscreteUniform [
    lo => a
    hi => b
]

@inline _du_ab(d::DiscreteUniform{(:a, :b)}) = (d.a, d.b)
@inline _du_ab(d::DiscreteUniform{(:b,)}) = (one(d.b), d.b)

@inline _du_valid(a, b) = _is_int(a) && _is_int(b) && a <= b

MeasureBase.mspace_flatsize(::Type{<:DiscreteUniform}) = ()
MeasureBase.mspace_elsize(::DiscreteUniform) = ()
MeasureBase.massof(::DiscreteUniform) = static(1.0)
MeasureBase.basemeasure(::DiscreteUniform) = CountingBase()

function MeasureBase.testvalue(::Type{T}, d::DiscreteUniform) where {T}
    (a, b) = _du_ab(d)
    _du_valid(a, b) || return 0
    return round(Int, (float(a) + float(b)) / 2)
end

@inline function MeasureBase.insupportof(d::DiscreteUniform, x)
    (a, b) = _du_ab(d)
    return _du_valid(a, b) && _is_int(x) && a <= x <= b
end

@inline function MeasureBase.logdensity_def(d::DiscreteUniform, x)
    (a, b) = _du_ab(d)
    T = float(promote_type(typeof(a), typeof(b)))
    _du_valid(a, b) || return zero(T)
    len = max(one(T), T(b) - T(a) + one(T))
    return -log(len)
end

function Base.rand(rng::AbstractRNG, ::Type{T}, d::DiscreteUniform) where {T}
    (a, b) = _du_ab(d)
    _du_valid(a, b) ||
        throw(DomainError((a, b), "DiscreteUniform requires integer bounds a <= b"))
    rng isa ConstantRNG && return testvalue(T, d)
    ai, bi = round(Int, a), round(Int, b)
    return Int(rand(rng, ai:bi))
end

function Statistics.mean(d::DiscreteUniform)
    (a, b) = _du_ab(d)
    return (float(a) + float(b)) / 2
end

function Statistics.var(d::DiscreteUniform)
    (a, b) = _du_ab(d)
    n = float(b) - float(a) + 1
    return (n^2 - 1) / 12
end
Statistics.std(d::DiscreteUniform) = sqrt(var(d))

function MeasureBase.smf(d::DiscreteUniform, x::Real)
    (a, b) = _du_ab(d)
    T = float(typeof(x))
    isnan(x) && return T(NaN)
    x < a && return zero(T)
    x >= b && return one(T)
    n = Float64(b) - Float64(a) + 1.0
    k = floor(Float64(x))
    return convert(T, (k - Float64(a) + 1.0) / n)
end

function _tail_smf(d::DiscreteUniform, x::Real)
    (a, b) = _du_ab(d)
    T = float(typeof(x))
    isnan(x) && return T(NaN)
    x < a && return one(T)
    x >= b && return zero(T)
    n = Float64(b) - Float64(a) + 1.0
    k = floor(Float64(x))
    return convert(T, (Float64(b) - k) / n)
end

function MeasureBase.smf(d::DiscreteUniform, x::Real, y::Real)
    (a, b) = _du_ab(d)
    T = float(promote_type(typeof(x), typeof(y)))
    (isnan(x) || isnan(y)) && return T(NaN)
    af, bf = Float64(a), Float64(b)
    kx = x < af ? af - 1.0 : (x >= bf ? bf : floor(Float64(x)))
    ky = y < af ? af - 1.0 : (y >= bf ? bf : floor(Float64(y)))
    return convert(T, (ky - kx) / (bf - af + 1.0))
end

function MeasureBase.invsmf(d::DiscreteUniform, q::Real)
    isnan(q) && return NaN
    (a, b) = _du_ab(d)
    _du_valid(a, b) ||
        throw(DomainError((a, b), "DiscreteUniform requires integer bounds a <= b"))
    ai, bi = round(Int, a), round(Int, b)
    q <= zero(q) && return ai
    q >= one(q) && return bi
    nf = Float64(bi) - Float64(ai) + 1.0
    qf = Float64(q)
    kf = clamp(Float64(ai) + ceil(qf * nf) - 1.0, Float64(ai), Float64(bi))
    k = Int(kf)
    steps = 0
    while steps < 32 && k > ai && smf(d, k - 1) >= q
        k -= 1
        steps += 1
    end
    steps = 0
    while steps < 32 && k < bi && smf(d, k) < q
        k += 1
        steps += 1
    end
    return k
end

function MeasureBase.invsmf(d::DiscreteUniform, x0::Real, Δq::Real)
    (isnan(x0) || isnan(Δq)) && return NaN
    (a, b) = _du_ab(d)
    _du_valid(a, b) ||
        throw(DomainError((a, b), "DiscreteUniform requires integer bounds a <= b"))
    ai, bi = round(Int, a), round(Int, b)
    ka = x0 < ai ? ai - 1 : (x0 >= bi ? bi : trunc(Int, floor(x0)))
    iszero(Δq) && return max(ai, ka)
    nf = Float64(bi) - Float64(ai) + 1.0
    T = float(promote_type(typeof(x0), typeof(Δq)))
    tol = 4 * eps(T) * abs(convert(T, Δq))
    if Δq > zero(Δq)
        ka >= bi && return bi
        steps_f = max(1.0, ceil(Float64(Δq) * nf))
        k = Int(min(Float64(bi), Float64(ka) + steps_f))
        thresh = max(convert(T, Δq) - tol, convert(T, Δq) / 2, nextfloat(zero(T)))
        it = 0
        while it < 32 && k > max(ai, ka + 1) && MeasureBase.smf(d, x0, k - 1) >= thresh
            k -= 1
            it += 1
        end
        it = 0
        while it < 32 && k < bi && MeasureBase.smf(d, x0, k) < thresh
            k += 1
            it += 1
        end
        return k
    else
        ka < ai && return ai
        mdq = -convert(T, Δq)
        drop_f = floor(Float64(mdq) * nf)
        k = Int(max(Float64(ai), Float64(ka) - drop_f))
        it = 0
        while it < 32 && k < ka && MeasureBase.smf(d, k, x0) > mdq + tol
            k += 1
            it += 1
        end
        it = 0
        while it < 32 && k > ai && MeasureBase.smf(d, k - 1, x0) <= mdq + tol
            k -= 1
            it += 1
        end
        return k
    end
end
