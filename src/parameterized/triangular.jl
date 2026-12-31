# TriangularDist distribution on [a, b] with mode c (a <= c <= b, a < b)

export TriangularDist

@parameterized TriangularDist(a, b, c) <: ScalarFamily

@doc """
    TriangularDist()
    TriangularDist(a, b)
    TriangularDist(a, b, c)
    TriangularDist(; a, b, c)

Triangular distribution on `[a, b]` (`a < b`, default `[0, 1]`) with mode `c ∈ [a, b]` (default: the midpoint
`(a + b) / 2`).
Keyword aliases: `lo` → `a`, `hi` → `b`, `mode` → `c`.
""" TriangularDist

@kwstruct TriangularDist()
@kwstruct TriangularDist(a, b)
@kwstruct TriangularDist(a, b, c)

TriangularDist(a, b) = TriangularDist((a = a, b = b))

@kwalias TriangularDist [
    lo   => a
    hi   => b
    mode => c
]

@inline _tri_abc(::TriangularDist{()}) = (0, 1, 0.5f0)
@inline function _tri_abc(d::TriangularDist{(:a, :b)})
    a, b = map(_numtype(d), (d.a, d.b))
    return (a, b, a / 2 + b / 2)
end
@inline _tri_abc(d::TriangularDist{(:a, :b, :c)}) = map(_numtype(d), (d.a, d.b, d.c))

MeasureBase.massof(::TriangularDist) = static(1.0)

@inline function valid_params(d::TriangularDist)
    (a, b, c) = _tri_abc(d)
    return _isfinite_real(a) && _isfinite_real(b) && a < b && a ≤ c ≤ b
end

# The density is zero at an end, unless it's the mode
@inline function MeasureBase.insupportof(d::TriangularDist, x)
    (a, b, c) = _tri_abc(d)
    return x isa Real && valid_params(d) && (a < x < b || (x == a == c) || (x == b == c))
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
        return convert(T, _logratio(_pos(_x - a), _pos(c - a)))
    else
        _same_param(b, c) && return zero(T)
        return convert(T, _logratio(_pos(b - _x), _pos(b - c)))
    end
end

function MeasureBase.testvalue(::Type{T}, d::TriangularDist) where {T}
    (a, b, c) = _tri_abc(d)
    return _convert_realtype(T, (a + b + 2 * c) / 4)
end

function Statistics.mean(d::TriangularDist)
    (a, b, c) = map(_numtype(d), _tri_abc(d))
    return (a + b + c) / 3
end

function Statistics.var(d::TriangularDist)
    (a, b, c) = map(_numtype(d), _tri_abc(d))
    u, v = c - a, b - c
    return (u^2 + u * v + v^2) / 18
end
Statistics.std(d::TriangularDist) = sqrt(var(d))

MeasureBase.preferred_stdmeasure(::Type{<:TriangularDist}) = StdUniform
support_ends(d::TriangularDist) = (_tri_abc(d)[1], _tri_abc(d)[2])
cdfrule(::TriangularDist) = FromTails()

# From the lower end to the mode, the probability is ((x - a) / (c - a))² times the one at the mode. Beyond the mode, that
# one and the probability from there to `x` are added, which is accurate for `a == c` too. The upper tail is the same,
# reflected.
@inline tails(d::TriangularDist, x) = (_lower(d, x), _upper(d, x))
@inline _lower(d::TriangularDist, x) = ((a, b, c) = _tri_abc(d); _tri_lower(x - a, b - x, c - a, b - c, b - a))
@inline _upper(d::TriangularDist, x) = ((a, b, c) = _tri_abc(d); _tri_lower(b - x, x - a, b - c, c - a, b - a))
@inline function _tri_lower(below, above, to_mode, from_mode, width)
    below ≤ to_mode && return (below / to_mode) * (below / width)
    return to_mode / width + ((below - to_mode) / width) * ((above + from_mode) / from_mode)
end

@inline logtails(d::TriangularDist, x) = (_loglower(d, x), _logupper(d, x))
function _loglower(d::TriangularDist, x)
    F = _lower(d, x)
    _is_tiny(F) || return _log_of_tail(_lower, _upper, d, x)
    (a, b, c) = _tri_abc(d)
    return _tri_loglower(F, x - a, c - a, b - a)
end
function _logupper(d::TriangularDist, x)
    S = _upper(d, x)
    _is_tiny(S) || return _log_of_tail(_upper, _lower, d, x)
    (a, b, c) = _tri_abc(d)
    return _tri_loglower(S, b - x, b - c, b - a)
end
@inline _tri_loglower(p, below, to_mode, width) =
    below ≤ to_mode ? 2 * log(below) - log(width) - log(to_mode) : log(p)

@inline function fromtails(d::TriangularDist, p, q)
    (a, b, c) = _tri_abc(d)
    p < q && return a + _tri_distance(p, q, c - a, b - c, b - a)
    return b - _tri_distance(q, p, b - c, c - a, b - a)
end
# The distance from the end with probability `p ≤ 1/2` between them
@inline function _tri_distance(p, q, to_mode, from_mode, width)
    at_mode = to_mode / width
    if p ≤ at_mode
        r = p * at_mode
        return _is_tiny(r) ? sqrt(p) * sqrt(to_mode) * sqrt(width) : sqrt(r) * width
    end
    return to_mode + (p - at_mode) * width / (1 + sqrt(q * width / from_mode))
end
