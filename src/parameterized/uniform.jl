# Uniform distribution

export Uniform

@parameterized Uniform(a, b)

@doc """
    Uniform()
    Uniform(a, b)
    Uniform(; a, b)

Continuous uniform distribution on `[0, 1]` (`Uniform()`) or `[a, b]`
(`Uniform(a, b)` with finite `a < b`).
""" Uniform
@kwstruct Uniform()
@kwstruct Uniform(a, b)

###############################################################################
# Standard Uniform

MeasureBase.mspace_flatsize(::Type{<:Uniform}) = ()
MeasureBase.mspace_elsize(::Uniform) = ()
MeasureBase.massof(::Uniform) = static(1.0)

MeasureBase.insupportof(::Uniform{()}) = in𝕀
MeasureBase.insupportof(::Uniform{()}, x) = in𝕀(x)

@inline MeasureBase.basemeasure(::Uniform{()}) = LebesgueBase()

MeasureBase.logdensity_def(::Uniform{()}, x) = 0.0

Base.rand(rng::AbstractRNG, ::Type{T}, ::Uniform{()}) where {T} = rand(rng, T)

###############################################################################
# Uniform(a, b)

@inline _uniform_valid(d::Uniform{(:a, :b)}) =
    _isfinite_real(d.a) && _isfinite_real(d.b) && _primal_val(d.a) < _primal_val(d.b)

MeasureBase.proxy(d::Uniform{(:a, :b)}) = affine((μ = d.a, σ = d.b - d.a), Uniform())
MeasureBase.testvalue(::Type{T}, d::Uniform{(:a, :b)}) where {T} = testvalue(T, proxy(d))
MeasureBase.smf(d::Uniform{(:a, :b)}, x) = smf(proxy(d), x)
MeasureBase.smf(d::Uniform{(:a, :b)}, x, y) = smf(proxy(d), x, y)
MeasureBase.csmf(d::Uniform{(:a, :b)}, x) = csmf(proxy(d), x)
MeasureBase.invcsmf(d::Uniform{(:a, :b)}, p) = invcsmf(proxy(d), p)
MeasureBase.logsmf(d::Uniform{(:a, :b)}, x) = logsmf(proxy(d), x)
MeasureBase.logcsmf(d::Uniform{(:a, :b)}, x) = logcsmf(proxy(d), x)
MeasureBase.invlogsmf(d::Uniform{(:a, :b)}, lp) = invlogsmf(proxy(d), lp)
MeasureBase.invlogcsmf(d::Uniform{(:a, :b)}, lp) = invlogcsmf(proxy(d), lp)

@inline MeasureBase.insupportof(d::Uniform{(:a, :b)}, x::Real) =
    _uniform_valid(d) && isfinite(x) && d.a ≤ x ≤ d.b
@inline MeasureBase.insupportof(::Uniform{(:a, :b)}, ::Any) = false

@inline function MeasureBase.basemeasure(d::Uniform{(:a, :b)})
    w = _uniform_valid(d) ? d.b - d.a : one(promote_type(typeof(d.a), typeof(d.b)))
    return weightedmeasure(-log(w), LebesgueBase())
end

@inline MeasureBase.logdensity_def(d::Uniform{(:a, :b)}, x) =
    zero(promote_type(typeof(d.a), typeof(d.b), MeasureBase._logd_numtype(x)))

function Base.rand(rng::Random.AbstractRNG, ::Type{T}, μ::Uniform{(:a, :b)}) where {T}
    _uniform_valid(μ) || throw(DomainError((μ.a, μ.b), "Uniform(a, b) requires finite a < b"))
    return rand(rng, T, proxy(μ))
end

Statistics.mean(::Uniform{()}) = 0.5
Statistics.var(::Uniform{()}) = 1 / 12
Statistics.std(::Uniform{()}) = sqrt(1 / 12)
Statistics.mean(d::Uniform) = mean(proxy(d))
Statistics.var(d::Uniform) = var(proxy(d))
Statistics.std(d::Uniform) = std(proxy(d))

MeasureBase.smf(::Uniform{()}, x) = smf(StdUniform(), x)
MeasureBase.invsmf(::Uniform{()}, p) = invsmf(StdUniform(), p)
@inline function MeasureBase.invsmf(d::Uniform{(:a, :b)}, p::Real)
    _uniform_valid(d) || throw(DomainError((d.a, d.b), "Uniform(a, b) requires finite a < b"))
    q = invsmf(proxy(d), p)
    return zero(p) ≤ p ≤ one(p) ? clamp(q, oftype(q, d.a), oftype(q, d.b)) : q
end

MeasureBase.preferred_stdmeasure(::Type{<:Uniform}) = MeasureBase.StdUniform
@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdUniform}, d::Uniform{()}, x) =
    MeasureBase._nan_outside(d, x, float(x))
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdUniform}, ::Uniform{()}, u) =
    MeasureBase._nan_outside(MeasureBase.StdUniform(), u, float(u))
@inline function MeasureBase.transport_to_std(
    ::Type{MeasureBase.StdUniform},
    d::Uniform{(:a, :b)},
    x,
)
    T = float(promote_type(typeof(d.a), typeof(d.b), typeof(x)))
    _uniform_valid(d) || return T(NaN)
    return MeasureBase._nan_outside(d, x, convert(T, (x - d.a) / (d.b - d.a)))
end
@inline function MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdUniform},
    d::Uniform{(:a, :b)},
    u,
)
    T = float(promote_type(typeof(d.a), typeof(d.b), typeof(u)))
    _uniform_valid(d) || return T(NaN)
    y = convert(T, muladd(d.b - d.a, u, d.a))
    clamped = clamp(y, T(d.a), T(d.b))
    return MeasureBase._nan_outside(MeasureBase.StdUniform(), u, clamped)
end
