# Kumaraswamy distribution on (0, 1)

export Kumaraswamy

@parameterized Kumaraswamy(α, β)

@doc """
    Kumaraswamy(α, β)
    Kumaraswamy(; α, β)

Kumaraswamy distribution on `(0, 1)` with shape parameters `α > 0, β > 0`,
density `α β x^(α - 1) (1 - x^α)^(β - 1)`, and closed-form CDF `1 - (1 - x^α)^β`.
Keyword aliases: `a` / `alpha` → `α`, `b` / `beta` → `β`.
""" Kumaraswamy

@kwstruct Kumaraswamy(α, β)

@kwalias Kumaraswamy [
    a     => α
    alpha => α
    b     => β
    beta  => β
]

MeasureBase.mspace_flatsize(::Type{<:Kumaraswamy}) = ()
MeasureBase.mspace_elsize(::Kumaraswamy) = ()
MeasureBase.massof(::Kumaraswamy) = static(1.0)
MeasureBase.insupportof(::Kumaraswamy, x) = _isopen_unit(x)

@inline function MeasureBase.basemeasure(d::Kumaraswamy{(:α, :β)})
    weightedmeasure(log(d.α) + log(d.β), LebesgueBase())
end

@inline function MeasureBase.logdensity_def(d::Kumaraswamy{(:α, :β)}, x)
    _x = _open_unit(x)
    return _xlogy(d.α - 1, _x) + _mul_logp(d.β - 1, LogExpFunctions.log1mexp(d.α * log(_x)))
end

function Base.rand(rng::AbstractRNG, ::Type{T}, d::Kumaraswamy{(:α, :β)}) where {T}
    FT = T <: AbstractFloat ? T : Float64
    (_ispos_real(d.α) && _ispos_real(d.β)) ||
        throw(DomainError((d.α, d.β), "Kumaraswamy requires α > 0 and β > 0"))
    e = rng isa ConstantRNG ? FT(logtwo) : randexp(rng, FT)
    raw = convert(FT, (-expm1(-e / FT(d.β)))^inv(FT(d.α)))
    return clamp(raw, nextfloat(zero(FT)), prevfloat(one(FT)))
end

MeasureBase.testvalue(::Type{T}, ::Kumaraswamy) where {T} = _convert_realtype(T, 0.5)

function Statistics.mean(d::Kumaraswamy{(:α, :β)})
    (α, β) = (d.α, d.β)
    return exp(log(β) + logbeta(1 + inv(α), β))
end

function Statistics.var(d::Kumaraswamy{(:α, :β)})
    (α, β) = (d.α, d.β)
    m1 = exp(log(β) + logbeta(1 + inv(α), β))
    m2 = exp(log(β) + logbeta(1 + 2 / α, β))
    return max(zero(m1), m2 - m1^2)
end
Statistics.std(d::Kumaraswamy) = sqrt(var(d))

function MeasureBase.smf(d::Kumaraswamy{(:α, :β)}, x::Real)
    T = float(promote_type(typeof(d.α), typeof(d.β), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ zero(x) && return zero(T)
    x ≥ one(x) && return one(T)
    return convert(T, -expm1(d.β * LogExpFunctions.log1mexp(d.α * log(x))))
end

function MeasureBase.csmf(d::Kumaraswamy{(:α, :β)}, x::Real)
    T = float(promote_type(typeof(d.α), typeof(d.β), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ zero(x) && return one(T)
    x ≥ one(x) && return zero(T)
    return convert(T, exp(d.β * LogExpFunctions.log1mexp(d.α * log(x))))
end

function MeasureBase.invsmf(d::Kumaraswamy{(:α, :β)}, p::Real)
    T = float(promote_type(typeof(d.α), typeof(d.β), typeof(p)))
    (isnan(p) || p < zero(p) || p > one(p)) && return T(NaN)
    iszero(p) && return zero(T)
    isone(p) && return one(T)
    return convert(T, (-expm1(log1p(-p) / d.β))^inv(d.α))
end

function MeasureBase.invcsmf(d::Kumaraswamy{(:α, :β)}, q::Real)
    T = float(promote_type(typeof(d.α), typeof(d.β), typeof(q)))
    (isnan(q) || q < zero(q) || q > one(q)) && return T(NaN)
    iszero(q) && return one(T)
    isone(q) && return zero(T)
    return convert(T, (-expm1(log(q) / d.β))^inv(d.α))
end

MeasureBase.preferred_stdmeasure(::Type{<:Kumaraswamy}) = MeasureBase.StdExponential

@inline function MeasureBase.transport_to_std(
    ::Type{MeasureBase.StdExponential},
    d::Kumaraswamy{(:α, :β)},
    x,
)
    _x = _open_unit(x)
    MeasureBase._nan_outside(d, x, float(-d.β * LogExpFunctions.log1mexp(d.α * log(_x))))
end

@inline function MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdExponential},
    d::Kumaraswamy{(:α, :β)},
    e,
)
    fe = float(e)
    T = float(promote_type(typeof(d.α), typeof(d.β), typeof(fe)))
    (isnan(fe) || fe ≤ zero(fe)) && return T(NaN)
    R = float(typeof(_primal_val(zero(T))))
    u = clamp(T(-expm1(-fe / d.β))^inv(T(d.α)), nextfloat(zero(R)), prevfloat(one(R)))
    return u
end
