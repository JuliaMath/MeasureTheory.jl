# ChiSq, InvChiSq, and Chi distributions

export ChiSq, InvChiSq, Chi

###############################################################################
# ChiSq(ν)

@parameterized ChiSq(ν)

@doc """
    ChiSq(ν)
    ChiSq(; ν)

Chi-squared distribution on `(0, ∞)` with degrees of freedom `ν > 0`
(equivalent to `Gamma(k = ν / 2, σ = 2)`).
Keyword aliases: `df` / `nu` / `k` → `ν`.
""" ChiSq

@kwstruct ChiSq(ν)

@kwalias ChiSq [
    df => ν
    nu => ν
    k  => ν
]

MeasureBase.mspace_flatsize(::Type{<:ChiSq}) = ()
MeasureBase.mspace_elsize(::ChiSq) = ()
MeasureBase.massof(::ChiSq) = static(1.0)
MeasureBase.insupportof(::ChiSq, x) = _ispos_real(x)

@inline function MeasureBase.basemeasure(d::ChiSq{(:ν,)})
    halfν = d.ν / 2
    weightedmeasure(-halfν * static(float(logtwo)) - loggamma(halfν), LebesgueBase())
end

@inline function MeasureBase.logdensity_def(d::ChiSq{(:ν,)}, x::Real)
    x == Inf && return oftype(float(d.ν * x), -Inf)
    _x = _pos(x)
    return _xlogy(d.ν / 2 - 1, _x) - _x / 2
end
@inline MeasureBase.logdensity_def(d::ChiSq{(:ν,)}, x) = _xlogy(d.ν / 2 - 1, x) - x / 2

Base.rand(rng::AbstractRNG, ::Type{T}, d::ChiSq{(:ν,)}) where {T} = _rand_chisq(rng, T, d.ν)

Statistics.mean(d::ChiSq{(:ν,)}) = float(d.ν)
Statistics.var(d::ChiSq{(:ν,)}) = 2 * float(d.ν)
Statistics.std(d::ChiSq{(:ν,)}) = sqrt(2 * float(d.ν))

MeasureBase.smf(d::ChiSq{(:ν,)}, x::Real) = _gamma_smf(d.ν / 2, 2, x)
MeasureBase.csmf(d::ChiSq{(:ν,)}, x::Real) = _gamma_csmf(d.ν / 2, 2, x)
MeasureBase.logsmf(d::ChiSq{(:ν,)}, x::Real) = _gamma_logsmf(d.ν / 2, 2, x)
MeasureBase.logcsmf(d::ChiSq{(:ν,)}, x::Real) = _gamma_logcsmf(d.ν / 2, 2, x)
MeasureBase.invsmf(d::ChiSq{(:ν,)}, p::Real) = _gamma_invsmf(d.ν / 2, 2, p)
MeasureBase.invcsmf(d::ChiSq{(:ν,)}, q::Real) = _gamma_invcsmf(d.ν / 2, 2, q)

MeasureBase.preferred_stdmeasure(::Type{<:ChiSq}) = MeasureBase.StdLogistic
@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::ChiSq{(:ν,)}, x) =
    MeasureBase._nan_outside(d, x, _gamma_to_stdlogistic(d.ν / 2, 2, x))
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, d::ChiSq{(:ν,)}, l) =
    _gamma_from_stdlogistic(d.ν / 2, 2, l)

###############################################################################
# InvChiSq(ν) — unscaled inverse-chi-squared (1 / ChiSq(ν))

@parameterized InvChiSq(ν)

@doc """
    InvChiSq(ν)
    InvChiSq(; ν)

Unscaled inverse-chi-squared distribution on `(0, ∞)` (`1 / X ~ ChiSq(ν)`,
equivalent to `InverseGamma(k = ν / 2, σ = 1 / 2)`).
Keyword aliases: `df` / `nu` / `k` → `ν`.
""" InvChiSq

@kwstruct InvChiSq(ν)

@kwalias InvChiSq [
    df => ν
    nu => ν
    k  => ν
]

MeasureBase.mspace_flatsize(::Type{<:InvChiSq}) = ()
MeasureBase.mspace_elsize(::InvChiSq) = ()
MeasureBase.massof(::InvChiSq) = static(1.0)
MeasureBase.insupportof(::InvChiSq, x) = _ispos_real(x)

@inline function MeasureBase.basemeasure(d::InvChiSq{(:ν,)})
    halfν = d.ν / 2
    weightedmeasure(-halfν * static(float(logtwo)) - loggamma(halfν), LebesgueBase())
end

@inline function MeasureBase.logdensity_def(d::InvChiSq{(:ν,)}, x::Real)
    x == Inf && return oftype(float(d.ν * x), -Inf)
    _x = _pos(x)
    return -(d.ν / 2 + 1) * log(_x) - inv(_x) / 2
end
@inline MeasureBase.logdensity_def(d::InvChiSq{(:ν,)}, x) = -(d.ν / 2 + 1) * log(x) - inv(x) / 2

Base.rand(rng::AbstractRNG, ::Type{T}, d::InvChiSq{(:ν,)}) where {T} =
    _rand_invgamma(rng, T, d.ν / 2, 0.5)

function Statistics.mean(d::InvChiSq{(:ν,)})
    T = float(typeof(d.ν))
    return d.ν > 2 ? inv(T(d.ν - 2)) : T(Inf)
end
function Statistics.var(d::InvChiSq{(:ν,)})
    T = float(typeof(d.ν))
    return d.ν > 4 ? 2 / (T(d.ν - 2)^2 * T(d.ν - 4)) : T(Inf)
end
Statistics.std(d::InvChiSq) = sqrt(var(d))

function MeasureBase.smf(d::InvChiSq{(:ν,)}, x::Real)
    T = float(promote_type(typeof(d.ν), typeof(x)))
    isnan(x) && return T(NaN)
    _primal_val(x) <= 0 && return zero(T)
    isinf(_primal_val(x)) && return one(T)
    return convert(T, _gamma_csmf(d.ν / 2, 2, inv(x)))
end
function MeasureBase.csmf(d::InvChiSq{(:ν,)}, x::Real)
    T = float(promote_type(typeof(d.ν), typeof(x)))
    isnan(x) && return T(NaN)
    _primal_val(x) <= 0 && return one(T)
    isinf(_primal_val(x)) && return zero(T)
    return convert(T, _gamma_smf(d.ν / 2, 2, inv(x)))
end
function MeasureBase.logsmf(d::InvChiSq{(:ν,)}, x::Real)
    T = float(promote_type(typeof(d.ν), typeof(x)))
    isnan(x) && return T(NaN)
    _primal_val(x) <= 0 && return T(-Inf)
    isinf(_primal_val(x)) && return zero(T)
    return convert(T, _gamma_logcsmf(d.ν / 2, 2, inv(x)))
end
function MeasureBase.logcsmf(d::InvChiSq{(:ν,)}, x::Real)
    T = float(promote_type(typeof(d.ν), typeof(x)))
    isnan(x) && return T(NaN)
    _primal_val(x) <= 0 && return zero(T)
    isinf(_primal_val(x)) && return T(-Inf)
    return convert(T, _gamma_logsmf(d.ν / 2, 2, inv(x)))
end
function MeasureBase.invsmf(d::InvChiSq{(:ν,)}, p::Real)
    T = float(promote_type(typeof(d.ν), typeof(p)))
    (isnan(p) || _primal_val(p) < 0 || _primal_val(p) > 1) && return T(NaN)
    iszero(_primal_val(p)) && return zero(T)
    isone(_primal_val(p)) && return T(Inf)
    return convert(T, inv(_gamma_invcsmf(d.ν / 2, 2, p)))
end
function MeasureBase.invcsmf(d::InvChiSq{(:ν,)}, q::Real)
    T = float(promote_type(typeof(d.ν), typeof(q)))
    (isnan(q) || _primal_val(q) < 0 || _primal_val(q) > 1) && return T(NaN)
    iszero(_primal_val(q)) && return T(Inf)
    isone(_primal_val(q)) && return zero(T)
    return convert(T, inv(_gamma_invsmf(d.ν / 2, 2, q)))
end

MeasureBase.preferred_stdmeasure(::Type{<:InvChiSq}) = MeasureBase.StdLogistic
@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::InvChiSq{(:ν,)}, x) =
    MeasureBase._nan_outside(d, x, _invgamma_to_stdlogistic(d.ν / 2, 0.5, x))
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, d::InvChiSq{(:ν,)}, l) =
    _invgamma_from_stdlogistic(d.ν / 2, 0.5, l)

###############################################################################
# Chi(ν) — sqrt(ChiSq(ν))

@parameterized Chi(ν)

@doc """
    Chi(ν)
    Chi(; ν)

Chi distribution on `(0, ∞)` with degrees of freedom `ν > 0` (`X = √Y` for
`Y ~ ChiSq(ν)`, Euclidean norm of a `ν`-dimensional standard normal vector).
Keyword aliases: `df` / `nu` / `k` → `ν`.
""" Chi

@kwstruct Chi(ν)

@kwalias Chi [
    df => ν
    nu => ν
    k  => ν
]

MeasureBase.mspace_flatsize(::Type{<:Chi}) = ()
MeasureBase.mspace_elsize(::Chi) = ()
MeasureBase.massof(::Chi) = static(1.0)
MeasureBase.insupportof(::Chi, x) = _ispos_real(x)

@inline function MeasureBase.basemeasure(d::Chi{(:ν,)})
    halfν = d.ν / 2
    weightedmeasure((1 - halfν) * static(float(logtwo)) - loggamma(halfν), LebesgueBase())
end

@inline function MeasureBase.logdensity_def(d::Chi{(:ν,)}, x::Real)
    x == Inf && return oftype(float(d.ν * x), -Inf)
    _x = _pos(x)
    return _xlogy(d.ν - 1, _x) - 0.5 * abs2(float(_x))
end
@inline MeasureBase.logdensity_def(d::Chi{(:ν,)}, x) = _xlogy(d.ν - 1, x) - 0.5 * abs2(float(x))

Base.rand(rng::AbstractRNG, ::Type{T}, d::Chi{(:ν,)}) where {T} = _rand_chi(rng, T, d.ν)

function Statistics.mean(d::Chi{(:ν,)})
    T = float(typeof(d.ν))
    ν = T(d.ν)
    if _primal_val(ν) >= 1e4
        iv = inv(ν)
        return sqrt(ν) * (one(T) - iv / 4 + iv^2 / 32 + 5 * iv^3 / 128 - 21 * iv^4 / 2048)
    end
    return sqrt(T(2)) * exp(loggamma((ν + one(T)) / 2) - loggamma(ν / 2))
end
function Statistics.var(d::Chi{(:ν,)})
    T = float(typeof(d.ν))
    ν = T(d.ν)
    if _primal_val(ν) >= 1e4
        iv = inv(ν)
        return T(0.5) - iv / 8 - iv^2 / 16 + 5 * iv^3 / 128
    end
    return max(zero(T), ν - mean(d)^2)
end
Statistics.std(d::Chi{(:ν,)}) = sqrt(var(d))

function MeasureBase.smf(d::Chi{(:ν,)}, x::Real)
    T = float(promote_type(typeof(d.ν), typeof(x)))
    isnan(x) && return T(NaN)
    _primal_val(x) <= 0 && return zero(T)
    return convert(T, _gamma_smf(d.ν / 2, 2, abs2(float(x))))
end
function MeasureBase.csmf(d::Chi{(:ν,)}, x::Real)
    T = float(promote_type(typeof(d.ν), typeof(x)))
    isnan(x) && return T(NaN)
    _primal_val(x) <= 0 && return one(T)
    return convert(T, _gamma_csmf(d.ν / 2, 2, abs2(float(x))))
end
function MeasureBase.logsmf(d::Chi{(:ν,)}, x::Real)
    T = float(promote_type(typeof(d.ν), typeof(x)))
    isnan(x) && return T(NaN)
    _primal_val(x) <= 0 && return T(-Inf)
    return convert(T, _gamma_logsmf(d.ν / 2, 2, abs2(float(x))))
end
function MeasureBase.logcsmf(d::Chi{(:ν,)}, x::Real)
    T = float(promote_type(typeof(d.ν), typeof(x)))
    isnan(x) && return T(NaN)
    _primal_val(x) <= 0 && return zero(T)
    return convert(T, _gamma_logcsmf(d.ν / 2, 2, abs2(float(x))))
end
function MeasureBase.invsmf(d::Chi{(:ν,)}, p::Real)
    T = float(promote_type(typeof(d.ν), typeof(p)))
    (isnan(p) || _primal_val(p) < 0 || _primal_val(p) > 1) && return T(NaN)
    iszero(_primal_val(p)) && return zero(T)
    isone(_primal_val(p)) && return T(Inf)
    return convert(T, sqrt(_gamma_invsmf(d.ν / 2, 2, p)))
end
function MeasureBase.invcsmf(d::Chi{(:ν,)}, q::Real)
    T = float(promote_type(typeof(d.ν), typeof(q)))
    (isnan(q) || _primal_val(q) < 0 || _primal_val(q) > 1) && return T(NaN)
    iszero(_primal_val(q)) && return T(Inf)
    isone(_primal_val(q)) && return zero(T)
    return convert(T, sqrt(_gamma_invcsmf(d.ν / 2, 2, q)))
end

MeasureBase.preferred_stdmeasure(::Type{<:Chi}) = MeasureBase.StdLogistic
@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::Chi{(:ν,)}, x) =
    MeasureBase._nan_outside(d, x, _chi_to_stdlogistic(d.ν, x))
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, d::Chi{(:ν,)}, l) =
    _chi_from_stdlogistic(d.ν, l)
