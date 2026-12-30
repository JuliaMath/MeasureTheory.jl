# ChiSq, InvChiSq, and Chi distributions

export ChiSq, InvChiSq, Chi

###############################################################################
# ChiSq(ν)

@parameterized ChiSq(ν)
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

Base.rand(rng::AbstractRNG, T::Type, d::ChiSq{(:ν,)}) = _dist_rand(rng, T, Dists.Chisq(d.ν))

Statistics.mean(d::ChiSq{(:ν,)}) = float(d.ν)
Statistics.var(d::ChiSq{(:ν,)}) = 2 * float(d.ν)
Statistics.std(d::ChiSq{(:ν,)}) = sqrt(2 * float(d.ν))

function MeasureBase.smf(d::ChiSq{(:ν,)}, x::Real)
    T = float(promote_type(typeof(d.ν), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ zero(x) && return zero(T)
    return convert(T, MeasureBase.smf(Dists.Chisq(d.ν; check_args = false), x))
end
function MeasureBase.csmf(d::ChiSq{(:ν,)}, x::Real)
    T = float(promote_type(typeof(d.ν), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ zero(x) && return one(T)
    return convert(T, MeasureBase.csmf(Dists.Chisq(d.ν; check_args = false), x))
end
MeasureBase.invsmf(d::ChiSq{(:ν,)}, p::Real) =
    MeasureBase.invsmf(Dists.Chisq(d.ν; check_args = false), p)
MeasureBase.invcsmf(d::ChiSq{(:ν,)}, q::Real) =
    MeasureBase.invcsmf(Dists.Chisq(d.ν; check_args = false), q)

distproxy(d::ChiSq{(:ν,)}) = Dists.Chisq(d.ν)

MeasureBase.preferred_stdmeasure(::Type{<:ChiSq}) = MeasureBase.StdLogistic
@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::ChiSq{(:ν,)}, x) =
    MeasureBase.transport_to_std(MeasureBase.StdLogistic, Dists.Chisq(d.ν; check_args = false), x)
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, d::ChiSq{(:ν,)}, l) =
    MeasureBase.transport_from_std(MeasureBase.StdLogistic, Dists.Chisq(d.ν; check_args = false), l)

###############################################################################
# InvChiSq(ν) — unscaled inverse-chi-squared (1 / ChiSq(ν))

@parameterized InvChiSq(ν)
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
    return -(d.ν / 2 + 1) * log(_x) - inv(2 * _x)
end
@inline MeasureBase.logdensity_def(d::InvChiSq{(:ν,)}, x) = -(d.ν / 2 + 1) * log(x) - inv(2 * x)

Base.rand(rng::AbstractRNG, T::Type, d::InvChiSq{(:ν,)}) =
    _dist_rand(rng, T, Dists.InverseGamma(d.ν / 2, 0.5))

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
    x ≤ zero(x) && return zero(T)
    isinf(x) && return one(T)
    return convert(T, MeasureBase.csmf(Dists.Chisq(d.ν; check_args = false), inv(x)))
end
function MeasureBase.csmf(d::InvChiSq{(:ν,)}, x::Real)
    T = float(promote_type(typeof(d.ν), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ zero(x) && return one(T)
    isinf(x) && return zero(T)
    return convert(T, MeasureBase.smf(Dists.Chisq(d.ν; check_args = false), inv(x)))
end
function MeasureBase.invsmf(d::InvChiSq{(:ν,)}, p::Real)
    T = float(promote_type(typeof(d.ν), typeof(p)))
    (isnan(p) || p < zero(p) || p > one(p)) && return T(NaN)
    iszero(p) && return zero(T)
    isone(p) && return T(Inf)
    return convert(T, inv(MeasureBase.invcsmf(Dists.Chisq(d.ν; check_args = false), p)))
end
function MeasureBase.invcsmf(d::InvChiSq{(:ν,)}, q::Real)
    T = float(promote_type(typeof(d.ν), typeof(q)))
    (isnan(q) || q < zero(q) || q > one(q)) && return T(NaN)
    iszero(q) && return T(Inf)
    isone(q) && return zero(T)
    return convert(T, inv(MeasureBase.invsmf(Dists.Chisq(d.ν; check_args = false), q)))
end

distproxy(d::InvChiSq{(:ν,)}) = Dists.InverseGamma(d.ν / 2, 0.5)

MeasureBase.preferred_stdmeasure(::Type{<:InvChiSq}) = MeasureBase.StdLogistic
@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::InvChiSq{(:ν,)}, x) =
    MeasureBase.transport_to_std(
        MeasureBase.StdLogistic,
        Dists.InverseGamma(d.ν / 2, 0.5; check_args = false),
        x,
    )
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, d::InvChiSq{(:ν,)}, l) =
    MeasureBase.transport_from_std(
        MeasureBase.StdLogistic,
        Dists.InverseGamma(d.ν / 2, 0.5; check_args = false),
        l,
    )

###############################################################################
# Chi(ν) — sqrt(ChiSq(ν))

@parameterized Chi(ν)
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
    return _xlogy(d.ν - 1, _x) - 0.5 * _x^2
end
@inline MeasureBase.logdensity_def(d::Chi{(:ν,)}, x) = _xlogy(d.ν - 1, x) - 0.5 * x^2

Base.rand(rng::AbstractRNG, T::Type, d::Chi{(:ν,)}) = _dist_rand(rng, T, Dists.Chi(d.ν))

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
    x ≤ zero(x) && return zero(T)
    return convert(T, MeasureBase.smf(Dists.Chisq(d.ν; check_args = false), x^2))
end
function MeasureBase.csmf(d::Chi{(:ν,)}, x::Real)
    T = float(promote_type(typeof(d.ν), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ zero(x) && return one(T)
    return convert(T, MeasureBase.csmf(Dists.Chisq(d.ν; check_args = false), x^2))
end
function MeasureBase.invsmf(d::Chi{(:ν,)}, p::Real)
    T = float(promote_type(typeof(d.ν), typeof(p)))
    (isnan(p) || p < zero(p) || p > one(p)) && return T(NaN)
    iszero(p) && return zero(T)
    isone(p) && return T(Inf)
    return convert(T, sqrt(MeasureBase.invsmf(Dists.Chisq(d.ν; check_args = false), p)))
end
function MeasureBase.invcsmf(d::Chi{(:ν,)}, q::Real)
    T = float(promote_type(typeof(d.ν), typeof(q)))
    (isnan(q) || q < zero(q) || q > one(q)) && return T(NaN)
    iszero(q) && return T(Inf)
    isone(q) && return zero(T)
    return convert(T, sqrt(MeasureBase.invcsmf(Dists.Chisq(d.ν; check_args = false), q)))
end

distproxy(d::Chi{(:ν,)}) = Dists.Chi(d.ν)

MeasureBase.preferred_stdmeasure(::Type{<:Chi}) = MeasureBase.StdLogistic
@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::Chi{(:ν,)}, x) =
    MeasureBase.transport_to_std(MeasureBase.StdLogistic, Dists.Chi(d.ν; check_args = false), x)
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, d::Chi{(:ν,)}, l) =
    MeasureBase.transport_from_std(MeasureBase.StdLogistic, Dists.Chi(d.ν; check_args = false), l)
