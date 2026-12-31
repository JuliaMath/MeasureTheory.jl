# Geometric distribution on {0, 1, 2, ...}
# Conventions: `p` is the counted-event probability (matching `NegativeBinomial(1, p)`),
# so P(Y = y) = p^y * (1 - p) and E[Y] = μ = p / (1 - p) increases with `p`, `logitp`, `probitp`, `μ`, `logμ`.

export Geometric

@parameterized Geometric(p)

@doc """
    Geometric()
    Geometric(p)
    Geometric(; kwargs...)

Geometric count distribution on `{0, 1, 2, ...}` with PMF `(1 - p) * p^y`
(matching `NegativeBinomial(1, p)` with counted-event probability `p ∈ [0, 1)`
and mean `μ = p / (1 - p)`), supporting `()`, `(p,)`, `(logitp,)`, `(probitp,)`,
`(μ,)`, and `(logμ,)`.
Keyword aliases: `mean` / `mu` → `μ`, `logmean` / `logmu` → `logμ`.
""" Geometric

@kwstruct Geometric()
@kwstruct Geometric(p)
@kwstruct Geometric(logitp)
@kwstruct Geometric(probitp)
@kwstruct Geometric(μ)
@kwstruct Geometric(logμ)

@kwalias Geometric [
    mean    => μ
    mu      => μ
    logmean => logμ
    logmu   => logμ
]

MeasureBase.mspace_flatsize(::Type{<:Geometric}) = ()
MeasureBase.mspace_elsize(::Geometric) = ()
MeasureBase.massof(::Geometric) = static(1.0)
MeasureBase.basemeasure(::Geometric) = CountingBase()
MeasureBase.testvalue(::Type{T}, ::Geometric) where {T} = 0

@inline _geom_valid_params(::Geometric{()}) = true
@inline _geom_valid_params(d::Geometric{(:p,)}) =
    d.p isa Real && zero(d.p) <= d.p < one(d.p)
@inline _geom_valid_params(d::Geometric{(:logitp,)}) =
    d.logitp isa Real && !isnan(d.logitp) && d.logitp < Inf
@inline _geom_valid_params(d::Geometric{(:probitp,)}) =
    d.probitp isa Real && !isnan(d.probitp) && d.probitp < Inf
@inline _geom_valid_params(d::Geometric{(:μ,)}) = _isnonneg_real(d.μ)
@inline _geom_valid_params(d::Geometric{(:logμ,)}) =
    d.logμ isa Real && !isnan(d.logμ) && d.logμ < Inf

@inline MeasureBase.insupportof(d::Geometric, x) =
    _geom_valid_params(d) && _is_int(x) && x >= 0

@inline MeasureBase.logdensity_def(::Geometric{()}, y) =
    -_succ(_nonneg(y)) * static(float(logtwo))

@inline function MeasureBase.logdensity_def(d::Geometric{(:p,)}, y)
    _y = _nonneg(y)
    p = _unit(d.p)
    return _xlogy(_y, p) + log1p(-p)
end

@inline function MeasureBase.logdensity_def(d::Geometric{(:logitp,)}, y)
    _y = _nonneg(y)
    η = d.logitp
    return _mul_logp(_y, -_log1pexp(-η)) - _log1pexp(η)
end

@inline function MeasureBase.logdensity_def(d::Geometric{(:probitp,)}, y)
    _y = _nonneg(y)
    z = d.probitp
    return _mul_logp(_y, _probit_logp(z)) + _probit_log1mp(z)
end

@inline function MeasureBase.logdensity_def(d::Geometric{(:μ,)}, y)
    _y = _nonneg(y)
    μ = _nonneg(d.μ)
    return μ <= one(μ) ? (_xlogy(_y, μ) - _succ(_y) * log1p(μ)) :
           (-_mul_logp(_y, log1p(inv(μ))) - log1p(μ))
end

@inline function MeasureBase.logdensity_def(d::Geometric{(:logμ,)}, y)
    _y = _nonneg(y)
    η = d.logμ
    return _mul_logp(_y, -_log1pexp(-η)) - _log1pexp(η)
end

# Decay rate γ = -log(p) >= 0 (Inf when p == 0)
@inline _geom_neglogp(::Geometric{()}) = float(logtwo)
@inline _geom_neglogp(d::Geometric{(:p,)}) =
    d.p <= zero(d.p) ? oftype(float(d.p), Inf) : -log(float(d.p))
@inline _geom_neglogp(d::Geometric{(:logitp,)}) = LogExpFunctions.log1pexp(-float(d.logitp))
@inline _geom_neglogp(d::Geometric{(:probitp,)}) = -_probit_logp(float(d.probitp))
@inline _geom_neglogp(d::Geometric{(:μ,)}) =
    d.μ <= zero(d.μ) ? oftype(float(d.μ), Inf) : log1p(inv(float(d.μ)))
@inline _geom_neglogp(d::Geometric{(:logμ,)}) = LogExpFunctions.log1pexp(-float(d.logμ))

function Base.rand(rng::AbstractRNG, ::Type{T}, d::Geometric) where {T}
    _geom_valid_params(d) ||
        throw(DomainError(paramsof(d), "Invalid Geometric parameters"))
    rng isa ConstantRNG && return 0
    γ = _geom_neglogp(d)
    γ > zero(γ) ||
        throw(DomainError(paramsof(d), "Geometric requires p < 1 (positive decay rate)"))
    isinf(γ) && return 0
    FT = T <: AbstractFloat ? T : Float64
    val = randexp(rng, FT) / γ
    val >= FT(typemax(Int)) && return typemax(Int)
    return floor(Int, val)
end

Statistics.mean(::Geometric{()}) = 1.0
Statistics.mean(d::Geometric{(:p,)}) = d.p / (one(d.p) - d.p)
Statistics.mean(d::Geometric{(:logitp,)}) = exp(d.logitp)
function Statistics.mean(d::Geometric{(:probitp,)})
    return Φ(d.probitp) / Φ(-d.probitp)
end
Statistics.mean(d::Geometric{(:μ,)}) = float(d.μ)
Statistics.mean(d::Geometric{(:logμ,)}) = exp(d.logμ)

Statistics.var(::Geometric{()}) = 2.0
Statistics.var(d::Geometric{(:p,)}) = d.p / (one(d.p) - d.p)^2
function Statistics.var(d::Geometric{(:logitp,)})
    m = exp(d.logitp)
    return m * (one(m) + m)
end
function Statistics.var(d::Geometric{(:probitp,)})
    q = Φ(-d.probitp)
    return Φ(d.probitp) / q^2
end
Statistics.var(d::Geometric{(:μ,)}) = float(d.μ * (one(d.μ) + d.μ))
function Statistics.var(d::Geometric{(:logμ,)})
    m = exp(d.logμ)
    return m * (one(m) + m)
end
Statistics.std(d::Geometric) = sqrt(var(d))

function MeasureBase.smf(d::Geometric, x::Real)
    γ = _geom_neglogp(d)
    T = float(promote_type(typeof(γ), typeof(x)))
    isnan(x) && return T(NaN)
    x < zero(x) && return zero(T)
    isinf(x) && return one(T)
    isinf(γ) && return one(T)
    k = T(floor(x))
    return convert(T, -expm1(-(k + 1) * γ))
end

function _tail_smf(d::Geometric, x::Real)
    γ = _geom_neglogp(d)
    T = float(promote_type(typeof(γ), typeof(x)))
    isnan(x) && return T(NaN)
    x < zero(x) && return one(T)
    isinf(x) && return zero(T)
    isinf(γ) && return zero(T)
    k = T(floor(x))
    return convert(T, exp(-(k + 1) * γ))
end

function MeasureBase.smf(d::Geometric, x::Real, y::Real)
    γ = _geom_neglogp(d)
    T = float(promote_type(typeof(γ), typeof(x), typeof(y)))
    (isnan(x) || isnan(y)) && return T(NaN)
    kx = x < zero(x) ? -one(T) : T(floor(x))
    ky = y < zero(y) ? -one(T) : T(floor(y))
    kx == ky && return zero(T)
    kx > ky && return -MeasureBase.smf(d, y, x)
    isinf(γ) && return kx < zero(T) ? one(T) : zero(T)
    isinf(ky) && return convert(T, exp(-(kx + one(T)) * γ))
    return convert(T, exp(-(kx + one(T)) * γ) * (-expm1(-(ky - kx) * γ)))
end

@inline function _geom_cdf_ge(d::Geometric, k::Int, qf::T) where {T}
    return qf > T(0.5) ? (_tail_smf(d, k) <= one(T) - qf) : (smf(d, k) >= qf)
end

function MeasureBase.invsmf(d::Geometric, q::Real)
    isnan(q) && return NaN
    _geom_valid_params(d) ||
        throw(DomainError(paramsof(d), "Invalid Geometric parameters"))
    γ = _geom_neglogp(d)
    q <= zero(q) && return 0
    q >= one(q) && return Inf
    isinf(γ) && return 0
    γ <= zero(γ) && return Inf
    T = float(promote_type(typeof(γ), typeof(q)))
    qf = convert(T, q)
    est = max(zero(T), ceil(-log1p(-qf) / γ) - one(T))
    est >= T(typemax(Int) - 16) && return typemax(Int)
    k = Int(est)
    steps = 0
    while steps < 64 && k > 0 && smf(d, k - 1) >= qf
        k -= 1
        steps += 1
    end
    steps = 0
    while steps < 64 && k < typemax(Int) && smf(d, k) < qf
        k += 1
        steps += 1
    end
    return k
end

function MeasureBase.invsmf(d::Geometric, a::Real, Δq::Real)
    (isnan(a) || isnan(Δq)) && return NaN
    _geom_valid_params(d) ||
        throw(DomainError(paramsof(d), "Invalid Geometric parameters"))
    γ = _geom_neglogp(d)
    T = float(promote_type(typeof(γ), typeof(a), typeof(Δq)))
    if isinf(a)
        if signbit(a)
            return Δq <= zero(Δq) ? 0 : invsmf(d, Δq)
        else
            Δq >= zero(Δq) && return Inf
            isinf(γ) && return 0
            γ <= zero(γ) && return Inf
            mdq = -convert(T, Δq)
            mdq >= one(T) && return 0
            est = max(zero(T), ceil(-log(mdq) / γ) - one(T))
            est >= T(typemax(Int) - 16) && return typemax(Int)
            k = Int(est)
            tol = 4 * eps(T) * mdq
            steps = 0
            while steps < 64 && k < typemax(Int) && _tail_smf(d, k) > mdq + tol
                k += 1
                steps += 1
            end
            steps = 0
            while steps < 64 && k > 0 && _tail_smf(d, k - 1) <= mdq + tol
                k -= 1
                steps += 1
            end
            return k
        end
    end
    if isinf(γ)
        if a < zero(a)
            return Δq <= zero(Δq) ? 0 : (Δq > one(Δq) ? Inf : 0)
        else
            return Δq > zero(Δq) ? Inf : 0
        end
    end
    γ <= zero(γ) && return Δq <= zero(Δq) && a < zero(a) ? 0 : Inf
    af = T(floor(a))
    if iszero(Δq)
        af < zero(T) && return 0
        af >= T(typemax(Int)) && return typemax(Int)
        return Int(af)
    end
    if Δq > zero(Δq)
        rem = af < zero(T) ? one(T) : exp(-(af + one(T)) * γ)
        T(Δq) >= rem && return Inf
        ratio = clamp(T(Δq) / rem, zero(T), prevfloat(one(T)))
        step_f = max(one(T), ceil(-log1p(-ratio) / γ))
        kf = (af < zero(T) ? -one(T) : af) + step_f
        kf >= T(typemax(Int) - 16) && return typemax(Int)
        k = Int(kf)
        k_min = af < zero(T) ? 0 : (af >= T(typemax(Int) - 1) ? typemax(Int) : Int(af) + 1)
        tol = 4 * eps(T) * T(Δq)
        thresh = max(T(Δq) - tol, T(Δq) / 2, nextfloat(zero(T)))
        steps = 0
        while steps < 64 && k > k_min && MeasureBase.smf(d, a, k - 1) >= thresh
            k -= 1
            steps += 1
        end
        steps = 0
        while steps < 64 && k < typemax(Int) && MeasureBase.smf(d, a, k) < thresh
            k += 1
            steps += 1
        end
        return k
    else
        af < zero(T) && return 0
        mdq = -T(Δq)
        sa = exp(-(af + one(T)) * γ)
        fa = sa > T(0.5) ? -expm1(-(af + one(T)) * γ) : one(T) - sa
        mdq >= fa && return 0
        s_target = sa + mdq
        est = max(zero(T), ceil(-log(s_target) / γ) - one(T))
        est >= T(typemax(Int) - 16) && return typemax(Int)
        k = Int(est)
        k_max = af >= T(typemax(Int)) ? typemax(Int) : Int(af)
        tol = 4 * eps(T) * mdq
        steps = 0
        while steps < 64 && k < k_max && MeasureBase.smf(d, k, a) > mdq + tol
            k += 1
            steps += 1
        end
        steps = 0
        while steps < 64 && k > 0 && MeasureBase.smf(d, k - 1, a) <= mdq + tol
            k -= 1
            steps += 1
        end
        return k
    end
end
