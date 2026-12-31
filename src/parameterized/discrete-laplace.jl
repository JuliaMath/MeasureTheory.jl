# DiscreteLaplace (two-sided geometric) distribution on Z
# P(Y = k) = ((1 - p) / (1 + p)) * p^|k - μ|, where p = exp(-1 / σ) = exp(-λ) in [0, 1).

export DiscreteLaplace

@parameterized DiscreteLaplace(σ)

@doc """
    DiscreteLaplace()
    DiscreteLaplace(σ)
    DiscreteLaplace(μ::Integer, σ::Real)
    DiscreteLaplace(; kwargs...)

Discrete Laplace (two-sided geometric) distribution on `ℤ` with integer center
`μ ∈ ℤ` (default `0`) and decay parameterizations:

- `σ ≥ 0`: scale (`p = exp(-1 / σ)`, degenerating to `Dirac(μ)` at `σ = 0`)
- `λ > 0`: decay rate (`p = exp(-λ)`)
- `p ∈ [0, 1)`: tail ratio with PMF `((1 - p) / (1 + p)) * p^|k - μ|`

Keyword aliases: `location` / `mu` → `μ`, `scale` / `sigma` → `σ`, `rate` → `λ`.
""" DiscreteLaplace

@kwstruct DiscreteLaplace()
@kwstruct DiscreteLaplace(σ)
@kwstruct DiscreteLaplace(λ)
@kwstruct DiscreteLaplace(p)
@kwstruct DiscreteLaplace(μ, σ)
@kwstruct DiscreteLaplace(μ, λ)
@kwstruct DiscreteLaplace(μ, p)

function DiscreteLaplace(μ::Integer, σ::Real)
    μ isa Bool &&
        throw(ArgumentError("DiscreteLaplace location μ must be an integer, not Bool"))
    return DiscreteLaplace((μ = μ, σ = σ))
end

@kwalias DiscreteLaplace [
    location => μ
    mu       => μ
    scale    => σ
    sigma    => σ
    rate     => λ
]

@inline _dlap_valid_params(::DiscreteLaplace{()}) = true
@inline _dlap_valid_params(d::DiscreteLaplace{(:σ,)}) = _isnonneg_real(d.σ)
@inline _dlap_valid_params(d::DiscreteLaplace{(:λ,)}) =
    d.λ isa Real && !isnan(d.λ) && d.λ > zero(d.λ)
@inline _dlap_valid_params(d::DiscreteLaplace{(:p,)}) =
    d.p isa Real && zero(d.p) <= d.p < one(d.p)
@inline _dlap_valid_params(d::DiscreteLaplace{(:μ, :σ)}) =
    _is_int(d.μ) && _isnonneg_real(d.σ)
@inline _dlap_valid_params(d::DiscreteLaplace{(:μ, :λ)}) =
    _is_int(d.μ) && d.λ isa Real && !isnan(d.λ) && d.λ > zero(d.λ)
@inline _dlap_valid_params(d::DiscreteLaplace{(:μ, :p)}) =
    _is_int(d.μ) && d.p isa Real && zero(d.p) <= d.p < one(d.p)

@inline _dlap_mu(::Union{DiscreteLaplace{()},DiscreteLaplace{(:σ,)},DiscreteLaplace{(:λ,)},DiscreteLaplace{(:p,)}}) = 0
@inline _dlap_mu(d::Union{DiscreteLaplace{(:μ, :σ)},DiscreteLaplace{(:μ, :λ)},DiscreteLaplace{(:μ, :p)}}) = d.μ

@inline _dlap_params(::DiscreteLaplace{()}) = (0, 1.0)
@inline _dlap_params(d::DiscreteLaplace{(:σ,)}) =
    (0, iszero(_primal_val(d.σ)) ? oftype(float(d.σ), Inf) : inv(float(d.σ)))
@inline _dlap_params(d::DiscreteLaplace{(:λ,)}) = (0, float(d.λ))
@inline _dlap_params(d::DiscreteLaplace{(:p,)}) =
    (0, d.p <= zero(d.p) ? oftype(float(d.p), Inf) : -log(float(d.p)))
@inline _dlap_params(d::DiscreteLaplace{(:μ, :σ)}) =
    (d.μ, iszero(_primal_val(d.σ)) ? oftype(float(d.σ), Inf) : inv(float(d.σ)))
@inline _dlap_params(d::DiscreteLaplace{(:μ, :λ)}) = (d.μ, float(d.λ))
@inline _dlap_params(d::DiscreteLaplace{(:μ, :p)}) =
    (d.μ, d.p <= zero(d.p) ? oftype(float(d.p), Inf) : -log(float(d.p)))

MeasureBase.mspace_flatsize(::Type{<:DiscreteLaplace}) = ()
MeasureBase.mspace_elsize(::DiscreteLaplace) = ()
MeasureBase.massof(::DiscreteLaplace) = static(1.0)
MeasureBase.basemeasure(::DiscreteLaplace) = CountingBase()

@inline MeasureBase.insupportof(d::DiscreteLaplace, x) =
    _dlap_valid_params(d) && _is_int(x)

function MeasureBase.testvalue(::Type{T}, d::DiscreteLaplace) where {T}
    μ = _dlap_mu(d)
    return _is_int(μ) ? round(Int, μ) : 0
end

@inline function MeasureBase.logdensity_def(
    d::Union{DiscreteLaplace{(:p,)},DiscreteLaplace{(:μ, :p)}},
    x,
)
    μ0 = _dlap_mu(d)
    μ = _is_int(μ0) ? μ0 : 0
    p_s = (d.p isa Real && zero(d.p) <= d.p < one(d.p)) ? float(d.p) : oftype(float(d.p), 0.5)
    _x = x isa Real && isfinite(x) ? x : zero(p_s)
    return log1p(-p_s) - log1p(p_s) + _xlogy(_absdiff(_x, μ), p_s)
end

@inline function MeasureBase.logdensity_def(d::DiscreteLaplace, x)
    (μ0, λ0) = _dlap_params(d)
    μ = _is_int(μ0) ? μ0 : 0
    T = float(typeof(λ0))
    λ_s = (λ0 isa Real && !isnan(λ0) && λ0 > zero(λ0)) ? λ0 : one(T)
    _x = x isa Real && isfinite(x) ? x : zero(T)
    log_norm = isinf(λ_s) ? zero(T) : (log(-expm1(-λ_s)) - _log1pexp(-λ_s))
    return log_norm - _mul_nonneg_rate(_absdiff(_x, μ), λ_s)
end

function Base.rand(rng::AbstractRNG, ::Type{T}, d::DiscreteLaplace) where {T}
    _dlap_valid_params(d) ||
        throw(DomainError(paramsof(d), "Invalid DiscreteLaplace parameters"))
    (μ, λ) = _dlap_params(d)
    μi = round(Int, μ)
    (rng isa ConstantRNG || isinf(λ)) && return μi
    FT = T <: AbstractFloat ? T : Float64
    v1 = randexp(rng, FT) / λ
    v2 = randexp(rng, FT) / λ
    g1 = v1 >= FT(typemax(Int) ÷ 2) ? (typemax(Int) ÷ 2) : floor(Int, v1)
    g2 = v2 >= FT(typemax(Int) ÷ 2) ? (typemax(Int) ÷ 2) : floor(Int, v2)
    return μi + (g1 - g2)
end

Statistics.mean(d::DiscreteLaplace) = float(_dlap_mu(d))

function Statistics.var(d::Union{DiscreteLaplace{(:p,)},DiscreteLaplace{(:μ, :p)}})
    p = float(d.p)
    return 2 * p / (one(p) - p)^2
end
function Statistics.var(d::Union{DiscreteLaplace{(:σ,)},DiscreteLaplace{(:μ, :σ)}})
    _primal_iszero(d.σ) && return zero(float(d.σ))
    λ = inv(float(d.σ))
    p = exp(-λ)
    return 2 * p / (-expm1(-λ))^2
end
function Statistics.var(d::DiscreteLaplace)
    (_, λ) = _dlap_params(d)
    isinf(λ) && return zero(float(λ))
    p = exp(-λ)
    return 2 * p / (-expm1(-λ))^2
end
Statistics.std(d::DiscreteLaplace) = sqrt(var(d))

function MeasureBase.smf(d::DiscreteLaplace, x::Real)
    (μ, λ) = _dlap_params(d)
    T = float(promote_type(typeof(λ), typeof(x)))
    isnan(x) && return T(NaN)
    x == -Inf && return zero(T)
    x == Inf && return one(T)
    k = T(_absdiff(floor(x), μ))
    below = floor(x) < μ
    isinf(λ) && return below ? zero(T) : one(T)
    denom = one(T) + exp(-λ)
    if below
        return convert(T, exp(-k * λ) / denom)
    else
        return convert(T, one(T) - exp(-(k + 1) * λ) / denom)
    end
end

function _tail_smf(d::DiscreteLaplace, x::Real)
    (μ, λ) = _dlap_params(d)
    T = float(promote_type(typeof(λ), typeof(x)))
    isnan(x) && return T(NaN)
    x == -Inf && return one(T)
    x == Inf && return zero(T)
    k = T(_absdiff(floor(x), μ))
    below = floor(x) < μ
    isinf(λ) && return below ? one(T) : zero(T)
    denom = one(T) + exp(-λ)
    if below
        return convert(T, one(T) - exp(-k * λ) / denom)
    else
        return convert(T, exp(-(k + 1) * λ) / denom)
    end
end

function MeasureBase.smf(d::DiscreteLaplace, x::Real, y::Real)
    (μ, λ) = _dlap_params(d)
    T = float(promote_type(typeof(λ), typeof(x), typeof(y)))
    (isnan(x) || isnan(y)) && return T(NaN)
    kx = isinf(x) ? T(x) : T(floor(x)) - T(μ)
    ky = isinf(y) ? T(y) : T(floor(y)) - T(μ)
    kx == ky && return zero(T)
    kx > ky && return -MeasureBase.smf(d, y, x)
    if isinf(λ)
        return (kx < zero(T) && ky >= zero(T)) ? one(T) : zero(T)
    end
    denom = one(T) + exp(-λ)
    if ky < zero(T)
        num = isinf(kx) ? exp(ky * λ) : exp(ky * λ) * (-expm1((kx - ky) * λ))
        return convert(T, num / denom)
    elseif kx >= zero(T)
        num = isinf(ky) ? exp(-(kx + one(T)) * λ) :
              exp(-(kx + one(T)) * λ) * (-expm1((kx - ky) * λ))
        return convert(T, num / denom)
    else
        t_lo = isinf(kx) ? one(T) : -expm1(kx * λ)
        t_hi = isinf(ky) ? exp(-λ) : exp(-λ) * (-expm1(-ky * λ))
        return convert(T, (t_lo + t_hi) / denom)
    end
end

@inline function _dlap_cdf_ge(d::DiscreteLaplace, μi::Int, k::Int, qf::T) where {T}
    return k < μi ? (smf(d, k) >= qf) : (_tail_smf(d, k) <= one(T) - qf)
end

function _dlap_inv_tail(d::DiscreteLaplace, μi::Int, λ::T, sq::T) where {T}
    # Smallest integer k such that _tail_smf(d, k) <= sq (0 < sq < 1)
    denom = one(T) + exp(-λ)
    p_tail_mu = exp(-λ) / denom # _tail_smf(d, μi)
    kf = if sq >= inv(denom)
        # k < μi: 1 - exp(k_rel * λ) / denom <= sq => exp(k_rel * λ) >= (1 - sq) * denom
        T(μi) + ceil(log((one(T) - sq) * denom) / λ)
    elseif sq >= p_tail_mu
        T(μi)
    else
        T(μi) + max(zero(T), ceil(-log(sq * denom) / λ) - one(T))
    end
    kf <= T(typemin(Int) + 16) && return typemin(Int)
    kf >= T(typemax(Int) - 16) && return typemax(Int)
    k = Int(kf)
    steps = 0
    while steps < 64 && k > typemin(Int) && _tail_smf(d, k - 1) <= sq
        k -= 1
        steps += 1
    end
    steps = 0
    while steps < 64 && k < typemax(Int) && _tail_smf(d, k) > sq
        k += 1
        steps += 1
    end
    return k
end

function MeasureBase.invsmf(d::DiscreteLaplace, q::Real)
    isnan(q) && return NaN
    _dlap_valid_params(d) ||
        throw(DomainError(paramsof(d), "Invalid DiscreteLaplace parameters"))
    (μ, λ) = _dlap_params(d)
    μi = round(Int, μ)
    q <= zero(q) && return -Inf
    q >= one(q) && return Inf
    isinf(λ) && return μi
    T = float(promote_type(typeof(λ), typeof(q)))
    qf = convert(T, q)
    denom = one(T) + exp(-T(λ))
    p_lo = exp(-T(λ)) / denom
    p_mu = inv(denom)
    kf = if qf <= p_lo
        T(μi) + ceil(log(qf * denom) / T(λ))
    elseif qf <= p_mu
        T(μi)
    else
        T(μi) + max(zero(T), ceil(-log((one(T) - qf) * denom) / T(λ)) - one(T))
    end
    kf <= T(typemin(Int) + 16) && return typemin(Int)
    kf >= T(typemax(Int) - 16) && return typemax(Int)
    k = Int(kf)
    steps = 0
    while steps < 64 && k > typemin(Int) && smf(d, k - 1) >= qf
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

function MeasureBase.invsmf(d::DiscreteLaplace, a::Real, Δq::Real)
    (isnan(a) || isnan(Δq)) && return NaN
    _dlap_valid_params(d) ||
        throw(DomainError(paramsof(d), "Invalid DiscreteLaplace parameters"))
    (μ, λ) = _dlap_params(d)
    μi = round(Int, μ)
    T = float(promote_type(typeof(λ), typeof(a), typeof(Δq)))
    if isinf(a)
        if signbit(a)
            return Δq <= zero(Δq) ? -Inf : invsmf(d, Δq)
        else
            Δq >= zero(Δq) && return Inf
            mdq = -convert(T, Δq)
            mdq >= one(T) && return -Inf
            isinf(λ) && return μi
            return _dlap_inv_tail(d, μi, T(λ), mdq)
        end
    end
    if isinf(λ)
        if a < μi
            return Δq <= zero(Δq) ? -Inf : (Δq > one(Δq) ? Inf : μi)
        else
            return Δq > zero(Δq) ? Inf : (Δq <= -one(Δq) ? -Inf : μi)
        end
    end
    af = T(floor(a))
    if iszero(Δq)
        af <= T(typemin(Int)) && return typemin(Int)
        af >= T(typemax(Int)) && return typemax(Int)
        return Int(af)
    end
    if af < T(μi)
        fa = smf(d, a)
        target = fa + T(Δq)
        target <= zero(T) && return -Inf
        target >= one(T) && return Inf
        k = invsmf(d, target)
        !(k isa Integer) && return k
    else
        sa = _tail_smf(d, a)
        q_rem = sa - T(Δq)
        q_rem <= zero(T) && return Inf
        q_rem >= one(T) && return -Inf
        k = _dlap_inv_tail(d, μi, T(λ), q_rem)
    end
    tol = 4 * eps(T) * abs(T(Δq))
    if Δq > zero(Δq)
        thresh = max(T(Δq) - tol, T(Δq) / 2, nextfloat(zero(T)))
        k_min = af <= T(typemin(Int)) ? typemin(Int) :
                (af >= T(typemax(Int) - 1) ? typemax(Int) : Int(af) + 1)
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
        mdq = -T(Δq)
        k_max = af >= T(typemax(Int)) ? typemax(Int) :
                (af <= T(typemin(Int)) ? typemin(Int) : Int(af))
        steps = 0
        while steps < 64 && k < k_max && MeasureBase.smf(d, k, a) > mdq + tol
            k += 1
            steps += 1
        end
        steps = 0
        while steps < 64 && k > typemin(Int) && MeasureBase.smf(d, k - 1, a) <= mdq + tol
            k -= 1
            steps += 1
        end
        return k
    end
end
