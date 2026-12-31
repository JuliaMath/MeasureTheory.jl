
# StudentT distribution

export StudentT, HalfStudentT

@parameterized StudentT(ν) <: ScalarFamily

@doc """
    StudentT(ν)
    StudentT(ν, μ, σ)
    StudentT(; kwargs...)

Univariate Student's ``t``-distribution on `ℝ` with degrees of freedom `ν > 0`
and optional affine location/scale or precision parameters:

- `(ν,)`: standard Student-``t`` with density proportional to `(1 + x²/ν)^{-(ν+1)/2}`
- `(ν, μ)`, `(ν, σ)`, `(ν, λ)`, `(ν, μ, σ)`, `(ν, μ, λ)`: affine location `μ`,
  scale `σ > 0`, or inverse-scale `λ = 1/σ > 0`.

Keyword aliases: `df` / `nu` → `ν`, `location` / `mean` / `mu` → `μ`,
`scale` / `sigma` → `σ`.
""" StudentT

@kwstruct StudentT(ν)
@kwstruct StudentT(ν, μ)
@kwstruct StudentT(ν, σ)
@kwstruct StudentT(ν, λ)
@kwstruct StudentT(ν, μ, σ)
@kwstruct StudentT(ν, μ, λ)

StudentT(ν, μ, σ) = StudentT((ν = ν, μ = μ, σ = σ))

@kwalias StudentT [
    df       => ν
    nu       => ν
    location => μ
    mean     => μ # Doesn't really always exist, but ok fine
    mu       => μ
    scale    => σ
    sigma    => σ
]

MeasureBase.preferred_stdmeasure(::Type{<:StudentT}) = StdLogistic

const AffineStudentT = Union{(StudentT{(:ν, N...)} for N in AFFINEPARS)...}
MeasureBase.proxy(d::AffineStudentT) = affine(Base.tail(paramsof(d)), StudentT((ν = d.ν,)))
@delegate AffineStudentT

MeasureBase.massof(::StudentT{(:ν,)}) = static(1.0)
MeasureBase.insupportof(::StudentT, x) = _isfinite_real(x)
MeasureBase.insupportof(::StudentT) = _isfinite_real
MeasureBase._symmetric_about_zero(::StudentT{(:ν,)}) = True()
valid_params(d::StudentT{(:ν,)}) = _ispos_real(d.ν)

@inline MeasureBase.basemeasure(d::StudentT{(:ν,)}) = weightedmeasure(_tdist_lognorm(d.ν), LebesgueBase())
@inline MeasureBase.logdensity_def(d::StudentT{(:ν,)}, x) = (float(d.ν) + 1) / (-2) * _log1p_square(x, d.ν)

# log(Γ((ν + 1) / 2) / (Γ(ν / 2) √(π ν)))
@inline function _tdist_lognorm(ν)
    h = _loggamma_halfstep(ν)
    return h - oftype(h, log2π) / 2
end

# log(Γ((ν + 1) / 2) / (Γ(ν / 2) √(ν / 2)))
@inline function _loggamma_halfstep(ν)
    ν > 64 || return loggamma((ν + 1) / 2) - loggamma(ν / 2) - log(ν / 2) / 2
    # The `loggamma`s would cancel, so expand in 1 / ν instead. The next term is below 1 / ν^9.
    r = inv(float(ν))
    return r * evalpoly(r^2, map(typeof(r), (-1 / 4, 1 / 24, -1 / 20, 17 / 112)))
end
# The result is close to zero already for a moderate `ν`
_loggamma_halfstep(ν::Union{Float16,Float32}) = oftype(ν, _loggamma_halfstep(Float64(ν)))

function MeasureBase.rand_impl(ctx::GenContext, d::StudentT{(:ν,)})
    T = get_precision(ctx)
    _check_params(d)
    return _between_support_ends(d, _rand_tdist(get_rng(ctx), T, d.ν))
end

function standard_moments(d::StudentT)
    ν = float(d.ν)
    v = ν > 2 ? ν / (ν - 2) : oftype(ν, ν > 1 ? Inf : NaN)
    return (ν > 1 ? zero(ν) : oftype(ν, NaN), v, sqrt(v))
end
# 2ν / (ν - 1) times the density at zero
standard_folded_mean(d::StudentT) =
    (ν = float(d.ν); ν > 1 ? 2 * ν / (ν - 1) * exp(_tdist_lognorm(ν)) : oftype(ν, Inf))

# u = ν / (ν + X²) has a Beta(ν / 2, 1 / 2) distribution
cdfrule(::StudentT{(:ν,)}) = Folded()

# log P(X > |x|) in the far tail, where the probability underflows or x² overflows. With w = ν / x²,
#     P(X > |x|) = (1 + 1/w)^(-ν/2) √(1 + w) / (ν B(ν/2, 1/2)) · Σₖ (-1)ᵏ (1/2)ₖ / (ν/2 + 1)ₖ wᵏ
# Each term is less than (2k + 1) / x² times the one before it, for any ν. A tail that underflows has |x| > 37
# (|x| > 12 for Float32), so a handful of terms suffices.
function _tdist_logtail(ν, x)
    T = float(promote_type(typeof(ν), typeof(x)))
    a = T(ν) / 2
    w = T(ν) / x / x
    s = t = one(T)
    for k in 0:20
        t *= -(k + T(0.5)) * w / (a + 1 + k)
        s += t
        abs(_primal_val(t)) < eps(typeof(_primal_val(t))) && break
    end
    # log(ν / (ν + x²)), accurate as ν → ∞ and without overflow in x²
    logu = _primal_val(w) > 1 ? -log1p(inv(w)) : log(T(ν)) - 2 * log(abs(T(x))) - log1p(w)
    return a * logu + (log1p(w) - log(T(ν))) / 2 + _tdist_lognorm(T(ν)) + log(s)
end

@inline function foldedtails(d::StudentT{(:ν,)}, a_)
    ν, a = promote(float(d.ν), float(a_))
    a2 = a^2
    # The first term of the series in `a`
    if _primal_val(a2) < eps(typeof(_primal_val(a2))) * min(1, _primal_val(ν))
        P = 2 * exp(_tdist_lognorm(ν)) * a
        return (P, one(P) - P)
    end
    if !_is_far_out(ν, a)
        Q, P = _mt_beta_tails(ν / 2, oftype(ν, 0.5), inv(1 + a2 / ν), inv(1 + ν / a2))
        _is_lost(Q) || return (P, Q)
    end
    Q = 2 * exp(_tdist_logtail(ν, a))
    return (one(Q) - Q, Q)
end

# The derivative of a small `Q` can underflow, but not that of its log
@inline foldedlogtail(d::StudentT{(:ν,)}, a, Q) =
    _is_lost(Q) || _is_far_out(d.ν, a) ? _tdist_logtail(d.ν, a) + oftype(Q, logtwo) : log(Q)

# Where `u = ν / (ν + a²)` or its derivative could underflow
@inline _is_far_out(ν, a) = (a_ = float(_primal_val(a)); a_^2 * eps(typeof(a_))^2 > _primal_val(ν))

@inline function fromfolded(d::StudentT{(:ν,)}, P_, Q_)
    ν, P, Q = promote(float(d.ν), P_, Q_)
    P < sqrt(eps(typeof(_primal_val(P)))) / 8 && return P / (2 * exp(_tdist_lognorm(ν)))
    half = oftype(ν, 0.5)
    u, c = _incbeta_fromtails(ν / 2, half, Q, P)
    # A small `u` is (Q B(ν/2, 1/2) ν/2)^(2/ν), which can underflow
    _is_tiny(u) && return sqrt(ν) * exp(-(log(Q) + log(ν / 2) + logbeta(ν / 2, half)) / ν)
    return sqrt(ν * (c / u))
end

@half StudentT

HalfStudentT(ν, σ) = HalfStudentT((ν = ν, σ = σ))

@doc """
    HalfStudentT(ν)
    HalfStudentT(ν, σ)
    HalfStudentT(; kwargs...)

Half-Student-``t`` distribution on `[0, ∞)` constructed as `Half(StudentT(...))`.
""" HalfStudentT
