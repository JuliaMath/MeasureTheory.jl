using LinearAlgebra
import FillArrays

function solve(A::AbstractMatrix, y::AbstractVector)
    (_, n) = size(A)
    n == 1 && return (A' * y) ./ sum(abs2, A)
    return y isa FillArrays.AbstractFill ? (A \ collect(y)) : (A \ y)
end

function solve(A::AbstractMatrix, Y::AbstractMatrix)
    (_, n) = size(A)
    n == 1 && return (A' * Y) ./ sum(abs2, A)
    return Y isa FillArrays.AbstractFill ? (A \ Matrix(Y)) : (A \ Y)
end

solve(A::Factorization, y::StridedVector) = A \ y
solve(A::Factorization, Y::StridedMatrix) = A \ Y
solve(A::Factorization, y::AbstractVector) = A \ collect(y)
solve(A::Factorization, Y::AbstractMatrix) = A \ Matrix(Y)

@inline function mydot(a::Real, b::Real)
    return a * b
end

@inline function mydot(a::Ta, b::Tb) where {Ta<:AbstractArray,Tb<:AbstractArray}
    return dot(a, b)
end

@inline mydot(::Tuple{}, ::Tuple{}) = 0.0

@inline function mydot(a::Tuple, b::Tuple)
    length(a) == length(b) ||
        throw(DimensionMismatch("mydot tuple length mismatch: $(length(a)) vs $(length(b))"))
    return _mydot(Base.tail(a), Base.tail(b), mydot(first(a), first(b)))
end

@inline _mydot(::Tuple{}, ::Tuple{}, s) = s

@inline function _mydot(a::Tuple, b::Tuple, s)
    _mydot(Base.tail(a), Base.tail(b), s + mydot(first(a), first(b)))
end

@inline mydot(a::SVector{N}, b::SVector{N}) where {N} = dot(a, b)

in𝕀(x) = x isa Real && static(0.0) ≤ x ≤ static(1.0)
inℝ₊(x) = x isa Real && static(0.0) ≤ x < Inf

@inline _nan_unless(ok, x) = ifelse(ok, x, oftype(x, NaN))

# A result for each column of an array, from an array whose first dimension has length 1. For a vector, it's a number.
@inline _drop_first_dim(x::Number) = x
_drop_first_dim(X::AbstractArray) = reshape(X, Base.tail(size(X)))

# The type of draws for `rand(rng, T, d)`
@inline _float_type(::Type{T}) where {T<:AbstractFloat} = T
@inline _float_type(::Type) = Float64

# These compare values without derivatives, because the comparisons of dual numbers can depend on their partials
@inline _isfinite_real(x) = x isa Real && isfinite(_primal_val(x))
@inline _ispos_real(x) = x isa Real && 0 < _primal_val(x) < Inf
@inline _isnonneg_real(x) = x isa Real && 0 ≤ _primal_val(x) < Inf
@inline _isopen_unit(x) = x isa Real && 0 < _primal_val(x) < 1
@inline _isnonneg_int(x) = _isnonneg_real(x) && isinteger(_primal_val(x))
@inline _is_int(x) = !(x isa Bool) && _isfinite_real(x) && isinteger(_primal_val(x))

# Center in integer arithmetic before rounding: two nearby integers can be
# identical after conversion. With opposite signs the subtraction can overflow,
# but there's no cancellation. Otherwise subtract the smaller from the larger.
@inline _centered(x, μ) = x - μ
@inline function _centered(x::Integer, μ::Integer)
    signbit(x) != signbit(μ) && return float(x) - float(μ)
    return x < μ ? -float(μ - x) : float(x - μ)
end

# `abs(x - y)`, exact for two signed integers of the same type
@inline _absdiff(x, y) = abs(_centered(x, y))
@inline _absdiff(x::T, y::T) where {T<:Base.BitSigned} =
    ifelse(x < y, unsigned(y) - unsigned(x), unsigned(x) - unsigned(y))

# `x + 1`, saturating instead of wrapping for machine integers
@inline _succ(x) = x + 1
@inline _succ(x::Base.BitInteger) = ifelse(x == typemax(x), x, x + one(x))

# These move a number outside of the support to a point where the formula for the density has a value. The result is a
# floating-point number, because the formulas can overflow for a machine integer. `Inf` isn't moved, because the formulas
# don't throw there, and comparing with it makes a logarithm that follows several times slower.
@inline _pos(x::Real) = ifelse(0 < _primal_val(x), float(x), one(float(x)))
@inline _pos(x) = x

@inline _nonneg(x::Real) = ifelse(0 ≤ _primal_val(x), x, zero(x))
@inline _nonneg(x) = x

@inline _unit(x::Real) = (v = _primal_val(x); ifelse(0 ≤ v ≤ 1, float(x), v > 1 ? one(float(x)) : zero(float(x))))
@inline _unit(x) = x

@inline _finite(x::Real) = ifelse(_isfinite_real(x), float(x), zero(float(x)))
@inline _finite(x) = x

@inline function _clamp_count(y::Real, n::Real)
    nd = Static.dynamic(n)
    P = promote_type(typeof(y), typeof(nd))
    isfinite(y) ? clamp(P(floor(y)), zero(P), max(zero(P), P(nd))) : zero(P)
end
@inline _clamp_count(y, n) = y

@inline _finite_count(y::Real) = isfinite(y) ? y : zero(y)
@inline _finite_count(y) = y

# Beyond this scale, avoid subtracting a large log-factorial from the
# other terms of a log probability. The staged formulas use the same limit.
const _COUNT_DIRECT_LIMIT = 4096

# log(n! / (k! (n - k)!)), without the cancellation between factorials
@inline function _logchoose(n, k)
    # Subtract before converting, but add 1 in floating point: n can be typemax(Int).
    T = float(promote_type(typeof(n), typeof(k)))
    (iszero(k) || k == n) && return zero(T)
    return -log1p(T(n)) - logbeta(T(n - k) + 1, T(k) + 1)
end

# log(a (a + 1) ⋯ (a + k - 1)), without the cancellation in `loggamma(a + k) - loggamma(a)` for a large `a`
@inline function _log_rising(a, loga, k)
    ℓ = float(loga)
    iszero(k) && return zero(ℓ)
    isone(k) && return ℓ
    a < 100 && return ℓ + loggamma(a + k) - loggamma(a + 1)
    return ℓ + loggamma(k - 1) - logbeta(k - 1, a + 1)
end

# Discrete measures also have integers stored as floating-point numbers in their support
_as_integers(x::AbstractVector{<:Integer}) = x
_as_integers(x::AbstractVector) = Int.(x)

@inline function _mul_logp(k::Number, lp::Number)
    iszero(k) && isinf(lp) ? zero(promote_type(typeof(k), typeof(lp))) : k * lp
end
@inline _mul_logp(k, lp) = k * lp

"`log(x / y)`, even if the ratio underflows or overflows"
@inline function _logratio(x, y)
    r = x / y
    return _is_tiny(r) || isinf(_primal_val(r)) ? log(x) - log(y) : log(r)
end

"`log(1 + x^2 / ν)`, also if `x^2` is too large for a floating-point number"
@inline function _log1p_square(x, ν = true)
    y = x * (x / ν)
    return isinf(_primal_val(y)) ? 2 * log(abs(x)) - log(ν) : log1p(y)
end

@inline _is_ad_dual(::Any) = false
@inline _is_ad_dual_type(::Type) = false

@inline function _mul_nonneg_rate(x::Real, r::Real)
    iszero(x) && isinf(r) ? zero(promote_type(typeof(x), typeof(r))) : x * r
end
@inline _mul_nonneg_rate(x, r) = x * r

@inline function _neg_inf(x)
    T = MeasureBase._logd_numtype(x)
    T <: Number ? float(T)(-Inf) : -Inf
end

# The type of `f(a)` or `f(a, b)` for arguments of these types, or a supertype of it. An error in the call doesn't say
# anything about its type, so that gives `Any`.
@inline _inferred_type(f::F, ::Type{A}) where {F,A} = _or_any(Core.Compiler.return_type(f, Tuple{A}))
@inline _inferred_type(f::F, ::Type{A}, ::Type{B}) where {F,A,B} = _or_any(Core.Compiler.return_type(f, Tuple{A,B}))
@inline _inferred_type(f::F, ::Type{A}, ::Type{B}, ::Type{C}) where {F,A,B,C} =
    _or_any(Core.Compiler.return_type(f, Tuple{A,B,C}))
@inline _or_any(::Type{T}) where {T} = T
@inline _or_any(::Type{Union{}}) = Any

# The type of a log-density at `x`, from what Julia infers for it. If that isn't a type of numbers, the data decides.
@inline _logdtype(::Type{R}, x) where {R} = R <: Real && isconcretetype(R) ? float(R) : MeasureBase._logd_numtype(x)

_eltype(T) = eltype(T)

@inline _call_gen(f, x) = f(x)

_eltype(g::Base.Generator) = _eltype(typeof(g))

function _eltype(::Type{Base.Generator{I,F}}) where {I,F}
    Core.Compiler.return_type(_call_gen, Tuple{F,_eltype(I)})
end

_eltype(::Type{Iterators.Zip{I}}) where {I<:Tuple} = Tuple{map(_eltype, fieldtypes(I))...}

# These are views of the factorization. Which half of the matrix it uses is only known at run time, so there are two
# possible types.
getL(C::Cholesky) = _uses_lower(C) ? LowerTriangular(getfield(C, :factors)) : LowerTriangular(getfield(C, :factors)')
getU(C::Cholesky) = _uses_lower(C) ? UpperTriangular(getfield(C, :factors)') : UpperTriangular(getfield(C, :factors))
@inline _uses_lower(C::Cholesky) = getfield(C, :uplo) === 'L'

@inline _convert_realtype(::Type{T}, x) where {T<:AbstractFloat} = MeasureBase.convert_realtype(T, x)
@inline _convert_realtype(::Type, x) = x
@inline _convert_realtype(::Type{T}, C::Cholesky{T}) where {T<:AbstractFloat} = C
@inline function _convert_realtype(::Type{T}, C::Cholesky{<:AbstractFloat}) where {T<:AbstractFloat}
    Cholesky(T.(getfield(C, :factors)), getfield(C, :uplo), getfield(C, :info))
end

# Dual-aware parameter equality helpers (overloaded for ForwardDiff.Dual in MeasureTheoryForwardDiffExt)
@inline _same_param(a, b) = a == b
@inline function _same_param_ulp(a::Real, b::Real, scale::Real)
    T = float(promote_type(typeof(a), typeof(b)))
    return abs(a - b) <= 8 * eps(T) * scale
end

@inline function _safe_logweight(w::Real)
    wf = float(w)
    _same_param(wf, zero(wf)) && return oftype(wf, -Inf)
    _same_param(wf, one(wf)) && return zero(wf)
    return log(wf)
end

@inline function _safe_log1mweight(w::Real)
    wf = float(w)
    _same_param(wf, one(wf)) && return oftype(wf, -Inf)
    _same_param(wf, zero(wf)) && return zero(wf)
    return log1p(-wf)
end
import StatsFuns

@inline _primal_val(x::Real) = x
@inline _besselix_order(ν::Real, z::Real) = SpecialFunctions.besselix(ν, z)

@inline _probit_logp(z::Real) = StatsFuns.normlogcdf(z)
@inline _probit_logp(z) = log(Φ(z))
@inline _probit_log1mp(z::Real) = StatsFuns.normlogccdf(z)
@inline _probit_log1mp(z) = log(Φ(-z))

# `rootmeasure(m)`, from its type if possible. The way to the root goes through the weights of
# every base measure, and those can be expensive, like `loggamma(k)` for a `Gamma`.
@inline function _root(m::M) where {M}
    R = Base.promote_op(rootmeasure, M)
    return Base.issingletontype(R) ? R.instance : rootmeasure(m)
end

# Log of the mass of the atom at `x`, or `-Inf` if there's none
@inline _atom_logmass(μ::AbstractMeasure, x) =
    _has_atoms(μ) ? MeasureBase.logdensity_rel(μ, Dirac(x), x) : oftype(float(x), -Inf)

# Whether a root measure has atoms, or may have some
@inline _has_atoms(m) = _root_has_atoms(_root(m))
@inline _root_has_atoms(r) = !(MeasureBase._atom_free(r) == true)
@inline _root_has_atoms(r::MeasureBase.MeasureJoin) = any(_root_has_atoms, r.roots)
@inline _root_has_atoms(r::MeasureBase.PowerMeasure) = _root_has_atoms(r.parent)
@inline _root_has_atoms(r::MeasureBase.AbstractProductMeasure) = any(_root_has_atoms, marginals(r))
_root_has_atoms(::MeasureBase.OpaqueRoot) = true

# Marsaglia–Tsang draw from Gamma(a, 1) for a ≥ 1
function _gamma_draw(rng::AbstractRNG, a::T) where {T<:AbstractFloat}
    d = a - one(T) / 3
    c = inv(sqrt(9 * d))
    while true
        z = randn(rng, T)
        v = (1 + c * z)^3
        v > 0 || continue
        u = rand(rng, T)
        if u < 1 - z^4 * (T(331) / T(10000)) || log(u) < z^2 / 2 + d - d * v + d * log(v)
            return d * v
        end
    end
end

# A shape a < 1 is boosted: if G ~ Gamma(1 + a, 1) and E ~ Exponential(), then G * exp(-E / a) is a
# draw from Gamma(a, 1)
@inline function _gamma_any(rng::AbstractRNG, a::T) where {T<:AbstractFloat}
    a < one(T) || return _gamma_draw(rng, a)
    e = randexp(rng, T)
    return _gamma_draw(rng, one(T) + a) * exp(-e / a)
end

@inline _gamma_any(::ConstantRNG, a::AbstractFloat) = a

# `log` of such a draw. Draws with a small shape underflow, but their logs don't.
@inline function _log_gamma_any(rng::AbstractRNG, a::T) where {T<:AbstractFloat}
    a < one(T) || return log(_gamma_draw(rng, a))
    e = randexp(rng, T)
    return log(_gamma_draw(rng, one(T) + a)) - e / a
end

# G1 / G2 for G1 ~ Gamma(a, 1) and G2 ~ Gamma(b, 1), which may both underflow if a or b is small
@inline function _gamma_ratio(rng::AbstractRNG, a::T, b::T) where {T<:AbstractFloat}
    a < one(T) || b < one(T) || return _gamma_draw(rng, a) / _gamma_draw(rng, b)
    return exp(_log_gamma_any(rng, a) - _log_gamma_any(rng, b))
end
@inline _gamma_ratio(::ConstantRNG, a::AbstractFloat, b::AbstractFloat) = a / b

@inline function _open_unit(x::Real)
    fx = float(x)
    R = float(typeof(_primal_val(zero(typeof(fx)))))
    return ifelse(
        zero(x) < x && x < one(x),
        clamp(fx, nextfloat(zero(R)), prevfloat(one(R))),
        oftype(fx, 0.5),
    )
end
@inline _open_unit(x) = x

@inline function _check_scalar_measure(name, μ)
    (MeasureBase.mspace_ndims(typeof(μ)) == 0 || MeasureBase.mspace_elsize(μ) === ()) ||
        throw(ArgumentError("$name needs a measure on numbers, got $(nameof(typeof(μ)))"))
    return nothing
end

# Nodes and weights of the Gauss-Legendre rule with 16 points on [0, 1]
const _GL16_U = (
    0.0052995325041750336, 0.027712488463383712, 0.06718439880608413, 0.12229779582249849,
    0.19106187779867812, 0.2709916111713863, 0.35919822461037054, 0.45249374508118127,
    0.5475062549188187, 0.6408017753896295, 0.7290083888286137, 0.8089381222013219,
    0.8777022041775015, 0.9328156011939159, 0.9722875115366163, 0.994700467495825,
)
const _GL16_W = (
    0.013576229705877047, 0.031126761969323946, 0.04757925584124639, 0.062314485627766936,
    0.07479799440828837, 0.08457825969750127, 0.09130170752246179, 0.09472530522753425,
    0.09472530522753425, 0.09130170752246179, 0.08457825969750127, 0.07479799440828837,
    0.062314485627766936, 0.04757925584124639, 0.031126761969323946, 0.013576229705877047,
)

# ∫₀¹ f(u) du. This is exact for polynomials up to degree 31. Without a loop, the compiler can work out everything in `f`
# that only depends on `u`.
@inline _integral_0_1(f::F, ::Type{T}) where {F,T} = sum(map((u, w) -> T(w) * f(T(u)), _GL16_U, _GL16_W))
