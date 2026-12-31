# Modified from
# https://github.com/tpapp/AltDistributions.jl
#
# See also the Stan Reference Manual:
# https://mc-stan.org/docs/reference-manual/transforms.html#cholesky-factors-of-correlation-matrices

export LKJCholesky

@doc """
    LKJCholesky(k)
    LKJCholesky(k, η)
    LKJCholesky(; k, η)
    LKJCholesky(; k, logη)

`LKJCholesky` gives the `k × k` LKJ distribution (Lewandowski, Kurowicka, and Joe 2009)
over Cholesky factors of correlation matrices, with shape parameter ``η > 0``
(defaulting to ``η = 1`` for `LKJCholesky(k)`).

For `C = rand(LKJCholesky(k, 1.0))` (or `LKJCholesky(k = k, logη = 0.0)`),
`C.L * C.U` is uniform over the set of all `k × k` correlation matrices. When
``η > 1`` the distribution concentrates around the identity matrix `I`, while
``0 < η < 1`` places more mass near singular correlation matrices.

`logdensityof` and `insupportof` accept `LinearAlgebra.Cholesky`,
`UpperTriangular`, `LowerTriangular`, or `Diagonal` factors of valid `k × k`
correlation matrices (positive diagonal and unit Euclidean norms).
""" LKJCholesky

@parameterized LKJCholesky(k, η)

@kwstruct LKJCholesky(k, η)
@kwstruct LKJCholesky(k, logη)

LKJCholesky(k::Integer) = LKJCholesky(k, 1.0)

@inline shapeof(d::LKJCholesky{(:k, :η)}) = d.η
@inline shapeof(d::LKJCholesky{(:k, :logη)}) = exp(d.logη)
# `2 * (η - 1)`, the exponent of the determinant of the correlation matrix
@inline _det_exponent(d::LKJCholesky{(:k, :η)}) = 2 * (d.η - 1)
@inline _det_exponent(d::LKJCholesky{(:k, :logη)}) = 2 * expm1(d.logη)
@inline _numtype(d::LKJCholesky, xs...) = float(promote_type(typeof(shapeof(d)), map(eltype, xs)...))

valid_params(d::LKJCholesky) = _is_int(d.k) && d.k ≥ 0 && _ispos_real(shapeof(d))

MeasureBase.massof(::LKJCholesky) = static(1.0)
@inline MeasureBase.getdof(d::LKJCholesky) = (d.k * (d.k - 1)) ÷ 2
@inline MeasureBase.fast_dof(d::LKJCholesky) = MeasureBase.getdof(d)

const CorrelationFactor = Union{Cholesky,UpperTriangular,LowerTriangular,Diagonal}

# `f` of the upper factor. A `Cholesky` can have two types of it, so each of them has its own call.
@inline _with_upper(f::F, C::Cholesky) where {F} = _with_lower(L -> f(L'), C)
@inline _with_upper(f::F, U::Union{UpperTriangular,Diagonal}) where {F} = f(U)
@inline _with_upper(f::F, L::LowerTriangular) where {F} = f(L')

@inline is_variate(::LKJCholesky, y) = y isa CorrelationFactor
describe_variate(d::LKJCholesky) = "a `Cholesky` factorization, or one of its factors"

MeasureBase.insupportof(d::LKJCholesky, y) = valid_params(d) && _is_valid_corr_cholesky(y, d.k)

_is_valid_corr_cholesky(_, ::Integer) = false
_is_valid_corr_cholesky(y::CorrelationFactor, k::Integer) = _with_upper(U -> _is_valid_corr_upper(U, k), y)
_is_valid_corr_cholesky(C::Cholesky, k::Integer) =
    LinearAlgebra.issuccess(C) && _with_upper(U -> _is_valid_corr_upper(U, k), C)

# The columns are unit vectors with a positive last entry
function _is_valid_corr_upper(U::AbstractMatrix, k::Integer)
    size(U) == (k, k) || return false
    tol = _corr_tolerance(eltype(U))
    for j in 1:k
        s = zero(tol)
        for i in 1:j
            u = _primal_val(@inbounds U[i, j])
            _isfinite_real(u) && (i == j ? u > 0 : abs(u) < 1) || return false
            s += u^2
        end
        abs(s - 1) ≤ tol || return false
    end
    return true
end
_corr_tolerance(::Type{T}) where {T} = 16 * sqrt(eps(float(typeof(_primal_val(zero(T))))))

@inline function MeasureBase.basemeasure(d::LKJCholesky)
    root = MeasureBase.OpaqueRoot(_CorrCholeskyTag(), (d.k, d.k), MeasureBase.getdof(d))
    return weightedmeasure(_lkj_logc0(d.k, _pos(shapeof(d))), root)
end

function MeasureBase.logdensity_def(d::LKJCholesky, y::CorrelationFactor)
    size(y) == (d.k, d.k) || MeasureBase._throw_size_mismatch()
    c = d.k + _det_exponent(d)
    return _with_upper(y) do U
        sum(i -> (c - i) * log(_pos(@inbounds U[i, i])), 1:size(U, 1); init = zero(float(promote_type(typeof(c), eltype(U)))))
    end
end

function MeasureBase.testvalue(::Type{T}, d::LKJCholesky) where {T}
    FT = _float_type(T)
    return Cholesky(UpperTriangular(Matrix{FT}(I, d.k, d.k)), 'U', 0)
end

function MeasureBase.rand_impl(ctx::GenContext, d::LKJCholesky)
    _check_params(d)
    return _rand_lkj_cholesky(get_rng(ctx), get_precision(ctx), d.k, shapeof(d))
end
MeasureBase.batched_rand_impl(ctx::GenContext, d::LKJCholesky, ::Tuple{}) = MeasureBase.rand_impl(ctx, d)
MeasureBase.batched_rand_impl(ctx::GenContext, d::LKJCholesky, sz::MeasureBase.SizeLike) =
    [MeasureBase.rand_impl(ctx, d) for _ in CartesianIndices(MeasureBase.asnonstatic(sz))]

MeasureBase.preferred_stdmeasure(::Type{<:LKJCholesky}) = StdLogistic

# The canonical partial correlations are independent beta variates, scaled to `(-1, 1)`. For row `i`:
@inline _partial_correlation(d::LKJCholesky, i) = (α = shapeof(d) + oftype(shapeof(d), d.k - 1 - i) / 2; Beta(α, α))

MeasureBase.transport_to_std(::Type{StdLogistic}, d::LKJCholesky, C::CorrelationFactor) =
    _with_upper(U -> _corr_to_stdlogistic(d, U), C)

function _corr_to_stdlogistic(d, U)
    T = _numtype(d, U)
    z = fill(T(NaN), MeasureBase.getdof(d))
    insupportof(d, U) || return z
    n = 0
    for j in 2:d.k
        r = one(T)
        for i in 1:(j - 1)
            c = @inbounds U[i, j] / r
            z[n += 1] = transport_to_std(StdLogistic, _partial_correlation(d, i), (c + 1) / 2)
            r *= sqrt(max(1 - c^2, zero(T)))
        end
    end
    return z
end

function MeasureBase.transport_from_std(::Type{StdLogistic}, d::LKJCholesky, z::AbstractVector)
    length(z) == MeasureBase.getdof(d) || MeasureBase._throw_std_length_mismatch()
    T = _numtype(d, z)
    U = zeros(T, d.k, d.k)
    if any(isnan, z) || !valid_params(d)
        return Cholesky(UpperTriangular(fill!(U, NaN)), 'U', 0)
    end
    n = 0
    for j in 1:d.k
        r = one(T)
        for i in 1:(j - 1)
            b = transport_from_std(StdLogistic, _partial_correlation(d, i), z[n += 1])
            U[i, j] = (2 * b - 1) * r
            r *= sqrt(max(4 * b * (1 - b), zero(T)))
        end
        U[j, j] = r
    end
    return Cholesky(UpperTriangular(U), 'U', 0)
end
