# Modified from
# https://github.com/tpapp/AltDistributions.jl
#
# See also the Stan Reference Manual:
# https://mc-stan.org/docs/reference-manual/transforms.html#cholesky-factors-of-correlation-matrices

export LKJCholesky
using LinearAlgebra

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
correlation matrices (positive diagonal and unit Euclidean norms). Note that the
low-level kernel `logdensity_def` evaluates only the diagonal power law without
re-checking support.
""" LKJCholesky

@parameterized LKJCholesky(k, η)

@kwstruct LKJCholesky(k, η)
@kwstruct LKJCholesky(k, logη)

LKJCholesky(k::Integer) = LKJCholesky(k, 1.0)

ConstructionBase.constructorof(::Type{L}) where {L<:LKJCholesky} = LKJCholesky

@inline _lkj_eta(d::LKJCholesky{(:k, :η)}) = d.η
@inline _lkj_eta(d::LKJCholesky{(:k, :logη)}) = exp(d.logη)

@inline _lkj_upper(C::Cholesky) = getU(C)
@inline _lkj_upper(U::UpperTriangular) = U
@inline _lkj_upper(L::LowerTriangular) = UpperTriangular(L')
@inline _lkj_upper(D::Diagonal) = UpperTriangular(D)

function _is_valid_corr_upper(U::AbstractMatrix, n::Int)::Bool
    size(U) == (n, n) || return false
    n == 0 && return true
    R = float(typeof(_primal_val(zero(eltype(U)))))
    rtol = 16 * sqrt(eps(R === Float32 ? Float32 : Float64))
    @inbounds for j in 1:n
        s2 = zero(R)
        for i in 1:(j - 1)
            v = U[i, j]
            _isfinite_real(v) || return false
            pv = R(_primal_val(v))
            abs(pv) < one(R) || return false
            s2 += pv^2
        end
        djj = U[j, j]
        _ispos_real(djj) || return false
        pd = R(_primal_val(djj))
        pd <= one(R) + rtol || return false
        s2 + pd^2 > zero(R) && isapprox(s2 + pd^2, one(R); atol = rtol, rtol = rtol) ||
            return false
        for i in (j + 1):n
            v_lo = U[i, j]
            (_isfinite_real(v_lo) && iszero(_primal_val(v_lo))) || return false
        end
    end
    return true
end

function _is_valid_corr_cholesky(y, n::Int)::Bool
    n >= 0 || return false
    if y isa Cholesky
        LinearAlgebra.issuccess(y) || return false
        return _is_valid_corr_upper(getU(y), n)
    elseif y isa UpperTriangular || y isa Diagonal
        return _is_valid_corr_upper(y, n)
    elseif y isa LowerTriangular
        return _is_valid_corr_upper(UpperTriangular(y'), n)
    end
    return false
end

MeasureBase.logdensity_def(d::LKJCholesky, C::Cholesky) = logdensity_def(d, getU(C))

@inline function MeasureBase.logdensity_def(
    d::LKJCholesky{(:k, :η)},
    L::Union{LinearAlgebra.AbstractTriangular,Diagonal},
)
    η = d.η
    c = d.k + 2 * (η - 1)
    n = size(L, 1)
    n == 0 && return zero(float(c))
    return sum(1:n; init = zero(float(c))) do i
        (c - i) * @inbounds log(_pos(L[i, i]))
    end
end

@inline function MeasureBase.logdensity_def(
    d::LKJCholesky{(:k, :logη)},
    L::Union{LinearAlgebra.AbstractTriangular,Diagonal},
)
    c = d.k + 2 * expm1(d.logη)
    n = size(L, 1)
    n == 0 && return zero(float(c))
    return sum(1:n; init = zero(float(c))) do i
        (c - i) * @inbounds log(_pos(L[i, i]))
    end
end
MeasureBase.logdensity_def(::LKJCholesky, ::Any) = -Inf

@inline MeasureBase.getdof(d::LKJCholesky) = d.k <= 1 ? 0 : (d.k * (d.k - 1)) ÷ 2
@inline MeasureBase.fast_dof(d::LKJCholesky) = MeasureBase.getdof(d)

@inline function MeasureBase.basemeasure(d::LKJCholesky{(:k, :η)})
    m = MeasureBase.getdof(d)
    root = MeasureBase.OpaqueRoot(_CorrCholeskyTag(), (d.k, d.k), m)
    η_s = _ispos_real(_primal_val(d.η)) ? d.η : one(float(d.η))
    return WeightedMeasure(_lkj_logc0(d.k, η_s), root)
end

@inline function MeasureBase.basemeasure(d::LKJCholesky{(:k, :logη)})
    m = MeasureBase.getdof(d)
    root = MeasureBase.OpaqueRoot(_CorrCholeskyTag(), (d.k, d.k), m)
    η = exp(d.logη)
    η_s = _ispos_real(_primal_val(η)) ? η : one(float(η))
    return WeightedMeasure(_lkj_logc0(d.k, η_s), root)
end

MeasureBase.massof(::LKJCholesky) = static(1.0)

@inline function _lkj_valid_params(d::LKJCholesky)::Bool
    return !(d.k isa Bool) && d.k isa Integer && d.k >= 0 && _ispos_real(_primal_val(_lkj_eta(d)))
end

function MeasureBase.insupportof(d::LKJCholesky, C)
    _lkj_valid_params(d) || return false
    return _is_valid_corr_cholesky(C, d.k)
end

function MeasureBase.testvalue(::Type{T}, d::LKJCholesky) where {T}
    FT = T <: AbstractFloat ? T : Float64
    return Cholesky(UpperTriangular(Matrix{FT}(I, d.k, d.k)), 'U', 0)
end

function Base.rand(rng::AbstractRNG, ::Type{T}, d::LKJCholesky{(:k, :η)}) where {T}
    return _rand_lkj_cholesky(rng, T, d.k, d.η)
end

function Base.rand(rng::AbstractRNG, ::Type{T}, d::LKJCholesky{(:k, :logη)}) where {T}
    return _rand_lkj_cholesky(rng, T, d.k, exp(d.logη))
end

function MeasureBase.batched_rand_impl(
    ctx::MeasureBase.GenContext,
    d::LKJCholesky,
    sz::MeasureBase.SizeLike,
)
    sz_ns = MeasureBase.asnonstatic(sz)
    sz_ns === () && return MeasureBase.rand_impl(ctx, d)
    if MeasureBase.get_rng(ctx) isa ConstantRNG
        tv = _convert_realtype(MeasureBase.get_precision(ctx), testvalue(MeasureBase.get_precision(ctx), d))
        return MeasureBase._const_batch(ctx, tv, sz)
    end
    return [MeasureBase.rand_impl(ctx, d) for _ in CartesianIndices(sz_ns)]
end

MeasureBase.preferred_stdmeasure(::Type{<:LKJCholesky}) = MeasureBase.StdLogistic

function MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::LKJCholesky, C)
    k = d.k
    m = MeasureBase.getdof(d)
    η = _lkj_eta(d)
    if !(C isa Union{Cholesky,UpperTriangular,LowerTriangular,Diagonal}) || !insupportof(d, C)
        T_bad = float(typeof(η))
        return fill(T_bad(NaN), m)
    end
    U = _lkj_upper(C)
    T = float(promote_type(eltype(U), typeof(η)))
    out = Vector{T}(undef, m)
    m == 0 && return out
    rtol = 16 * sqrt(eps(float(MeasureBase._logd_realtype(T))))
    isapprox(U[1, 1], one(T); atol = rtol) || return fill(T(NaN), m)
    idx = 1
    @inbounds for j in 2:k
        r = one(T)
        for i in 1:(j - 1)
            _primal_val(r) > 0 || return fill(T(NaN), m)
            c_ij = U[i, j] / r
            (_isfinite_real(c_ij) && abs(_primal_val(c_ij)) < 1) || return fill(T(NaN), m)
            α_i = η + (k - 1 - i) / 2
            b_ij = (c_ij + one(T)) / 2
            out[idx] = _beta_to_stdlogistic(α_i, α_i, b_ij)
            r *= sqrt(one(T) - c_ij^2)
            idx += 1
        end
        isapprox(U[j, j], r; atol = rtol) || return fill(T(NaN), m)
    end
    return out
end

function MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdLogistic},
    d::LKJCholesky,
    l::AbstractVector,
)
    k = d.k
    m = MeasureBase.getdof(d)
    length(l) == m || MeasureBase._throw_std_length_mismatch()
    η = _lkj_eta(d)
    T = float(promote_type(eltype(l), typeof(η)))
    if any(isnan, l) || !_lkj_valid_params(d)
        return Cholesky(UpperTriangular(fill(T(NaN), k, k)), 'U', 0)
    end
    U = zeros(T, k, k)
    k == 0 && return Cholesky(UpperTriangular(U), 'U', 0)
    U[1, 1] = one(T)
    idx = 1
    @inbounds for j in 2:k
        r = one(T)
        for i in 1:(j - 1)
            α_i = η + (k - 1 - i) / 2
            b_ij = _beta_from_stdlogistic(α_i, α_i, l[idx])
            c_ij = 2 * b_ij - one(b_ij)
            U[i, j] = c_ij * r
            r *= sqrt(max(zero(T), 4 * b_ij * (one(b_ij) - b_ij)))
            idx += 1
        end
        U[j, j] = r
    end
    return Cholesky(UpperTriangular(U), 'U', 0)
end
