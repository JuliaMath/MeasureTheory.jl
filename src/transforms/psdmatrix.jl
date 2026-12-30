# TransformVariables bijection R^(p*(p+1)÷2) -> p×p symmetric positive-definite matrices
# via Stan's Cholesky-factor covariance transform X = L * L' with L[i, i] = exp(z_diag).

export PSDMatrix

struct PSDMatrix <: TV.VectorTransform
    dim_mat::Int

    function PSDMatrix(p::Integer)
        (!(p isa Bool) && p >= 0) ||
            throw(ArgumentError("PSDMatrix requires a nonnegative integer dimension, got $p"))
        return new(Int(p))
    end
end

TV.dimension(t::PSDMatrix) = (t.dim_mat * (t.dim_mat + 1)) ÷ 2

_in_tv_codomain(t::PSDMatrix, X) = _is_spd_matrix(X, t.dim_mat)

_tv_default_varsize(f::TVTransform{PSDMatrix}) = (f.t.dim_mat, f.t.dim_mat)

function TV.transform_with(flag::TV.LogJacFlag, t::PSDMatrix, x, index::T) where {T}
    p = t.dim_mat
    FT = float(eltype(x))
    if p == 0
        return (Matrix{FT}(undef, 0, 0), TV.logjac_zero(flag, FT), index)
    end
    L = zeros(FT, p, p)
    ℓ = flag isa TV.LogJac ? FT(p) * FT(logtwo) : TV.NoLogJac()
    idx = index
    @inbounds for j in 1:p
        z_jj = x[idx]
        idx += 1
        L[j, j] = exp(z_jj)
        if flag isa TV.LogJac
            ℓ = ℓ + (p - j + 2) * z_jj
        end
        for i in (j + 1):p
            L[i, j] = x[idx]
            idx += 1
        end
    end
    X = L * L'
    # Symmetrize floating-point roundoff exactly
    @inbounds for j in 1:p, i in 1:(j - 1)
        avg = (X[i, j] + X[j, i]) / 2
        X[i, j] = avg
        X[j, i] = avg
    end
    return (X, ℓ, idx)
end

TV.inverse_eltype(::PSDMatrix, ::Type{M}) where {M<:AbstractMatrix} = float(eltype(M))
TV.inverse_eltype(::PSDMatrix, X::AbstractMatrix) = float(eltype(X))
TV.inverse_eltype(::PSDMatrix, ::Type{C}) where {C<:Cholesky} = float(eltype(C))
TV.inverse_eltype(::PSDMatrix, C::Cholesky) = float(eltype(C))

function _psd_inverse_from_lower!(x::AbstractVector, index, p::Int, L::AbstractMatrix)
    idx = index
    @inbounds for j in 1:p
        x[idx] = log(L[j, j])
        idx += 1
        for i in (j + 1):p
            x[idx] = L[i, j]
            idx += 1
        end
    end
    return idx
end

function TV.inverse_at!(x::AbstractVector, index, t::PSDMatrix, X::AbstractMatrix)
    p = t.dim_mat
    size(X) == (p, p) ||
        throw(DimensionMismatch("expected ($p, $p) matrix, got $(size(X))"))
    p == 0 && return index
    C = cholesky(Symmetric(X isa Matrix ? X : Matrix(X)))
    return _psd_inverse_from_lower!(x, index, p, getL(C))
end

function TV.inverse_at!(x::AbstractVector, index, t::PSDMatrix, C::Cholesky)
    p = t.dim_mat
    size(C, 1) == p ||
        throw(DimensionMismatch("expected ($p, $p) Cholesky factor, got $(size(C))"))
    p == 0 && return index
    return _psd_inverse_from_lower!(x, index, p, getL(C))
end

# PSDMatrix maps ℝ^(p*(p+1)÷2) onto p×p SPD matrices with Jacobian relative to OpaqueRoot(_SPDMatricesTag(), (p, p), dof).
@inline function MeasureBase.basemeasure(
    ν::MeasureBase.PushforwardMeasure{
        <:TVTransform{PSDMatrix},
        <:TVInverse{PSDMatrix},
        M,
        MeasureBase.AdaptRootMeasure,
    },
) where {M}
    p = ν.f.t.dim_mat
    MeasureBase.OpaqueRoot(_SPDMatricesTag(), (p, p), TV.dimension(ν.f.t))
end

@inline MeasureBase._pushfwd_root(
    ::MeasureBase.PushforwardMeasure{
        <:TVTransform{PSDMatrix},
        <:TVInverse{PSDMatrix},
        M,
        MeasureBase.AdaptRootMeasure,
    },
) where {M} = static(true)

@inline function MeasureBase._pushfwd_style(
    style::MeasureBase.AdaptRootMeasure,
    f::TVInverse{PSDMatrix},
    μ,
)
    r = MeasureBase._pushfwd_root(μ)
    r isa MeasureBase._LocalRootMeasure && return MeasureBase._LocalRootMeasure()
    p = f.t.dim_mat
    expected = MeasureBase.OpaqueRoot(_SPDMatricesTag(), (p, p), TV.dimension(f.t))
    return MeasureBase._equal_roots(rootmeasure(μ), expected) ?
           style :
           MeasureBase.PushfwdRootMeasure()
end

@inline function MeasureBase.basemeasure(
    μ::MeasureBase.PushforwardMeasure{
        <:TVInverse{PSDMatrix},
        <:TVTransform{PSDMatrix},
        M,
        MeasureBase.AdaptRootMeasure,
    },
) where {M}
    LebesgueBase()^TV.dimension(μ.f.t)
end

@inline MeasureBase._pushfwd_root(
    ::MeasureBase.PushforwardMeasure{
        <:TVInverse{PSDMatrix},
        <:TVTransform{PSDMatrix},
        M,
        MeasureBase.AdaptRootMeasure,
    },
) where {M} = static(false)
