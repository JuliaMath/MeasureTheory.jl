# Adapted from https://github.com/tpapp/TransformVariables.jl/blob/master/src/special_arrays.jl

export CorrCholesky

"""
    CorrCholesky(n)

Cholesky factorization of a correlation matrix of size `n`.
Transforms `n * (n - 1) ÷ 2` real numbers to a `LinearAlgebra.Cholesky` factorization `C`
of an `n × n` correlation matrix `C.L * C.U` (positive definite, with unit diagonal).

# Notes
If
- `z` is a vector of `n` IID standard normal variates,
- `σ` is an `n`-element vector of standard deviations,
- `C` is obtained from `CorrCholesky(n)`,
then `Diagonal(σ) * C.L * z` is a zero-centered multivariate normal variate with the standard deviations `σ` and
correlation matrix `C.L * C.U`.
"""
struct CorrCholesky <: TV.VectorTransform
    n::Int
end

TV.dimension(t::CorrCholesky) = TV.dimension(CorrCholeskyUpper(t.n))

# TODO: For now we just transpose the CorrCholeskyUpper result. We should
# consider whether it can help performance to implement this directly for the
# lower triangular case
function TV.transform_with(flag::TV.LogJacFlag, t::CorrCholesky, x::AbstractVector, index)
    U, ℓ, index = TV.transform_with(flag, CorrCholeskyUpper(t.n), x, index)
    return Cholesky(U, 'U', 0), ℓ, index
end

TV.inverse_eltype(t::CorrCholesky, ::Type{T}) where {T<:AbstractMatrix} = float(eltype(T))
TV.inverse_eltype(t::CorrCholesky, ::Type{T}) where {T<:Cholesky} = float(eltype(T))
TV.inverse_eltype(t::CorrCholesky, x::AbstractMatrix) = float(eltype(x))
TV.inverse_eltype(t::CorrCholesky, x::Cholesky) = float(eltype(x))

function TV.inverse_at!(x::AbstractVector, index, t::CorrCholesky, L::LowerTriangular)
    return TV.inverse_at!(x, index, CorrCholeskyUpper(t.n), L')
end

function TV.inverse_at!(x::AbstractVector, index, t::CorrCholesky, U::UpperTriangular)
    return TV.inverse_at!(x, index, CorrCholeskyUpper(t.n), U)
end

function TV.inverse_at!(x::AbstractVector, index, t::CorrCholesky, D::Diagonal)
    return TV.inverse_at!(x, index, CorrCholeskyUpper(t.n), UpperTriangular(D))
end

function _in_corrchol_factor(M::AbstractMatrix, n::Int)
    size(M) == (n, n) || return false
    for i in 1:n
        d = M[i, i]
        d isa Real && isfinite(d) && zero(d) < d ≤ one(d) || return false
    end
    for j in 1:n, i in 1:n
        i == j && continue
        v = M[i, j]
        v isa Real && isfinite(v) && abs(v) < one(v) || return false
    end
    return true
end

function _in_tv_codomain(t::CorrCholesky, y)
    if y isa Cholesky
        return _in_corrchol_factor(y.UL, t.n)
    elseif y isa Union{LowerTriangular,UpperTriangular,Diagonal}
        return _in_corrchol_factor(y, t.n)
    end
    return false
end

function TV.inverse_at!(x::AbstractVector, index, t::CorrCholesky, C::Cholesky)
    return TV.inverse_at!(x, index, t, C.UL)
end
