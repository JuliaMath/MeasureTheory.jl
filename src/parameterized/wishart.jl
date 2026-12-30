# Wishart and InverseWishart distributions on symmetric positive-definite matrices
# Supports Cholesky/matrix scale `Σ` (alias `S`, `Ψ`, `Psi`), lower Cholesky factor `σ` (Σ = σ*σ'),
# and upper Cholesky precision factor `λ` (Σ⁻¹ = λ'*λ), plus Bartlett sampling & StdLogistic transport.

export Wishart, InverseWishart

struct _SPDMatricesTag end

@inline function _multivariate_loggamma(p::Int, a)
    T = float(typeof(a))
    p == 0 && return zero(T)
    s = (T(p * (p - 1)) / T(4)) * T(logπ)
    @inbounds for j in 1:p
        arg = T(a) + T(1 - j) / T(2)
        s += _primal_val(arg) > 0 ? T(loggamma(arg)) : zero(T)
    end
    return convert(T, s)
end

# Check whether X is a p×p finite real symmetric positive-definite matrix (Dual-safe via primal extraction)
function _is_spd_matrix(X, p::Int)::Bool
    X isa AbstractMatrix && size(X) == (p, p) || return false
    all(_isfinite_real, X) || return false
    p == 0 && return true
    EX = eltype(X)
    R = EX === Float32 ? Float32 : Float64
    Xp = Matrix{R}(undef, p, p)
    maxabs = zero(R)
    @inbounds for j in 1:p, i in 1:p
        v = R(_primal_val(X[i, j]))
        Xp[i, j] = v
        av = abs(v)
        av > maxabs && (maxabs = av)
    end
    maxabs > zero(R) || return false
    tol = 64 * eps(R) * maxabs
    @inbounds for j in 1:p, i in 1:(j - 1)
        abs(Xp[i, j] - Xp[j, i]) <= tol || return false
    end
    Cp = cholesky(Symmetric(Xp); check = false)
    return LinearAlgebra.issuccess(Cp)
end

function _valid_spd_scale(Σ::Cholesky)::Bool
    size(Σ, 1) == size(Σ, 2) && LinearAlgebra.issuccess(Σ) || return false
    p = size(Σ, 1)
    p == 0 && return true
    L = getL(Σ)
    @inbounds for i in 1:p
        v = _primal_val(L[i, i])
        (isfinite(v) && v > 0) || return false
    end
    return true
end
_valid_spd_scale(Σ::AbstractMatrix)::Bool =
    size(Σ, 1) == size(Σ, 2) && _is_spd_matrix(Σ, size(Σ, 1))

function _valid_factor_scale(M::AbstractMatrix)::Bool
    size(M, 1) == size(M, 2) || return false
    p = size(M, 1)
    all(_isfinite_real, M) || return false
    p == 0 && return true
    if istril(M) || istriu(M)
        @inbounds for i in 1:p
            v = _primal_val(M[i, i])
            (isfinite(v) && !iszero(v)) || return false
        end
        return true
    end
    Mp = Float64[Float64(_primal_val(M[i, j])) for i in 1:p, j in 1:p]
    return LinearAlgebra.issuccess(cholesky(Symmetric(Mp * Mp'); check = false))
end

# Extract lower Cholesky scale factor L (with L[j,j] > 0 such that Σ = L * L') and log|Σ| = 2*sum(log, diag(L))
function _spd_lower_and_logdet(Σ::Cholesky)
    L = getL(Σ)
    p = size(L, 1)
    T = float(eltype(L))
    if !LinearAlgebra.issuccess(Σ)
        return LowerTriangular(Matrix{T}(I, p, p)), zero(T)
    end
    ld = p == 0 ? zero(T) : 2 * sum(i -> log(_pos(@inbounds L[i, i])), 1:p; init = zero(T))
    return LowerTriangular(Matrix{T}(L)), convert(T, ld)
end

function _spd_lower_and_logdet(Σ::AbstractMatrix)
    size(Σ, 1) == size(Σ, 2) ||
        throw(DimensionMismatch("Scale matrix Σ must be square, got $(size(Σ))"))
    p = size(Σ, 1)
    T = float(eltype(Σ))
    C = cholesky(Symmetric(Σ isa Matrix ? Σ : Matrix(Σ)); check = false)
    if !LinearAlgebra.issuccess(C)
        return LowerTriangular(Matrix{T}(I, p, p)), zero(T)
    end
    return _spd_lower_and_logdet(C)
end

function _factor_lower_and_logdet(σ::AbstractMatrix)
    size(σ, 1) == size(σ, 2) ||
        throw(DimensionMismatch("Cholesky factor σ must be square, got $(size(σ))"))
    p = size(σ, 1)
    T = float(eltype(σ))
    if istril(σ)
        M_pos = Matrix{T}(σ)
        @inbounds for j in 1:p
            if _primal_val(M_pos[j, j]) < 0
                for i in j:p
                    M_pos[i, j] = -M_pos[i, j]
                end
            end
        end
        if !_valid_factor_scale(σ)
            return LowerTriangular(Matrix{T}(I, p, p)), zero(T)
        end
        ld = p == 0 ? zero(T) : 2 * sum(i -> log(_pos(@inbounds M_pos[i, i])), 1:p; init = zero(T))
        return LowerTriangular(M_pos), convert(T, ld)
    end
    return _spd_lower_and_logdet(_symmetrize_mat!(Matrix{T}(σ * σ')))
end

# Bartlett lower-triangular draw A with A[i,i] ~ Chi(ν - i + 1), A[i,j] ~ N(0, 1) (i > j)
function _bartlett_lower(rng::AbstractRNG, ::Type{FT}, ν, p::Int) where {FT<:AbstractFloat}
    A = zeros(FT, p, p)
    @inbounds for j in 1:p
        df_j = FT(ν) - (j - 1)
        A[j, j] = _rand_chi(rng, FT, df_j)
        for i in (j + 1):p
            A[i, j] = randn(rng, FT)
        end
    end
    return LowerTriangular(A)
end

@inline function _symmetrize_mat!(M::Matrix)
    p = size(M, 1)
    @inbounds for j in 1:p, i in 1:(j - 1)
        v = (M[i, j] + M[j, i]) / 2
        M[i, j] = v
        M[j, i] = v
    end
    return M
end

###############################################################################
# 1. Wishart(ν, Σ) / Wishart(ν, σ) / Wishart(ν, λ)

@parameterized Wishart(ν, Σ)

@doc """
    Wishart(ν, Σ)
    Wishart(; ν, Σ)
    Wishart(; ν, σ)
    Wishart(; ν, λ)

Wishart distribution on `p × p` symmetric positive-definite matrices with
degrees of freedom `ν > p - 1` and scale parameterizations:

- `(ν, Σ)`: SPD scale matrix or `Cholesky` factorization `Σ` (mean `ν * Σ`)
- `(ν, σ)`: lower/square factor `σ` with `Σ = σ * σ'`
- `(ν, λ)`: precision factor `λ` with `Σ⁻¹ = λ' * λ`

Shares its SPD matrix root measure with [`InverseWishart`](@ref) and
[`PSDMatrix`](@ref), and provides Bartlett `StdLogistic` transports.
Keyword aliases: `df` / `nu` → `ν`, `S` / `Ψ` / `Psi` → `Σ`.
""" Wishart

@kwstruct Wishart(ν, Σ)
@kwstruct Wishart(ν, σ)
@kwstruct Wishart(ν, λ)

@kwalias Wishart [
    df  => ν
    nu  => ν
    S   => Σ
    Ψ   => Σ
    Psi => Σ
]

@inline _wishart_dim(d::Wishart{(:ν, :Σ)}) = size(d.Σ, 1)
@inline _wishart_dim(d::Wishart{(:ν, :σ)}) = size(d.σ, 1)
@inline _wishart_dim(d::Wishart{(:ν, :λ)}) = size(d.λ, 1)

@inline _wishart_eltype(d::Wishart{(:ν, :Σ)}) = promote_type(typeof(d.ν), eltype(d.Σ))
@inline _wishart_eltype(d::Wishart{(:ν, :σ)}) = promote_type(typeof(d.ν), eltype(d.σ))
@inline _wishart_eltype(d::Wishart{(:ν, :λ)}) = promote_type(typeof(d.ν), eltype(d.λ))

@inline _wishart_valid_scale(d::Wishart{(:ν, :Σ)}) = _valid_spd_scale(d.Σ)
@inline _wishart_valid_scale(d::Wishart{(:ν, :σ)}) = _valid_factor_scale(d.σ)
@inline _wishart_valid_scale(d::Wishart{(:ν, :λ)}) = _valid_factor_scale(d.λ)

@inline function _wishart_valid_params(d::Wishart)::Bool
    p = _wishart_dim(d)
    return _isfinite_real(d.ν) && d.ν > p - 1 && _wishart_valid_scale(d)
end

MeasureBase.mspace_ndims(::Type{<:Wishart}) = 2
MeasureBase.mspace_flatsize(d::Wishart) = (p = _wishart_dim(d); (p, p))
MeasureBase.mspace_elsize(d::Wishart) = (p = _wishart_dim(d); (p, p))
MeasureBase.massof(::Wishart) = static(1.0)
@inline MeasureBase.getdof(d::Wishart) = (p = _wishart_dim(d); (p * (p + 1)) ÷ 2)
@inline MeasureBase.fast_dof(d::Wishart) = MeasureBase.getdof(d)

function MeasureBase.insupportof(d::Wishart, X)::Bool
    _wishart_valid_params(d) || return false
    return _is_spd_matrix(X, _wishart_dim(d))
end

@inline function _wishart_logdet_Sigma(d::Wishart{(:ν, :Σ)})
    _, ld = _spd_lower_and_logdet(d.Σ)
    return ld
end
@inline function _wishart_logdet_Sigma(d::Wishart{(:ν, :σ)})
    _, ld = _factor_lower_and_logdet(d.σ)
    return ld
end
@inline function _wishart_logdet_Sigma(d::Wishart{(:ν, :λ)})
    p = size(d.λ, 1)
    T = float(eltype(d.λ))
    _valid_factor_scale(d.λ) || return zero(T)
    if istriu(d.λ) || istril(d.λ)
        return p == 0 ? zero(T) : -2 * sum(i -> log(_pos(abs(@inbounds d.λ[i, i]))), 1:p; init = zero(T))
    end
    return -2 * T(first(logabsdet(d.λ isa Matrix ? d.λ : Matrix(d.λ))))
end

@inline function MeasureBase.basemeasure(d::Wishart)
    p = _wishart_dim(d)
    dof = (p * (p + 1)) ÷ 2
    root = MeasureBase.OpaqueRoot(_SPDMatricesTag(), (p, p), dof)
    T = float(_wishart_eltype(d))
    ν_s = _isfinite_real(d.ν) ? T(d.ν) : T(p + 1)
    halfν = ν_s / T(2)
    logw = -(halfν * T(p)) * T(logtwo) -
           halfν * T(_wishart_logdet_Sigma(d)) -
           _multivariate_loggamma(p, halfν)
    return weightedmeasure(convert(T, logw), root)
end

@inline function _wishart_trace_inv(d::Wishart{(:ν, :Σ)}, LX::LowerTriangular)
    LΣ, _ = _spd_lower_and_logdet(d.Σ)
    M = LΣ \ LX
    return sum(abs2, M)
end
@inline function _wishart_trace_inv(d::Wishart{(:ν, :σ)}, LX::LowerTriangular)
    LΣ, _ = _factor_lower_and_logdet(d.σ)
    M = LΣ \ LX
    return sum(abs2, M)
end
@inline function _wishart_trace_inv(d::Wishart{(:ν, :λ)}, LX::LowerTriangular)
    _valid_factor_scale(d.λ) || return zero(float(promote_type(eltype(d.λ), eltype(LX))))
    M = d.λ * LX
    return sum(abs2, M)
end

function MeasureBase.logdensity_def(d::Wishart, X::AbstractMatrix)
    p = _wishart_dim(d)
    T = float(promote_type(_wishart_eltype(d), eltype(X)))
    size(X) == (p, p) || return oftype(zero(T), -Inf)
    p == 0 && return zero(T)
    (_wishart_valid_params(d) && _is_spd_matrix(X, p)) || return oftype(zero(T), -Inf)
    C = cholesky(Symmetric(X isa Matrix ? X : Matrix(X)); check = false)
    LinearAlgebra.issuccess(C) || return oftype(zero(T), -Inf)
    LX = getL(C)
    logdetX = 2 * sum(i -> log(_pos(@inbounds LX[i, i])), 1:p; init = zero(T))
    tr_term = _wishart_trace_inv(d, LX)
    return convert(T, ((T(d.ν) - T(p + 1)) / T(2)) * logdetX - tr_term / T(2))
end
MeasureBase.logdensity_def(::Wishart, ::Any) = -Inf

@inline function _wishart_lower_factor(d::Wishart{(:ν, :Σ)})
    L, _ = _spd_lower_and_logdet(d.Σ)
    return L
end
@inline function _wishart_lower_factor(d::Wishart{(:ν, :σ)})
    L, _ = _factor_lower_and_logdet(d.σ)
    return L
end
@inline function _wishart_lower_factor(d::Wishart{(:ν, :λ)})
    p = size(d.λ, 1)
    T = float(eltype(d.λ))
    _valid_factor_scale(d.λ) || return LowerTriangular(Matrix{T}(I, p, p))
    I_p = Matrix{T}(I, p, p)
    Winv = (d.λ isa Union{LowerTriangular,UpperTriangular,Matrix} ? d.λ : Matrix(d.λ)) \ I_p
    Σ_mat = _symmetrize_mat!(Matrix{T}(Winv * Winv'))
    return getL(cholesky(Symmetric(Σ_mat)))
end

@inline function _wishart_scale_matrix(d::Wishart{(:ν, :Σ)})
    d.Σ isa Cholesky && return Matrix(d.Σ)
    return Matrix(Symmetric(d.Σ isa Matrix ? d.Σ : Matrix(d.Σ)))
end
@inline function _wishart_scale_matrix(d::Wishart{(:ν, :σ)})
    M = Matrix(d.σ * d.σ')
    return _symmetrize_mat!(M)
end
@inline function _wishart_scale_matrix(d::Wishart{(:ν, :λ)})
    p = size(d.λ, 1)
    T = float(eltype(d.λ))
    I_p = Matrix{T}(I, p, p)
    Winv = (d.λ isa Union{LowerTriangular,UpperTriangular,Matrix} ? d.λ : Matrix(d.λ)) \ I_p
    return _symmetrize_mat!(Matrix{T}(Winv * Winv'))
end

function MeasureBase.testvalue(::Type{T}, d::Wishart) where {T}
    FT = T <: AbstractFloat ? T : Float64
    p = _wishart_dim(d)
    _wishart_valid_scale(d) || return Matrix{FT}(I, p, p)
    S = _wishart_scale_matrix(d)
    sc = _isfinite_real(d.ν) && d.ν > 0 ? FT(_primal_val(d.ν)) : one(FT)
    return Matrix{FT}(sc .* S)
end

function Base.rand(rng::AbstractRNG, ::Type{T}, d::Wishart) where {T}
    FT = T <: AbstractFloat ? T : Float64
    _wishart_valid_params(d) ||
        throw(DomainError(paramsof(d), "Wishart requires finite ν > p - 1 and valid SPD scale"))
    rng isa ConstantRNG && return testvalue(FT, d)
    p = _wishart_dim(d)
    p == 0 && return Matrix{FT}(undef, 0, 0)
    L = _wishart_lower_factor(d)
    A = _bartlett_lower(rng, FT, d.ν, p)
    LA = Matrix{FT}(L) * A
    return _symmetrize_mat!(LA * LA')
end

Statistics.mean(d::Wishart) = d.ν .* _wishart_scale_matrix(d)

function Statistics.var(d::Wishart)
    S = _wishart_scale_matrix(d)
    p = size(S, 1)
    T = float(promote_type(typeof(d.ν), eltype(S)))
    V = Matrix{T}(undef, p, p)
    @inbounds for j in 1:p, i in 1:p
        V[i, j] = d.ν * (S[i, j]^2 + S[i, i] * S[j, j])
    end
    return V
end
Statistics.std(d::Wishart) = sqrt.(var(d))

MeasureBase.preferred_stdmeasure(::Type{<:Wishart}) = MeasureBase.StdLogistic

# Bartlett transport: X = (L * A) * (L * A)' <-> A[j,j] ~ Chi(ν - j + 1), A[i,j] ~ StdNormal (i > j)
function MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::Wishart, X)
    p = _wishart_dim(d)
    m = MeasureBase.getdof(d)
    T = float(promote_type(_wishart_eltype(d), X isa AbstractArray ? eltype(X) : Float64))
    !MeasureBase.insupportof(d, X) && return fill(T(NaN), m)
    out = Vector{T}(undef, m)
    m == 0 && return out
    LX = getL(cholesky(Symmetric(X isa Matrix ? X : Matrix(X))))
    LΣ = _wishart_lower_factor(d)
    A = LowerTriangular(Matrix{T}(LΣ)) \ LowerTriangular(Matrix{T}(LX))
    ν_f = float(d.ν)
    idx = 1
    @inbounds for j in 1:p
        df_j = ν_f - (j - 1)
        out[idx] = _chi_to_stdlogistic(df_j, T(A[j, j]))
        idx += 1
        for i in (j + 1):p
            out[idx] = MeasureBase.stdconvert(MeasureBase.StdLogistic, MeasureBase.StdNormal, T(A[i, j]))
            idx += 1
        end
    end
    return out
end

function MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdLogistic},
    d::Wishart,
    l::AbstractVector,
)
    p = _wishart_dim(d)
    m = MeasureBase.getdof(d)
    length(l) == m || MeasureBase._throw_std_length_mismatch()
    T = float(promote_type(_wishart_eltype(d), eltype(l)))
    (any(isnan, l) || !_wishart_valid_params(d)) && return fill(T(NaN), p, p)
    p == 0 && return Matrix{T}(undef, 0, 0)
    A = zeros(T, p, p)
    ν_f = float(d.ν)
    idx = 1
    @inbounds for j in 1:p
        df_j = ν_f - (j - 1)
        A[j, j] = _chi_from_stdlogistic(df_j, T(l[idx]))
        idx += 1
        for i in (j + 1):p
            A[i, j] = MeasureBase.stdconvert(MeasureBase.StdNormal, MeasureBase.StdLogistic, T(l[idx]))
            idx += 1
        end
    end
    LΣ = _wishart_lower_factor(d)
    LA = Matrix{T}(LΣ) * LowerTriangular(A)
    return _symmetrize_mat!(LA * LA')
end

###############################################################################
# 2. InverseWishart(ν, Σ) / InverseWishart(ν, σ)  (aliases Ψ => Σ, Psi => Σ, S => Σ)

@parameterized InverseWishart(ν, Σ)

@doc """
    InverseWishart(ν, Σ)
    InverseWishart(; ν, Σ)
    InverseWishart(; ν, σ)

Inverse-Wishart distribution on `p × p` symmetric positive-definite matrices
(`X⁻¹ ~ Wishart(ν, Σ⁻¹)`) with degrees of freedom `ν > p - 1` and scale matrix
or `Cholesky` factorization `Σ` (or lower/square factor `σ` with `Σ = σ * σ'`;
mean `Σ / (ν - p - 1)` for `ν > p + 1`).

Shares its SPD matrix root measure with [`Wishart`](@ref) and [`PSDMatrix`](@ref),
and provides Bartlett `StdLogistic` transports.
Keyword aliases: `df` / `nu` → `ν`, `Ψ` / `Psi` / `S` → `Σ`.
""" InverseWishart

@kwstruct InverseWishart(ν, Σ)
@kwstruct InverseWishart(ν, σ)

@kwalias InverseWishart [
    df  => ν
    nu  => ν
    Ψ   => Σ
    Psi => Σ
    S   => Σ
]

@inline _invwishart_dim(d::InverseWishart{(:ν, :Σ)}) = size(d.Σ, 1)
@inline _invwishart_dim(d::InverseWishart{(:ν, :σ)}) = size(d.σ, 1)

@inline _invwishart_eltype(d::InverseWishart{(:ν, :Σ)}) = promote_type(typeof(d.ν), eltype(d.Σ))
@inline _invwishart_eltype(d::InverseWishart{(:ν, :σ)}) = promote_type(typeof(d.ν), eltype(d.σ))

@inline _invwishart_valid_scale(d::InverseWishart{(:ν, :Σ)}) = _valid_spd_scale(d.Σ)
@inline _invwishart_valid_scale(d::InverseWishart{(:ν, :σ)}) = _valid_factor_scale(d.σ)

@inline function _invwishart_valid_params(d::InverseWishart)::Bool
    p = _invwishart_dim(d)
    return _isfinite_real(d.ν) && d.ν > p - 1 && _invwishart_valid_scale(d)
end

MeasureBase.mspace_ndims(::Type{<:InverseWishart}) = 2
MeasureBase.mspace_flatsize(d::InverseWishart) = (p = _invwishart_dim(d); (p, p))
MeasureBase.mspace_elsize(d::InverseWishart) = (p = _invwishart_dim(d); (p, p))
MeasureBase.massof(::InverseWishart) = static(1.0)
@inline MeasureBase.getdof(d::InverseWishart) = (p = _invwishart_dim(d); (p * (p + 1)) ÷ 2)
@inline MeasureBase.fast_dof(d::InverseWishart) = MeasureBase.getdof(d)

function MeasureBase.insupportof(d::InverseWishart, X)::Bool
    _invwishart_valid_params(d) || return false
    return _is_spd_matrix(X, _invwishart_dim(d))
end

@inline function _invwishart_lower_and_logdet(d::InverseWishart{(:ν, :Σ)})
    return _spd_lower_and_logdet(d.Σ)
end
@inline function _invwishart_lower_and_logdet(d::InverseWishart{(:ν, :σ)})
    return _factor_lower_and_logdet(d.σ)
end

@inline function _invwishart_scale_matrix(d::InverseWishart{(:ν, :Σ)})
    d.Σ isa Cholesky && return Matrix(d.Σ)
    return Matrix(Symmetric(d.Σ isa Matrix ? d.Σ : Matrix(d.Σ)))
end
@inline function _invwishart_scale_matrix(d::InverseWishart{(:ν, :σ)})
    return _symmetrize_mat!(Matrix(d.σ * d.σ'))
end

@inline function MeasureBase.basemeasure(d::InverseWishart)
    p = _invwishart_dim(d)
    dof = (p * (p + 1)) ÷ 2
    root = MeasureBase.OpaqueRoot(_SPDMatricesTag(), (p, p), dof)
    T = float(_invwishart_eltype(d))
    ν_s = _isfinite_real(d.ν) ? T(d.ν) : T(p + 1)
    halfν = ν_s / T(2)
    _, logdetΨ = _invwishart_lower_and_logdet(d)
    logw = -(halfν * T(p)) * T(logtwo) +
           halfν * T(logdetΨ) -
           _multivariate_loggamma(p, halfν)
    return weightedmeasure(convert(T, logw), root)
end

function MeasureBase.logdensity_def(d::InverseWishart, X::AbstractMatrix)
    p = _invwishart_dim(d)
    T = float(promote_type(_invwishart_eltype(d), eltype(X)))
    size(X) == (p, p) || return oftype(zero(T), -Inf)
    p == 0 && return zero(T)
    (_invwishart_valid_params(d) && _is_spd_matrix(X, p)) || return oftype(zero(T), -Inf)
    C = cholesky(Symmetric(X isa Matrix ? X : Matrix(X)); check = false)
    LinearAlgebra.issuccess(C) || return oftype(zero(T), -Inf)
    LX = getL(C)
    logdetX = 2 * sum(i -> log(_pos(@inbounds LX[i, i])), 1:p; init = zero(T))
    LΨ, _ = _invwishart_lower_and_logdet(d)
    M = LX \ LΨ
    tr_term = sum(abs2, M)
    return convert(T, -((T(d.ν) + T(p + 1)) / T(2)) * logdetX - tr_term / T(2))
end
MeasureBase.logdensity_def(::InverseWishart, ::Any) = -Inf

function MeasureBase.testvalue(::Type{T}, d::InverseWishart) where {T}
    FT = T <: AbstractFloat ? T : Float64
    p = _invwishart_dim(d)
    _invwishart_valid_scale(d) || return Matrix{FT}(I, p, p)
    Ψ = _invwishart_scale_matrix(d)
    denom = _isfinite_real(d.ν) && d.ν > p + 1 ? FT(_primal_val(d.ν) - p - 1) : one(FT)
    return Matrix{FT}(Ψ ./ denom)
end

function Base.rand(rng::AbstractRNG, ::Type{T}, d::InverseWishart) where {T}
    FT = T <: AbstractFloat ? T : Float64
    _invwishart_valid_params(d) ||
        throw(DomainError(paramsof(d), "InverseWishart requires finite ν > p - 1 and valid SPD scale"))
    rng isa ConstantRNG && return testvalue(FT, d)
    p = _invwishart_dim(d)
    p == 0 && return Matrix{FT}(undef, 0, 0)
    LΨ, _ = _invwishart_lower_and_logdet(d)
    A = _bartlett_lower(rng, FT, d.ν, p)
    B = A \ Matrix{FT}(LΨ)'
    return _symmetrize_mat!(Matrix{FT}(B' * B))
end

function Statistics.mean(d::InverseWishart)
    p = _invwishart_dim(d)
    Ψ = _invwishart_scale_matrix(d)
    T = float(promote_type(typeof(d.ν), eltype(Ψ)))
    (_isfinite_real(d.ν) && d.ν > p + 1) || return fill(T(NaN), p, p)
    return Matrix{T}(Ψ ./ T(d.ν - p - 1))
end

function Statistics.var(d::InverseWishart)
    p = _invwishart_dim(d)
    Ψ = _invwishart_scale_matrix(d)
    T = float(promote_type(typeof(d.ν), eltype(Ψ)))
    (_isfinite_real(d.ν) && d.ν > p + 1) || return fill(T(NaN), p, p)
    d.ν > p + 3 || return fill(T(Inf), p, p)
    c1 = T(d.ν - p + 1)
    c2 = T(d.ν - p - 1)
    denom = T(d.ν - p) * c2^2 * T(d.ν - p - 3)
    V = Matrix{T}(undef, p, p)
    @inbounds for j in 1:p, i in 1:p
        V[i, j] = (c1 * Ψ[i, j]^2 + c2 * Ψ[i, i] * Ψ[j, j]) / denom
    end
    return V
end
Statistics.std(d::InverseWishart) = sqrt.(var(d))

MeasureBase.preferred_stdmeasure(::Type{<:InverseWishart}) = MeasureBase.StdLogistic

# Bartlett transport: Y = (LΨ * A⁻ᵀ) * (LΨ * A⁻ᵀ)' <=> (LΨ⁻¹ * Y * LΨ⁻ᵀ)⁻¹ = A * A'
function MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::InverseWishart, Y)
    p = _invwishart_dim(d)
    m = MeasureBase.getdof(d)
    T = float(promote_type(_invwishart_eltype(d), Y isa AbstractArray ? eltype(Y) : Float64))
    !MeasureBase.insupportof(d, Y) && return fill(T(NaN), m)
    out = Vector{T}(undef, m)
    m == 0 && return out
    LΨ, _ = _invwishart_lower_and_logdet(d)
    LY = getL(cholesky(Symmetric(Y isa Matrix ? Y : Matrix(Y))))
    R = LowerTriangular(Matrix{T}(LΨ)) \ LowerTriangular(Matrix{T}(LY))
    I_p = Matrix{T}(I, p, p)
    Q = LowerTriangular(R) \ I_p
    Minv = _symmetrize_mat!(Matrix{T}(Q' * Q))
    A = getL(cholesky(Symmetric(Minv)))
    ν_f = float(d.ν)
    idx = 1
    @inbounds for j in 1:p
        df_j = ν_f - (j - 1)
        out[idx] = _chi_to_stdlogistic(df_j, T(A[j, j]))
        idx += 1
        for i in (j + 1):p
            out[idx] = MeasureBase.stdconvert(MeasureBase.StdLogistic, MeasureBase.StdNormal, T(A[i, j]))
            idx += 1
        end
    end
    return out
end

function MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdLogistic},
    d::InverseWishart,
    l::AbstractVector,
)
    p = _invwishart_dim(d)
    m = MeasureBase.getdof(d)
    length(l) == m || MeasureBase._throw_std_length_mismatch()
    T = float(promote_type(_invwishart_eltype(d), eltype(l)))
    (any(isnan, l) || !_invwishart_valid_params(d)) && return fill(T(NaN), p, p)
    p == 0 && return Matrix{T}(undef, 0, 0)
    A = zeros(T, p, p)
    ν_f = float(d.ν)
    idx = 1
    @inbounds for j in 1:p
        df_j = ν_f - (j - 1)
        A[j, j] = _chi_from_stdlogistic(df_j, T(l[idx]))
        idx += 1
        for i in (j + 1):p
            A[i, j] = MeasureBase.stdconvert(MeasureBase.StdNormal, MeasureBase.StdLogistic, T(l[idx]))
            idx += 1
        end
    end
    LΨ, _ = _invwishart_lower_and_logdet(d)
    B = LowerTriangular(A) \ Matrix{T}(LΨ)'
    return _symmetrize_mat!(Matrix{T}(B' * B))
end
