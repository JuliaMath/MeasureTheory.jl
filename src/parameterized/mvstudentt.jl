# Multivariate Student-t distribution

export MvStudentT

# Spherical k-dimensional Student-t measure t_ν(0, I_k) (distinct from independent `StudentT(ν)^k`!)
struct _StdMvStudentT{V} <: AbstractMeasure
    ν::V
    k::Int
end


MeasureBase.Adapt.adapt_structure(to, d::_StdMvStudentT) =
    _StdMvStudentT(MeasureBase.Adapt.adapt(to, d.ν), d.k)

MeasureBase.mspace_ndims(::Type{<:_StdMvStudentT}) = 1
MeasureBase.mspace_flatsize(d::_StdMvStudentT) = (d.k,)
MeasureBase.mspace_elsize(d::_StdMvStudentT) = (d.k,)
MeasureBase.massof(::_StdMvStudentT) = static(1.0)
Base.size(d::_StdMvStudentT) = (d.k,)

@inline MeasureBase.insupportof(d::_StdMvStudentT, z) =
    _ispos_real(d.ν) && z isa AbstractVector && length(z) == d.k && all(_isfinite_real, z)

@inline function _std_mvt_lognorm(ν, k::Int)
    T = float(typeof(ν))
    k == 0 && return zero(T)
    fν = T(_pos(ν))
    hk = T(k) / T(2)
    hν = fν / T(2)
    # log(Γ(hν + hk) / Γ(hν)): for large ν, the `loggamma`s would cancel
    logratio = fν > 1000 ? T(loggamma(hk)) - T(logbeta(hν, hk)) : T(loggamma(hν + hk)) - T(loggamma(hν))
    return convert(T, logratio - hk * (log(fν) + T(logπ)))
end

@inline function MeasureBase.basemeasure(d::_StdMvStudentT)
    weightedmeasure(_std_mvt_lognorm(d.ν, d.k), LebesgueBase()^d.k)
end

MeasureBase.rootmeasure(d::_StdMvStudentT) = LebesgueBase()^d.k

@inline function MeasureBase.logdensity_def(d::_StdMvStudentT, z::AbstractVector)
    T = float(promote_type(typeof(d.ν), eltype(z)))
    d.k == 0 && return zero(T)
    fν = T(_pos(d.ν))
    return convert(T, -((fν + T(d.k)) / T(2)) * _log1p_normsq(z, fν))
end

@inline function _log1p_normsq(z, ν)
    ratio = _mv_column_sums(x -> _finite(x)^2, z) / ν
    isinf(_primal_val(ratio)) || return log1p(ratio)
    # Rescale before squaring. Even the norm can overflow near floatmax.
    scale = maximum(x -> abs(_finite(x)), z)
    scaled_sq = _mv_column_sums(x -> (_finite(x) / scale)^2, z)
    return 2 * log(scale) - log(ν) + log(scaled_sq)
end

function MeasureBase.batched_logdensity_def(d::_StdMvStudentT, Z::AbstractArray)
    ndims(Z) ≥ 1 && size(Z, 1) == d.k || MeasureBase._throw_size_mismatch()
    T = float(promote_type(typeof(d.ν), eltype(Z)))
    ν = T(_pos(d.ν))
    Zc = _mv_as_columns(Z)
    if MeasureBase._is_host_array(Z)
        Zc isa AbstractVector && return logdensity_def(d, Zc)
        return _mv_batch_results(map(z -> logdensity_def(d, z), eachcol(Zc)), Z)
    end
    squares = _mv_column_sums(z -> _finite(z)^2, Zc)
    return _mv_batch_results(T.(-(ν + d.k) / 2 .* log1p.(squares ./ ν)), Z)
end

function MeasureBase.batched_logdensityof_impl(d::_StdMvStudentT, Z::AbstractArray)
    ℓ = MeasureBase.batched_logdensity_def(d, Z) .+ _std_mvt_lognorm(d.ν, d.k)
    inside = _mv_batch_results(_mv_column_all(_isfinite_real, _mv_as_columns(Z)), Z)
    return ifelse.(inside .& _ispos_real(d.ν), ℓ, oftype.(ℓ, -Inf))
end

function MeasureBase.testvalue(::Type{T}, d::_StdMvStudentT) where {T}
    FT = _float_type(T)
    return zeros(FT, d.k)
end

_check_dof(d) = _ispos_real(d.ν) ||
    throw(DomainError(d.ν, "MvStudentT degrees of freedom ν must be positive and finite"))

function MeasureBase.rand_impl(ctx::GenContext, d::_StdMvStudentT)
    _check_dof(d)
    return _normal_to_student!(MeasureBase._randn_bulk(ctx, (d.k,)), ctx, d.ν)
end

function MeasureBase.batched_rand_impl(ctx::GenContext, d::_StdMvStudentT, sz::MeasureBase.SizeLike)
    MeasureBase._on_host(ctx) || return MeasureBase._rand_default(ctx, d, sz)
    _check_dof(d)
    Z = MeasureBase._randn_bulk(ctx, (d.k, MeasureBase.asnonstatic(sz)...))
    foreach(z -> _normal_to_student!(z, ctx, d.ν), eachcol(_mv_as_columns(Z)))
    return Z
end

function _normal_to_student!(z, ctx, ν)
    T = get_precision(ctx)
    z .*= sqrt(T(ν) / _rand_chisq(get_rng(ctx), T, ν))
    return z
end

@inline MeasureBase.getdof(d::_StdMvStudentT) = d.k
@inline MeasureBase.fast_dof(d::_StdMvStudentT) = d.k
MeasureBase.preferred_stdmeasure(::Type{<:_StdMvStudentT}) = MeasureBase.StdLogistic

# Rosenblatt conditional transport: z_j | z_{1:j-1} ~ sqrt((ν + ∑_{i<j} z_i^2)/(ν + j - 1)) * TDist(ν + j - 1)
function MeasureBase.transport_to_std(
    ::Type{MeasureBase.StdLogistic},
    d::_StdMvStudentT,
    z::AbstractVector,
)
    k = d.k
    length(z) == k || MeasureBase._throw_size_mismatch()
    T = float(promote_type(typeof(d.ν), eltype(z)))
    !MeasureBase.insupportof(d, z) && return fill(T(NaN), k)
    out = Vector{T}(undef, k)
    sq = zero(T)
    ν_f = float(d.ν)
    fν = T(d.ν)
    @inbounds for j in 1:k
        df_j = ν_f + (j - 1)
        s_j = sqrt((fν + sq) / (fν + T(j - 1)))
        zj = T(z[j])
        out[j] = transport_to_std(StdLogistic, StudentT(df_j), zj / s_j)
        sq += zj^2
    end
    return out
end

function MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdLogistic},
    d::_StdMvStudentT,
    l::AbstractVector,
)
    k = d.k
    length(l) == k || MeasureBase._throw_std_length_mismatch()
    T = float(promote_type(typeof(d.ν), eltype(l)))
    (any(isnan, l) || !_ispos_real(d.ν)) && return fill(T(NaN), k)
    out = Vector{T}(undef, k)
    sq = zero(T)
    ν_f = float(d.ν)
    fν = T(d.ν)
    @inbounds for j in 1:k
        df_j = ν_f + (j - 1)
        s_j = sqrt((fν + sq) / (fν + T(j - 1)))
        tj = transport_from_std(StdLogistic, StudentT(df_j), T(l[j]))
        zj = s_j * T(tj)
        out[j] = zj
        sq += zj^2
    end
    return out
end

function MeasureBase.batched_transport_to_std(
    ::Type{S},
    d::_StdMvStudentT,
    Z::AbstractArray,
) where {S<:MeasureBase.StdMeasure}
    k = d.k
    ndims(Z) >= 1 && size(Z, 1) == k || MeasureBase._throw_size_mismatch()
    if Z isa AbstractVector
        l = MeasureBase.transport_to_std(MeasureBase.StdLogistic, d, Z)
        return S === MeasureBase.StdLogistic ? l :
               MeasureBase.stdconvert(S, MeasureBase.StdLogistic, l)
    end
    Zc = _mv_as_columns(Z)
    T = float(promote_type(typeof(d.ν), eltype(Z)))
    Lc = Matrix{T}(undef, size(Zc))
    @inbounds for col in axes(Zc, 2)
        Lc[:, col] .= MeasureBase.transport_to_std(MeasureBase.StdLogistic, d, @view(Zc[:, col]))
    end
    L = _mv_from_columns(Lc, Z)
    return S === MeasureBase.StdLogistic ? L :
           MeasureBase.stdconvert(S, MeasureBase.StdLogistic, L)
end

function MeasureBase.batched_transport_from_std(
    ::Type{S},
    d::_StdMvStudentT,
    U::AbstractArray,
) where {S<:MeasureBase.StdMeasure}
    k = d.k
    ndims(U) >= 1 && size(U, 1) == k || MeasureBase._throw_std_length_mismatch()
    L = S === MeasureBase.StdLogistic ? U :
        MeasureBase.stdconvert(MeasureBase.StdLogistic, S, U)
    L isa AbstractVector && return MeasureBase.transport_from_std(MeasureBase.StdLogistic, d, L)
    Lc = _mv_as_columns(L)
    T = float(promote_type(typeof(d.ν), eltype(L)))
    Zc = Matrix{T}(undef, size(Lc))
    @inbounds for col in axes(Lc, 2)
        Zc[:, col] .= MeasureBase.transport_from_std(MeasureBase.StdLogistic, d, @view(Lc[:, col]))
    end
    return _mv_from_columns(Zc, L)
end

###############################################################################
# Parameterized MvStudentT

@parameterized MvStudentT(ν, μ, σ)

@doc """
    MvStudentT(ν, μ)
    MvStudentT(ν, μ, σ)
    MvStudentT(ν, μ, C::Cholesky)
    MvStudentT(ν, C::Cholesky)
    MvStudentT(; ν, kwargs...)

Multivariate Student's ``t``-distribution with `ν > 0` degrees of freedom. The location `μ` and the scale `σ`, `λ`, `Σ` or
`Λ` have the same forms and the same meaning as for [`MvNormal`](@ref). A positional `Cholesky` factorization is one of
`Σ`. The covariance is `ν / (ν - 2) * Σ` for `ν > 2`.

Keyword aliases: `df` / `nu` → `ν`.
""" MvStudentT

@kwstruct MvStudentT(ν, μ)
@kwstruct MvStudentT(ν, σ)
@kwstruct MvStudentT(ν, λ)
@kwstruct MvStudentT(ν, Σ)
@kwstruct MvStudentT(ν, Λ)
@kwstruct MvStudentT(ν, μ, σ)
@kwstruct MvStudentT(ν, μ, λ)
@kwstruct MvStudentT(ν, μ, Σ)
@kwstruct MvStudentT(ν, μ, Λ)

MvStudentT(ν::Real, μ::AbstractVector) = MvStudentT((ν = ν, μ = μ))
MvStudentT(ν::Real, Σ::Cholesky) = MvStudentT((ν = ν, Σ = Σ))
MvStudentT(ν::Real, μ::AbstractVector, Σ::Cholesky) = MvStudentT((ν = ν, μ = μ, Σ = Σ))
MvStudentT(par::MatrixScatter) = _from_params(MvStudentT, factorized(par))

@kwalias MvStudentT [
    df => ν
    nu => ν
]

@inline _affine_parent(d::MvStudentT, k) = _StdMvStudentT(d.ν, only(k))
