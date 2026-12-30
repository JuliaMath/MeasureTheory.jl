# Multivariate Student-t distribution `MvStudentT`
# Spherical base `_StdMvStudentT(ν, k)` on R^k pushed forward via `AffinePushfwd`
# across all 9 location-scatter parameterizations `(μ, σ, λ, Σ, Λ)` matching `MvNormal`.

export MvStudentT

# Spherical k-dimensional Student-t measure t_ν(0, I_k) (distinct from independent `StudentT(ν)^k`!)
struct _StdMvStudentT{V} <: AbstractMeasure
    ν::V
    k::Int
end

Base.:(==)(a::_StdMvStudentT, b::_StdMvStudentT) = a.ν == b.ν && a.k == b.k
Base.isequal(a::_StdMvStudentT, b::_StdMvStudentT) = isequal(a.ν, b.ν) && a.k == b.k
Base.hash(d::_StdMvStudentT, h::UInt) = hash(d.k, hash(d.ν, hash(:_StdMvStudentT, h)))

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
    return convert(T, T(loggamma(hν + hk)) - T(loggamma(hν)) - hk * (log(fν) + T(logπ)))
end

@inline function MeasureBase.basemeasure(d::_StdMvStudentT)
    weightedmeasure(_std_mvt_lognorm(d.ν, d.k), LebesgueBase()^d.k)
end

@inline function MeasureBase.logdensity_def(d::_StdMvStudentT, z::AbstractVector)
    T = float(promote_type(typeof(d.ν), eltype(z)))
    d.k == 0 && return zero(T)
    fν = T(_pos(d.ν))
    sq = sum(zi -> _finite(zi)^2, z; init = zero(T))
    return convert(T, -((fν + T(d.k)) / T(2)) * log1p(sq / fν))
end
MeasureBase.logdensity_def(::_StdMvStudentT, x) = _neg_inf(x)

function MeasureBase.testvalue(::Type{T}, d::_StdMvStudentT) where {T}
    FT = T <: AbstractFloat ? T : Float64
    return zeros(FT, d.k)
end

function Base.rand(rng::AbstractRNG, ::Type{T}, d::_StdMvStudentT) where {T}
    _ispos_real(d.ν) ||
        throw(DomainError(d.ν, "MvStudentT degrees of freedom ν must be positive and finite"))
    FT = T <: AbstractFloat ? T : Float64
    d.k == 0 && return zeros(FT, 0)
    rng isa ConstantRNG && return zeros(FT, d.k)
    g = randn(rng, FT, d.k)
    w = _dist_rand(rng, FT, Dists.Chisq(d.ν))
    scale = sqrt(FT(d.ν) / w)
    g .*= scale
    return g
end

@inline MeasureBase.rand_impl(ctx::MeasureBase.GenContext, d::_StdMvStudentT) =
    rand(MeasureBase.get_rng(ctx), MeasureBase.get_precision(ctx), d)

function Statistics.mean(d::_StdMvStudentT)
    T = float(typeof(d.ν))
    return (_ispos_real(d.ν) && d.ν > 1) ? zeros(T, d.k) : fill(T(NaN), d.k)
end

function Statistics.var(d::_StdMvStudentT)
    T = float(typeof(d.ν))
    !_ispos_real(d.ν) && return fill(T(NaN), d.k)
    v = d.ν > 2 ? T(d.ν / (d.ν - 2)) : (d.ν > 1 ? T(Inf) : T(NaN))
    return fill(v, d.k)
end
Statistics.std(d::_StdMvStudentT) = sqrt.(var(d))

function Statistics.cov(d::_StdMvStudentT)
    T = float(typeof(d.ν))
    !_ispos_real(d.ν) && return fill(T(NaN), d.k, d.k)
    if d.ν > 2
        v = T(d.ν / (d.ν - 2))
        return Matrix(v * I(d.k))
    elseif d.ν > 1
        return fill(T(Inf), d.k, d.k)
    else
        return fill(T(NaN), d.k, d.k)
    end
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
        out[j] = MeasureBase.transport_to_std(
            MeasureBase.StdLogistic,
            Dists.TDist(df_j; check_args = false),
            zj / s_j,
        )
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
        tj = MeasureBase.transport_from_std(
            MeasureBase.StdLogistic,
            Dists.TDist(df_j; check_args = false),
            T(l[j]),
        )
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

@kwstruct MvStudentT(ν, μ)
@kwstruct MvStudentT(ν, σ)
@kwstruct MvStudentT(ν, λ)
@kwstruct MvStudentT(ν, μ, σ)
@kwstruct MvStudentT(ν, μ, λ)
@kwstruct MvStudentT(ν, Σ)
@kwstruct MvStudentT(ν, Λ)
@kwstruct MvStudentT(ν, μ, Σ)
@kwstruct MvStudentT(ν, μ, Λ)

MvStudentT(ν::Real, μ::AbstractVector) = MvStudentT((ν = ν, μ = μ))
MvStudentT(ν::Real, Σ::Cholesky) = MvStudentT((ν = ν, Σ = Σ))
MvStudentT(ν::Real, μ::AbstractVector, Σ::Cholesky) = MvStudentT((ν = ν, μ = μ, Σ = Σ))

@kwalias MvStudentT [
    df => ν
    nu => ν
]

@inline function _mvt_affine_nt(d::MvStudentT{N}) where {N}
    af_keys = Base.tail(N)
    return NamedTuple{af_keys}(map(k -> getproperty(d, k), af_keys))
end

MeasureBase.mspace_ndims(::Type{<:MvStudentT}) = 1
MeasureBase.mspace_flatsize(d::MvStudentT) = size(proxy(d))
MeasureBase.mspace_elsize(d::MvStudentT) = size(proxy(d))

@inline function MeasureBase.proxy(d::MvStudentT)
    af = _mvt_affine_nt(d)
    sd = supportdim(af)
    k = sd === () ? length(d.μ) : only(sd)
    return affine(af, _StdMvStudentT(d.ν, k))
end

@inline function MeasureBase.proxy(d::MvStudentT{(:ν, :Σ),Tuple{V,C}}) where {V,C<:Cholesky}
    k = size(d.Σ, 1)
    return affine((σ = getL(d.Σ),), _StdMvStudentT(d.ν, k))
end
@inline function MeasureBase.proxy(d::MvStudentT{(:ν, :Σ),Tuple{V,M}}) where {V,M<:AbstractMatrix}
    C = cholesky(Symmetric(d.Σ isa Matrix ? d.Σ : Matrix(d.Σ)))
    k = size(C, 1)
    return affine((σ = getL(C),), _StdMvStudentT(d.ν, k))
end
@inline function MeasureBase.proxy(d::MvStudentT{(:ν, :Λ),Tuple{V,C}}) where {V,C<:Cholesky}
    k = size(d.Λ, 1)
    return affine((λ = getU(d.Λ),), _StdMvStudentT(d.ν, k))
end
@inline function MeasureBase.proxy(d::MvStudentT{(:ν, :Λ),Tuple{V,M}}) where {V,M<:AbstractMatrix}
    C = cholesky(Symmetric(d.Λ isa Matrix ? d.Λ : Matrix(d.Λ)))
    k = size(C, 1)
    return affine((λ = getU(C),), _StdMvStudentT(d.ν, k))
end
@inline function MeasureBase.proxy(d::MvStudentT{(:ν, :μ, :Σ),Tuple{V,T,C}}) where {V,T,C<:Cholesky}
    k = size(d.Σ, 1)
    return affine((μ = d.μ, σ = getL(d.Σ)), _StdMvStudentT(d.ν, k))
end
@inline function MeasureBase.proxy(d::MvStudentT{(:ν, :μ, :Σ),Tuple{V,T,M}}) where {V,T,M<:AbstractMatrix}
    C = cholesky(Symmetric(d.Σ isa Matrix ? d.Σ : Matrix(d.Σ)))
    k = size(C, 1)
    return affine((μ = d.μ, σ = getL(C)), _StdMvStudentT(d.ν, k))
end
@inline function MeasureBase.proxy(d::MvStudentT{(:ν, :μ, :Λ),Tuple{V,T,C}}) where {V,T,C<:Cholesky}
    k = size(d.Λ, 1)
    return affine((μ = d.μ, λ = getU(d.Λ)), _StdMvStudentT(d.ν, k))
end
@inline function MeasureBase.proxy(d::MvStudentT{(:ν, :μ, :Λ),Tuple{V,T,M}}) where {V,T,M<:AbstractMatrix}
    C = cholesky(Symmetric(d.Λ isa Matrix ? d.Λ : Matrix(d.Λ)))
    k = size(C, 1)
    return affine((μ = d.μ, λ = getU(C)), _StdMvStudentT(d.ν, k))
end

supportdim(d::MvStudentT) = parent(proxy(d)).k

@useproxy MvStudentT

MeasureBase.basemeasure_depth(::MvStudentT) = static(3)

Base.rand(rng::AbstractRNG, ::Type{T}, d::MvStudentT) where {T} = rand(rng, T, proxy(d))

function as(d::MvStudentT)
    p = proxy(d)
    m = only(size(p))
    if rank(getfield(p, :f)) == m
        return as(Array, m)
    else
        error("TransformVariables.as not implemented for rank-deficient MvStudentT")
    end
end

function Statistics.mean(d::MvStudentT)
    p = proxy(d)
    f = getfield(p, :f)
    m = only(size(p))
    k = supportdim(d)
    T = float(promote_type(typeof(d.ν), _affine_par_eltype(f)))
    (_ispos_real(d.ν) && d.ν > 1) || return fill(T(NaN), m)
    return convert(Vector{T}, collect(f(zeros(T, k))))
end

function Statistics.cov(d::MvStudentT)
    p = proxy(d)
    f = getfield(p, :f)
    m = only(size(p))
    k = supportdim(d)
    T = float(promote_type(typeof(d.ν), _affine_par_eltype(f)))
    (!_ispos_real(d.ν) || d.ν <= 1) && return fill(T(NaN), m, m)
    d.ν <= 2 && return fill(T(Inf), m, m)
    Σ_unit = cov(AffinePushfwd(f, Normal()^k))
    return (T(d.ν) / T(d.ν - 2)) .* Matrix{T}(Σ_unit)
end

Statistics.var(d::MvStudentT) = diag(cov(d))
Statistics.std(d::MvStudentT) = sqrt.(var(d))

function distproxy(d::MvStudentT)
    p = proxy(d)
    f = getfield(p, :f)
    k = supportdim(d)
    m = only(size(p))
    m == k || throw(ArgumentError("distproxy requires full-dimensional MvStudentT"))
    μ_vec = collect(float.(f(zeros(k))))
    Σ_mat = Symmetric(Matrix(float.(cov(AffinePushfwd(f, Normal()^k)))))
    return Dists.MvTDist(float(d.ν), μ_vec, Matrix(Σ_mat))
end

MeasureBase.preferred_stdmeasure(::Type{<:MvStudentT}) = MeasureBase.StdLogistic

@inline function MeasureBase.transport_to_std(
    ::Type{S},
    d::MvStudentT,
    y,
) where {S<:MeasureBase.StdMeasure}
    MeasureBase.transport_to_std(S, proxy(d), y)
end
@inline function MeasureBase.transport_from_std(
    ::Type{S},
    d::MvStudentT,
    z,
) where {S<:MeasureBase.StdMeasure}
    MeasureBase.transport_from_std(S, proxy(d), z)
end
@inline function MeasureBase.batched_transport_to_std(
    ::Type{S},
    d::MvStudentT,
    Y::AbstractArray,
) where {S<:MeasureBase.StdMeasure}
    MeasureBase.batched_transport_to_std(S, proxy(d), Y)
end
@inline function MeasureBase.batched_transport_from_std(
    ::Type{S},
    d::MvStudentT,
    Z::AbstractArray,
) where {S<:MeasureBase.StdMeasure}
    MeasureBase.batched_transport_from_std(S, proxy(d), Z)
end

function MeasureBase.batched_logdensity_def(d::MvStudentT, X::AbstractArray)
    p = proxy(d)
    f = getfield(p, :f)
    m = only(size(p))
    k = supportdim(d)
    ndims(X) >= 1 && size(X, 1) == m || MeasureBase._throw_size_mismatch()
    Xc = _mv_as_columns(X)
    T_out = float(promote_type(typeof(d.ν), _affine_par_eltype(f), eltype(Xc)))
    if Xc isa AbstractMatrix && size(Xc, 2) == 0
        return _mv_batch_results(similar(Xc, T_out, 0), X)
    end
    fν = T_out(_pos(d.ν))
    Zc = _mvn_pullback_cols(f, Xc)
    sq = _mv_column_sums(z -> _finite(z)^2, Zc)
    c = -((fν + T_out(k)) / T_out(2))
    ℓ = c .* log1p.(sq ./ fν)
    return _mv_batch_results(ℓ, X)
end

function MeasureBase.batched_logdensityof_impl(d::MvStudentT, X::AbstractArray)
    p = proxy(d)
    f = getfield(p, :f)
    m = only(size(p))
    k = supportdim(d)
    ndims(X) >= 1 && size(X, 1) == m || MeasureBase._throw_size_mismatch()
    ladj = _affine_root_logweight(f, LebesgueBase()^k)
    lnorm = _std_mvt_lognorm(d.ν, k)
    Xc = _mv_as_columns(X)
    Zc, ins_x = _mvn_pullback_and_mask(f, k, m, Xc)
    ins = _ispos_real(d.ν) ? ins_x : (ins_x .& false)
    T_out = float(promote_type(typeof(d.ν), _affine_par_eltype(f), eltype(Xc)))
    fν = T_out(_pos(d.ν))
    sq = _mv_column_sums(z -> _finite(z)^2, Zc)
    ℓ = (-((fν + T_out(k)) / T_out(2))) .* log1p.(sq ./ fν) .+ (lnorm + ladj)
    return _mv_batch_results(_mv_masked(ℓ, ins), X)
end

function MeasureBase.batched_rand_impl(
    ctx::MeasureBase.GenContext,
    d::MvStudentT,
    sz::MeasureBase.SizeLike,
)
    _ispos_real(d.ν) ||
        throw(DomainError(d.ν, "MvStudentT degrees of freedom ν must be positive and finite"))
    MeasureBase._on_host(ctx) || return MeasureBase._rand_default(ctx, d, sz)
    p = proxy(d)
    f = getfield(p, :f)
    m = only(size(p))
    k = supportdim(d)
    T = MeasureBase.get_precision(ctx)
    rng = MeasureBase.get_rng(ctx)
    sz_ns = MeasureBase.asnonstatic(sz)
    if rng isa ConstantRNG
        return MeasureBase._const_batch(ctx, testvalue(T, d), sz)
    end
    sz_ns === () && return MeasureBase.convert_realtype(T, rand(rng, T, d))
    G = MeasureBase._randn_bulk(ctx, (k, sz_ns...))
    Gc = _mv_as_columns(G)
    if size(Gc, 2) == 0
        T_out = float(promote_type(typeof(d.ν), _affine_par_eltype(f), T))
        return reshape(similar(Gc, T_out, m, 0), (m, sz_ns...))
    end
    chisq_d = Dists.Chisq(d.ν)
    @inbounds for j in axes(Gc, 2)
        w = _dist_rand(rng, T, chisq_d)
        sc = sqrt(T(d.ν) / w)
        @views Gc[:, j] .*= sc
    end
    Yc = _mvn_pushfwd_cols(f, Gc)
    return MeasureBase.convert_realtype(T, _mv_from_columns(Yc, G))
end
