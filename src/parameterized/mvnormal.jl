
# Multivariate Normal distribution

export MvNormal

@parameterized MvNormal(μ, σ)

# MvNormal(;kwargs...) = MvNormal(kwargs)

@kwstruct MvNormal(μ)

@kwstruct MvNormal(σ)
@kwstruct MvNormal(λ)

@kwstruct MvNormal(μ, σ)
@kwstruct MvNormal(μ, λ)

@kwstruct MvNormal(Σ)
@kwstruct MvNormal(Λ)
@kwstruct MvNormal(μ, Σ)
@kwstruct MvNormal(μ, Λ)

for N in setdiff(AFFINEPARS, [(:μ,)])
    @eval begin
        function as(d::MvNormal{$N})
            p = proxy(d)
            if rank(getfield(p, :f)) == only(supportdim(d))
                return as(Array, supportdim(d))
            else
                @error "Not yet implemented"
            end
        end
    end
end

MeasureBase.mspace_ndims(::Type{<:MvNormal}) = 1
MeasureBase.mspace_flatsize(d::MvNormal) = size(proxy(d))
MeasureBase.mspace_elsize(d::MvNormal) = size(proxy(d))

supportdim(d::MvNormal) = supportdim(paramsof(d))

supportdim(nt::NamedTuple{(:Σ,)}) = size(nt.Σ, 1)
supportdim(nt::NamedTuple{(:μ, :Σ)}) = size(nt.Σ, 1)
supportdim(nt::NamedTuple{(:Λ,)}) = size(nt.Λ, 1)
supportdim(nt::NamedTuple{(:μ, :Λ)}) = size(nt.Λ, 1)

@useproxy MvNormal

MeasureBase.preferred_stdmeasure(::Type{<:MvNormal}) = MeasureBase.StdNormal
@inline function MeasureBase.transport_to_std(
    ::Type{S},
    d::MvNormal,
    y,
) where {S<:MeasureBase.StdMeasure}
    MeasureBase.transport_to_std(S, proxy(d), y)
end
@inline function MeasureBase.transport_from_std(
    ::Type{S},
    d::MvNormal,
    z,
) where {S<:MeasureBase.StdMeasure}
    MeasureBase.transport_from_std(S, proxy(d), z)
end

for N in [(:Σ,), (:μ, :Σ), (:Λ,), (:μ, :Λ)]
    @eval MeasureBase.basemeasure_depth(d::MvNormal{$N}) = static(2)
end

MeasureBase.proxy(d::MvNormal) = affine(paramsof(d), Normal()^supportdim(d))

Statistics.mean(d::MvNormal) = mean(proxy(d))
Statistics.var(d::MvNormal) = var(proxy(d))
Statistics.std(d::MvNormal) = std(proxy(d))
Statistics.cov(d::MvNormal) = cov(proxy(d))

Base.rand(rng::AbstractRNG, ::Type{T}, d::MvNormal) where {T} = rand(rng, T, proxy(d))

@inline _mvn_solve(A::Number, Y) = A \ Y
@inline _mvn_solve(A::Union{AbstractMatrix,Factorization}, Y) = solve(A, Y)

@inline _mvn_pullback_cols(f::AffineTransform{(:μ,)}, Xc) = Xc .- f.μ
@inline _mvn_pullback_cols(f::AffineTransform{(:σ,)}, Xc) = _mvn_solve(f.σ, Xc)
@inline _mvn_pullback_cols(f::AffineTransform{(:μ, :σ)}, Xc) = _mvn_solve(f.σ, Xc .- f.μ)
@inline _mvn_pullback_cols(f::AffineTransform{(:λ,)}, Xc) =
    f.λ isa Number ? (f.λ .* Xc) : _lmul_mat_or_fac(f.λ, Xc)
@inline function _mvn_pullback_cols(f::AffineTransform{(:μ, :λ)}, Xc)
    Δ = Xc .- f.μ
    return f.λ isa Number ? (f.λ .* Δ) : _lmul_mat_or_fac(f.λ, Δ)
end

@inline _mvn_pushfwd_cols(f::AffineTransform{(:μ,)}, Zc) = Zc .+ f.μ
@inline _mvn_pushfwd_cols(f::AffineTransform{(:σ,)}, Zc) =
    f.σ isa Number ? (f.σ .* Zc) : _lmul_mat_or_fac(f.σ, Zc)
@inline _mvn_pushfwd_cols(f::AffineTransform{(:μ, :σ)}, Zc) =
    (f.σ isa Number ? (f.σ .* Zc) : _lmul_mat_or_fac(f.σ, Zc)) .+ f.μ
@inline _mvn_pushfwd_cols(f::AffineTransform{(:λ,)}, Zc) = _mvn_solve(f.λ, Zc)
@inline _mvn_pushfwd_cols(f::AffineTransform{(:μ, :λ)}, Zc) = _mvn_solve(f.λ, Zc) .+ f.μ

function _mvn_pullback_and_mask(f::AffineTransform, k::Int, m::Int, Xc)
    if Xc isa AbstractMatrix && size(Xc, 2) == 0
        T_out = float(promote_type(_affine_par_eltype(f), eltype(Xc)))
        return similar(Xc, T_out, k, 0), similar(Xc, Bool, 0)
    end
    ins_x = _mv_column_all(isfinite, Xc)
    Xc_safe = all(ins_x) ? Xc : ifelse.(isfinite.(Xc), Xc, zero(eltype(Xc)))
    Zc = _mvn_pullback_cols(f, Xc_safe)
    ins = ins_x .& _mv_column_all(isfinite, Zc)
    if _needs_subspace_check(f)
        if Xc isa AbstractVector
            ins = ins && _in_affine_image(f, Zc, Xc_safe)
        else
            ins = ins .& vec(_batched_in_affine_image(f, Zc, Xc_safe))
        end
    end
    return Zc, ins
end

function MeasureBase.batched_logdensity_def(d::MvNormal, X::AbstractArray)
    p = proxy(d)
    f = getfield(p, :f)
    m = only(size(p))
    k = only(supportdim(d))
    ndims(X) >= 1 && size(X, 1) == m || MeasureBase._throw_size_mismatch()
    Xc = _mv_as_columns(X)
    if Xc isa AbstractMatrix && size(Xc, 2) == 0
        T_out = float(promote_type(_affine_par_eltype(f), eltype(Xc)))
        return _mv_batch_results(similar(Xc, T_out, 0), X)
    end
    Zc = _mvn_pullback_cols(f, Xc)
    ℓ = _mv_column_sums(z -> muladd(z, z, log2π) / (-2), Zc)
    return _mv_batch_results(ℓ, X)
end

function MeasureBase.batched_logdensityof_impl(d::MvNormal, X::AbstractArray)
    p = proxy(d)
    f = getfield(p, :f)
    m = only(size(p))
    k = only(supportdim(d))
    ndims(X) >= 1 && size(X, 1) == m || MeasureBase._throw_size_mismatch()
    basemeasure(p)
    lj = Static.dynamic(logjac(f))
    Xc = _mv_as_columns(X)
    Zc, ins = _mvn_pullback_and_mask(f, k, m, Xc)
    ℓ = _mv_column_sums(z -> muladd(z, z, log2π) / (-2), Zc) .- lj
    return _mv_batch_results(_mv_masked(ℓ, ins), X)
end

function MeasureBase.batched_rand_impl(
    ctx::MeasureBase.GenContext,
    d::MvNormal,
    sz::MeasureBase.SizeLike,
)
    p = proxy(d)
    f = getfield(p, :f)
    m = only(size(p))
    k = only(supportdim(d))
    Z = MeasureBase._randn_bulk(ctx, (k, MeasureBase.size_tuple(sz)...))
    Zc = _mv_as_columns(Z)
    Yc = if Zc isa AbstractMatrix && size(Zc, 2) == 0
        T_out = float(promote_type(_affine_par_eltype(f), eltype(Zc)))
        similar(Zc, T_out, m, 0)
    else
        _mvn_pushfwd_cols(f, Zc)
    end
    Y = _mv_from_columns(Yc, Z)
    return MeasureBase.convert_realtype(MeasureBase.get_precision(ctx), Y)
end

function MeasureBase.batched_transport_to_std(
    ::Type{S},
    d::MvNormal,
    Y::AbstractArray,
) where {S<:MeasureBase.StdMeasure}
    p = proxy(d)
    f = getfield(p, :f)
    m = only(size(p))
    k = only(supportdim(d))
    ndims(Y) >= 1 && size(Y, 1) == m || MeasureBase._throw_size_mismatch()
    Yc = _mv_as_columns(Y)
    Zc, ins = _mvn_pullback_and_mask(f, k, m, Yc)
    Z = _mv_from_columns(_mv_nan_columns(Zc, ins), Y)
    return S === MeasureBase.StdNormal ? Z :
           MeasureBase.stdconvert(S, MeasureBase.StdNormal, Z)
end

function MeasureBase.batched_transport_from_std(
    ::Type{S},
    d::MvNormal,
    Z::AbstractArray,
) where {S<:MeasureBase.StdMeasure}
    p = proxy(d)
    f = getfield(p, :f)
    m = only(size(p))
    k = only(supportdim(d))
    ndims(Z) >= 1 && size(Z, 1) == k || MeasureBase._throw_std_length_mismatch()
    Z_norm = S === MeasureBase.StdNormal ? (eltype(Z) <: Integer ? float.(Z) : Z) :
             MeasureBase.stdconvert(MeasureBase.StdNormal, S, Z)
    Zc = _mv_as_columns(Z_norm)
    Yc = if Zc isa AbstractMatrix && size(Zc, 2) == 0
        T_out = float(promote_type(_affine_par_eltype(f), eltype(Zc)))
        similar(Zc, T_out, m, 0)
    else
        _mvn_pushfwd_cols(f, Zc)
    end
    return _mv_from_columns(Yc, Z_norm)
end

@inline function _chol_L(C::Cholesky)
    Cfactors = getfield(C, :factors)
    Cuplo = getfield(C, :uplo)
    LowerTriangular(Cuplo === 'L' ? Cfactors : copy(Cfactors'))
end

@inline function _chol_U(C::Cholesky)
    Cfactors = getfield(C, :factors)
    Cuplo = getfield(C, :uplo)
    UpperTriangular(Cuplo === 'U' ? Cfactors : copy(Cfactors'))
end

@inline function MeasureBase.proxy(d::MvNormal{(:Σ,),Tuple{C}}) where {C<:Cholesky}
    affine((σ = _chol_L(d.Σ),), Normal()^supportdim(d))
end
@inline function MeasureBase.proxy(d::MvNormal{(:Λ,),Tuple{C}}) where {C<:Cholesky}
    affine((λ = _chol_U(d.Λ),), Normal()^supportdim(d))
end
@inline function MeasureBase.proxy(d::MvNormal{(:μ, :Σ),Tuple{T,C}}) where {T,C<:Cholesky}
    affine((μ = d.μ, σ = _chol_L(d.Σ)), Normal()^supportdim(d))
end
@inline function MeasureBase.proxy(d::MvNormal{(:μ, :Λ),Tuple{T,C}}) where {T,C<:Cholesky}
    affine((μ = d.μ, λ = _chol_U(d.Λ)), Normal()^supportdim(d))
end
