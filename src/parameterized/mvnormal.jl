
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
@inline function MeasureBase.batched_transport_to_std(
    ::Type{S},
    d::MvNormal,
    Y::AbstractArray,
) where {S<:MeasureBase.StdMeasure}
    MeasureBase.batched_transport_to_std(S, proxy(d), Y)
end
@inline function MeasureBase.batched_transport_from_std(
    ::Type{S},
    d::MvNormal,
    Z::AbstractArray,
) where {S<:MeasureBase.StdMeasure}
    MeasureBase.batched_transport_from_std(S, proxy(d), Z)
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
