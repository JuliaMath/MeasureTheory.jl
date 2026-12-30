# CompoundNormal (exchangeable / random-effects equicorrelated multivariate normal)
#
# Marginal distribution of `θ ~ Normal(μ, τ); y ~ Normal(θ, σ)^n` integrating out `θ`:
#     Y ~ N(μ 1_n, σ² I_n + τ² 1_n 1_nᵀ),
# evaluated, sampled, and transported in O(n) time and O(1) auxiliary memory.

export CompoundNormal

using FillArrays

@parameterized CompoundNormal(μ, τ, σ, n)

@doc """
    CompoundNormal(μ, τ, σ, n)
    CompoundNormal(; τ, σ, n, μ = 0)

Exchangeable (equicorrelated / random-effects) `n`-dimensional multivariate
normal distribution obtained by marginalizing `θ ~ Normal(μ, τ)` out of
`y ~ Normal(θ, σ)^n`, i.e., `Y ~ N(μ 1_n, σ² I_n + τ² 1_n 1_nᵀ)`.

Evaluates log-densities, samples, convolves, and transports to/from
`StdNormal^n` in `O(n)` time and `O(1)` auxiliary memory via an orthogonal
within/between sum-of-squares decomposition.
""" CompoundNormal

@kwstruct CompoundNormal(μ, τ, σ, n)
@kwstruct CompoundNormal(τ, σ, n)

@inline _cn_μ(d::CompoundNormal{(:μ, :τ, :σ, :n)}) = d.μ
@inline _cn_μ(d::CompoundNormal{(:τ, :σ, :n)}) =
    zero(float(promote_type(typeof(d.τ), typeof(d.σ))))

@inline _cn_safe_n(d::CompoundNormal) = _isnonneg_int(d.n) ? Int(d.n) : 0
@inline _cn_params_ok(d::CompoundNormal) =
    _isnonneg_int(d.n) && _ispos_real(d.τ) && _ispos_real(d.σ) && _isfinite_real(_cn_μ(d))

MeasureBase.mspace_ndims(::Type{<:CompoundNormal}) = 1
MeasureBase.mspace_flatsize(d::CompoundNormal) = (_cn_safe_n(d),)
MeasureBase.mspace_elsize(d::CompoundNormal) = (_cn_safe_n(d),)
MeasureBase.getdof(d::CompoundNormal) = _cn_safe_n(d)
MeasureBase.fast_dof(d::CompoundNormal) = _cn_safe_n(d)
MeasureBase.massof(::CompoundNormal) = static(1.0)

@inline function _cn_lognorm(d::CompoundNormal)
    n = _cn_safe_n(d)
    σ = float(d.σ)
    τ = float(d.τ)
    T = float(promote_type(typeof(_cn_μ(d)), typeof(σ), typeof(τ)))
    n == 0 && return zero(T)
    σ_safe = _pos(σ)
    τ_safe = _pos(τ)
    λ_mean = hypot(σ_safe, sqrt(convert(T, n)) * τ_safe)
    logdet_within = n == 1 ? zero(T) : (n - 1) * (2 * log(σ_safe))
    logdet_Σ = logdet_within + 2 * log(λ_mean)
    return convert(T, -0.5) * (n * convert(T, log2π) + logdet_Σ)
end

@inline function MeasureBase.basemeasure(d::CompoundNormal)
    return weightedmeasure(_cn_lognorm(d), LebesgueBase()^_cn_safe_n(d))
end

@inline function MeasureBase.insupportof(d::CompoundNormal, y)
    y isa AbstractVector || return false
    _cn_params_ok(d) || return false
    length(y) == Int(d.n) || return false
    return all(_isfinite_real, y)
end

# Orthogonal sum-of-squares quadratic form `(y - μ1)ᵀ Σ⁻¹ (y - μ1)` avoiding
# catastrophic cancellation when `τ ≫ σ` and underflow `0/0` when `σ` is tiny:
#   quad = ∑(((y_i - μ) - δ̄) / σ)² + n (δ̄ / sqrt(σ² + n τ²))²
@inline function MeasureBase.logdensity_def(d::CompoundNormal, y::AbstractVector)
    n = _cn_safe_n(d)
    μ = _finite(_cn_μ(d))
    σ = float(d.σ)
    τ = float(d.τ)
    T = float(promote_type(typeof(μ), typeof(σ), typeof(τ), eltype(y)))
    n == 0 && return zero(T)
    s1 = zero(T)
    @inbounds for i in eachindex(y)
        s1 += _finite(y[i]) - μ
    end
    δbar = s1 / n
    σ_safe = _pos(σ)
    τ_safe = _pos(τ)
    ssq_within_scaled = zero(T)
    @inbounds for i in eachindex(y)
        r = (_finite(y[i]) - μ) - δbar
        ssq_within_scaled += abs2(r / σ_safe)
    end
    λ_mean = hypot(σ_safe, sqrt(convert(T, n)) * τ_safe)
    quad = ssq_within_scaled + n * abs2(δbar / λ_mean)
    return convert(T, -0.5) * quad
end

MeasureBase.logdensity_def(::CompoundNormal, x) = _neg_inf(x)

function MeasureBase.batched_logdensity_def(d::CompoundNormal, X::AbstractArray)
    n = _cn_safe_n(d)
    ndims(X) >= 1 && size(X, 1) == n || MeasureBase._throw_size_mismatch()
    μ = _finite(_cn_μ(d))
    σ = float(d.σ)
    τ = float(d.τ)
    T = float(promote_type(typeof(μ), typeof(σ), typeof(τ), eltype(X)))
    Xc = _mv_as_columns(X)
    if n == 0
        if Xc isa AbstractVector
            return zero(T)
        end
        z = similar(Xc, T, size(Xc, 2))
        fill!(z, zero(T))
        return _mv_batch_results(z, X)
    end
    if Xc isa AbstractMatrix && size(Xc, 2) == 0
        return _mv_batch_results(similar(Xc, T, 0), X)
    end
    Xc_safe = all(isfinite, Xc) ? Xc : ifelse.(isfinite.(Xc), Xc, zero(eltype(Xc)))
    μT = convert(T, μ)
    Δ = Xc_safe .- μT
    δbar = _mv_column_sums(identity, Δ) ./ n
    resid = Δ .- _mv_as_row(δbar)
    σ_safe = convert(T, _pos(σ))
    τ_safe = convert(T, _pos(τ))
    ssq_within_scaled = _mv_column_sums(r -> abs2(r / σ_safe), resid)
    λ_mean = hypot(σ_safe, sqrt(convert(T, n)) * τ_safe)
    quad = ssq_within_scaled .+ n .* abs2.(δbar ./ λ_mean)
    return _mv_batch_results(convert(T, -0.5) .* quad, X)
end

function MeasureBase.batched_logdensityof_impl(d::CompoundNormal, X::AbstractArray)
    n = _cn_safe_n(d)
    ndims(X) >= 1 && size(X, 1) == n || MeasureBase._throw_size_mismatch()
    params_ok = _cn_params_ok(d)
    Xc = _mv_as_columns(X)
    ins = params_ok .& _mv_column_all(_isfinite_real, Xc)
    ℓ_def = MeasureBase.batched_logdensity_def(d, X)
    ℓ = params_ok ? (ℓ_def .+ _cn_lognorm(d)) : ℓ_def
    return _mv_masked(ℓ, _mv_batch_results(ins, X))
end

function _cn_draw!(out::AbstractVector{T}, rng::AbstractRNG, μ, τ, σ) where {T<:AbstractFloat}
    n = length(out)
    n == 0 && return out
    if rng isa ConstantRNG
        return fill!(out, convert(T, μ))
    end
    θ = convert(T, μ) + convert(T, τ) * randn(rng, T)
    s = convert(T, σ)
    @inbounds for i in eachindex(out)
        out[i] = θ + s * randn(rng, T)
    end
    return out
end

function Base.rand(rng::AbstractRNG, ::Type{T}, d::CompoundNormal) where {T}
    _cn_params_ok(d) ||
        throw(DomainError((_cn_μ(d), d.τ, d.σ, d.n), "CompoundNormal requires finite μ, τ > 0, σ > 0, and integer n >= 0"))
    FT = T <: AbstractFloat ? T : Float64
    out = Vector{FT}(undef, Int(d.n))
    return _cn_draw!(out, rng, _cn_μ(d), d.τ, d.σ)
end

function MeasureBase.batched_rand_impl(
    ctx::MeasureBase.GenContext,
    d::CompoundNormal,
    sz::MeasureBase.SizeLike,
)
    _cn_params_ok(d) ||
        throw(DomainError((_cn_μ(d), d.τ, d.σ, d.n), "CompoundNormal requires finite μ, τ > 0, σ > 0, and integer n >= 0"))
    T = MeasureBase.get_precision(ctx)
    n = Int(d.n)
    if !MeasureBase._on_host(ctx)
        Z = MeasureBase._randn_bulk(ctx, (n, MeasureBase.size_tuple(sz)...))
        Yc = _cn_from_std_cols(d, _mv_as_columns(Z))
        return MeasureBase.convert_realtype(T, _mv_from_columns(Yc, Z))
    end
    rng = MeasureBase.get_rng(ctx)
    sz_ns = MeasureBase.asnonstatic(sz)
    sz_ns === () && return _cn_draw!(Vector{T}(undef, n), rng, _cn_μ(d), d.τ, d.σ)
    out = Array{T}(undef, n, sz_ns...)
    oc = reshape(out, n, :)
    @inbounds for j in axes(oc, 2)
        _cn_draw!(@view(oc[:, j]), rng, _cn_μ(d), d.τ, d.σ)
    end
    return out
end

function MeasureBase.testvalue(::Type{T}, d::CompoundNormal) where {T}
    FT = T <: AbstractFloat ? T : Float64
    return fill(convert(FT, _cn_μ(d)), _cn_safe_n(d))
end

Statistics.mean(d::CompoundNormal) = Fill(float(_cn_μ(d)), Int(d.n))
Statistics.var(d::CompoundNormal) = Fill(float(d.σ^2 + d.τ^2), Int(d.n))
Statistics.std(d::CompoundNormal) = Fill(hypot(d.σ, d.τ), Int(d.n))
function Statistics.cov(d::CompoundNormal)
    n = Int(d.n)
    d_diag = float(d.σ^2 + d.τ^2)
    d_off = float(d.τ^2)
    T = promote_type(typeof(d_diag), typeof(d_off))
    M = fill(convert(T, d_off), n, n)
    @inbounds for i in 1:n
        M[i, i] = convert(T, d_diag)
    end
    return M
end

function convolve(d1::CompoundNormal, d2::CompoundNormal)
    Int(d1.n) == Int(d2.n) ||
        throw(DimensionMismatch("Cannot convolve CompoundNormals of lengths $(d1.n) and $(d2.n)"))
    return CompoundNormal(
        _cn_μ(d1) + _cn_μ(d2),
        hypot(d1.τ, d2.τ),
        hypot(d1.σ, d2.σ),
        Int(d1.n),
    )
end

# Exact O(n) symmetric square-root transport to/from `StdNormal^n`:
#   Σ^(1/2)  = σ I + ((sqrt(σ² + n τ²) - σ) / n) 1 1ᵀ
#   Σ^(-1/2) = (1/σ) I + ((1/sqrt(σ² + n τ²) - 1/σ) / n) 1 1ᵀ
MeasureBase.preferred_stdmeasure(::Type{<:CompoundNormal}) = MeasureBase.StdNormal

function _cn_to_std_cols(d::CompoundNormal, Xc)
    n = _cn_safe_n(d)
    μ = _cn_μ(d)
    σ = float(d.σ)
    τ = float(d.τ)
    T = float(promote_type(typeof(μ), typeof(σ), typeof(τ), eltype(Xc)))
    n == 0 && return similar(Xc, T)
    if Xc isa AbstractMatrix && size(Xc, 2) == 0
        return similar(Xc, T, n, 0)
    end
    params_ok = _cn_params_ok(d)
    ins = params_ok .& _mv_column_all(_isfinite_real, Xc)
    Xc_safe = all(ins) ? Xc : ifelse.(isfinite.(Xc), Xc, zero(eltype(Xc)))
    μT = convert(T, _finite(μ))
    Δ = Xc_safe .- μT
    δbar = _mv_column_sums(identity, Δ) ./ n
    σ_safe = convert(T, _pos(σ))
    τ_safe = convert(T, _pos(τ))
    λ_mean = hypot(σ_safe, sqrt(convert(T, n)) * τ_safe)
    Zc = (Δ .- _mv_as_row(δbar)) ./ σ_safe .+ _mv_as_row(δbar ./ λ_mean)
    return _mv_nan_columns(Zc, ins)
end

function _cn_from_std_cols(d::CompoundNormal, Zc)
    n = _cn_safe_n(d)
    μ = _cn_μ(d)
    σ = float(d.σ)
    τ = float(d.τ)
    T = float(promote_type(typeof(μ), typeof(σ), typeof(τ), eltype(Zc)))
    n == 0 && return similar(Zc, T)
    if Zc isa AbstractMatrix && size(Zc, 2) == 0
        return similar(Zc, T, n, 0)
    end
    params_ok = _cn_params_ok(d)
    ins = params_ok .& _mv_column_all(_isfinite_real, Zc)
    Zc_safe = all(ins) ? Zc : ifelse.(isfinite.(Zc), Zc, zero(eltype(Zc)))
    zbar = _mv_column_sums(identity, Zc_safe) ./ n
    σ_safe = convert(T, _pos(σ))
    τ_safe = convert(T, _pos(τ))
    λ_mean = hypot(σ_safe, sqrt(convert(T, n)) * τ_safe)
    μT = convert(T, _finite(μ))
    Yc = μT .+ σ_safe .* Zc_safe .+ (λ_mean - σ_safe) .* _mv_as_row(zbar)
    return _mv_nan_columns(Yc, ins)
end

@inline function MeasureBase.transport_to_std(
    ::Type{MeasureBase.StdNormal},
    d::CompoundNormal,
    y::AbstractVector,
)
    length(y) == _cn_safe_n(d) || MeasureBase._throw_size_mismatch()
    return _cn_to_std_cols(d, y)
end

@inline function MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdNormal},
    d::CompoundNormal,
    z::AbstractVector,
)
    length(z) == _cn_safe_n(d) || MeasureBase._throw_std_length_mismatch()
    return _cn_from_std_cols(d, z)
end

@inline function MeasureBase.batched_transport_to_std(
    ::Type{S},
    d::CompoundNormal,
    X::AbstractArray,
) where {S<:MeasureBase.StdMeasure}
    ndims(X) >= 1 && size(X, 1) == _cn_safe_n(d) || MeasureBase._throw_size_mismatch()
    Zc = _cn_to_std_cols(d, _mv_as_columns(X))
    Z = _mv_from_columns(Zc, X)
    return S === MeasureBase.StdNormal ? Z : MeasureBase.stdconvert(S, MeasureBase.StdNormal, Z)
end

@inline function MeasureBase.batched_transport_from_std(
    ::Type{S},
    d::CompoundNormal,
    Z::AbstractArray,
) where {S<:MeasureBase.StdMeasure}
    ndims(Z) >= 1 && size(Z, 1) == _cn_safe_n(d) || MeasureBase._throw_std_length_mismatch()
    Zn = S === MeasureBase.StdNormal ? Z : MeasureBase.stdconvert(MeasureBase.StdNormal, S, Z)
    Yc = _cn_from_std_cols(d, _mv_as_columns(Zn))
    return _mv_from_columns(Yc, Z)
end
