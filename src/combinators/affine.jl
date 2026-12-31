export affine, AffinePushfwd

"""
    AffinePushfwd(f::AffineTransform, parent::AbstractMeasure)
    AffinePushfwd(par::NamedTuple, parent::AbstractMeasure)

The measure of `f(z)`, where `z` is a draw from `parent` and `f` is an [`AffineTransform`](@ref). `par` has the
parameters of `f`. Usually, you'd write [`affine`](@ref)`(par, parent)` instead.

```jldoctest
julia> d = affine((μ = 1.0, σ = 2.0), Exponential());

julia> densityof(d, 4.0) ≈ densityof(Exponential(), 1.5) / 2
true
```

If the scale is a matrix with more rows than columns, the measure is on a line or a plane, see
[`SubspaceLebesgue`](@ref).
"""
struct AffinePushfwd{N,M,T} <: MeasureBase.AbstractPushforward
    f::AffineTransform{N,T}
    parent::M
end

function MeasureBase.Adapt.adapt_structure(to, d::AffinePushfwd)
    AffinePushfwd(
        MeasureBase.Adapt.adapt(to, getfield(d, :f)),
        MeasureBase.Adapt.adapt(to, parent(d)),
    )
end

MeasureBase.gettransform(d::AffinePushfwd) = getfield(d, :f)

const _ScalarPars = Union{Tuple{Number},Tuple{Number,Number}}
const _ScalarAffine{N,M,T<:_ScalarPars} = AffinePushfwd{N,M,T}

@inline function MeasureBase.getdof(d::AffinePushfwd)
    _is_obviously_noninjective(getfield(d, :f)) && return MeasureBase.NoDOF{typeof(d)}()
    return MeasureBase.getdof(parent(d))
end

@inline function MeasureBase.fast_dof(d::AffinePushfwd)
    _is_obviously_noninjective(getfield(d, :f)) && return MeasureBase.NoDOF{typeof(d)}()
    return MeasureBase.fast_dof(parent(d))
end

function Base.:(==)(a::AffinePushfwd, b::AffinePushfwd)
    getfield(a, :f) == getfield(b, :f) && getfield(a, :parent) == getfield(b, :parent)
end
function Base.isequal(a::AffinePushfwd, b::AffinePushfwd)
    isequal(getfield(a, :f), getfield(b, :f)) &&
        isequal(getfield(a, :parent), getfield(b, :parent))
end

function Pretty.tile(d::AffinePushfwd)
    pars = Pretty.literal(sprint(show, paramsof(d.f); context = :compact => true))

    Pretty.list_layout([pars, Pretty.tile(d.parent)]; prefix = :AffinePushfwd)
end

@inline function MeasureBase.preferred_stdmeasure(::Type{<:AffinePushfwd{N,M}}) where {N,M}
    MeasureBase.preferred_stdmeasure(M)
end
@inline function MeasureBase.transport_to_std(
    ::Type{S},
    d::AffinePushfwd,
    y,
) where {S<:MeasureBase.StdMeasure}
    f = getfield(d, :f)
    z = MeasureBase.transport_to_std(S, parent(d), _affine_pullback(f, y))
    if y isa AbstractArray && !insupportof(d, y)
        return map(_ -> convert(float(eltype(z)), NaN), z)
    end
    return z
end
@inline function MeasureBase.transport_from_std(
    ::Type{S},
    d::AffinePushfwd,
    z,
) where {S<:MeasureBase.StdMeasure}
    getfield(d, :f)(MeasureBase.transport_from_std(S, parent(d), z))
end

function MeasureBase.batched_transport_to_std(
    ::Type{S},
    d::AffinePushfwd,
    Y,
) where {S<:MeasureBase.StdMeasure}
    f = getfield(d, :f)
    Z = _affine_pullback(f, Y)
    U = MeasureBase.batched_transport_to_std(S, parent(d), Z)
    if Y isa AbstractArray && _needs_subspace_check(f)
        if Y isa AbstractVector
            _in_affine_image(f, Z, Y) ||
                return map(_ -> convert(float(eltype(U)), NaN), U)
        else
            ins = reshape(_batched_in_affine_image(f, Z, Y), (1, Base.tail(size(Y))...))
            T_nan = float(eltype(U))
            return ifelse.(ins, T_nan.(U), T_nan(NaN))
        end
    end
    return U
end

function MeasureBase.batched_transport_from_std(
    ::Type{S},
    d::AffinePushfwd,
    U::AbstractArray,
) where {S<:MeasureBase.StdMeasure}
    Z = MeasureBase.batched_transport_from_std(S, parent(d), U)
    return getfield(d, :f)(Z)
end

@inline MeasureBase.mspace_ndims(::Type{<:_ScalarAffine{N,M}}) where {N,M} = MeasureBase.mspace_ndims(M)
@inline MeasureBase.stream_ndims(::Type{<:_ScalarAffine{N,M}}) where {N,M} = MeasureBase.stream_ndims(M)
@inline MeasureBase.fixed_stream_size(::Type{<:_ScalarAffine{N,M}}) where {N,M} = MeasureBase.fixed_stream_size(M)
@inline MeasureBase.mspace_flatsize(::Type{<:_ScalarAffine{N,M}}) where {N,M} = MeasureBase.mspace_flatsize(M)
@inline MeasureBase.mspace_flatsize(d::_ScalarAffine) = MeasureBase.mspace_flatsize(parent(d))
@inline MeasureBase.mspace_elsize(d::_ScalarAffine) = MeasureBase.mspace_elsize(parent(d))

@inline MeasureBase.mspace_ndims(::Type{<:AffinePushfwd{(:μ,),M,<:Tuple{AbstractArray{<:Any,K}}}}) where {M,K} = K
@inline MeasureBase.mspace_ndims(::Type{<:AffinePushfwd{N,M,<:Tuple{AbstractArray{<:Any,K},Number}}}) where {N,M,K} = K
@inline MeasureBase.mspace_ndims(::Type{<:AffinePushfwd{N,M,<:Tuple{Any,_MatrixOrFactorization}}}) where {N,M} = 1
@inline MeasureBase.mspace_ndims(::Type{<:AffinePushfwd{(:σ,),M,<:Tuple{_MatrixOrFactorization}}}) where {M} = 1
@inline MeasureBase.mspace_ndims(::Type{<:AffinePushfwd{(:λ,),M,<:Tuple{_MatrixOrFactorization}}}) where {M} = 1
@inline MeasureBase.mspace_flatsize(d::AffinePushfwd) = _affine_outsize(getfield(d, :f))
@inline MeasureBase.mspace_elsize(d::AffinePushfwd) = _affine_outsize(getfield(d, :f))

Base.size(d::AffinePushfwd) = MeasureBase.mspace_elsize(d)

@inline function MeasureBase.testvalue(::Type{T}, d::AffinePushfwd) where {T}
    f = getfield(d, :f)
    z = testvalue(T, parent(d))
    return _convert_realtype(T, f(z))
end

AffinePushfwd(nt::NamedTuple, μ::AbstractMeasure) = affine(nt, μ)

AffinePushfwd(nt::NamedTuple) = affine(nt)

Base.parent(d::AffinePushfwd) = getfield(d, :parent)

function MeasureBase.paramsof(μ::AffinePushfwd)
    nt1 = getfield(getfield(μ, :f), :par)
    nt2 = paramsof(parent(μ))
    return merge(nt1, nt2)
end

function MeasureBase.paramnames(::Type{A}) where {N,M,A<:AffinePushfwd{N,M}}
    tuple(union(N, paramnames(M))...)
end

Base.propertynames(d::AffinePushfwd{N}) where {N} = N ∪ (:parent, :f)

@inline function Base.getproperty(d::AffinePushfwd, s::Symbol)
    if s === :parent
        return getfield(d, :parent)
    elseif s === :f
        return getfield(d, :f)
    else
        return getproperty(getfield(d, :f), s)
    end
end

MeasureBase.massof(d::AffinePushfwd) = massof(parent(d))

"""
    affine(par::NamedTuple, μ::AbstractMeasure)
    affine(f::AffineTransform, μ::AbstractMeasure)
    affine(f)

The measure of `σ * z + μ`, where `z` is a draw from a measure. The parameters are a named tuple with `μ`, and either
`σ` or its inverse `λ`, or an [`AffineTransform`](@ref). The last form returns a function, for `ν |> affine(f)`.

```jldoctest
julia> d = affine((μ = 1.0, σ = 2.0), Gamma(3.0));

julia> smf(d, 7.0) ≈ smf(Gamma(3.0), 3.0)
true
```

The result is usually an [`AffinePushfwd`](@ref).
"""
affine(f::AffineTransform, μ::AbstractMeasure) = AffinePushfwd(f, μ)

affine(nt::NamedTuple, μ::AbstractMeasure) = affine(AffineTransform(nt), μ)

affine(f) = Base.Fix1(affine, f)

function affine(f::AffineTransform, parent::WeightedMeasure)
    WeightedMeasure(parent.logweight, affine(f, parent.base))
end

using MeasureBase: RealValues

function affine(
    f::AffineTransform{(:μ, :σ),T},
    parent::Lebesgue{RealValues},
) where {T<:Tuple{Number,Number}}
    affine(AffineTransform((σ = f.σ,)), parent)
end

function affine(
    f::AffineTransform{(:μ, :λ),T},
    parent::Lebesgue{RealValues},
) where {T<:Tuple{Number,Number}}
    affine(AffineTransform((λ = f.λ,)), parent)
end

function affine(
    f::AffineTransform{N,T},
    μ::LebesgueBase,
) where {N,T<:Union{Tuple{Number},Tuple{Number,Number}}}
    weightedmeasure(-logjac(f), μ)
end

function affine(
    f::AffineTransform{N,T},
    μ::MeasureBase.PowerMeasure{L},
) where {
    N,
    L<:Union{LebesgueBase,Lebesgue{RealValues}},
    T,
}
    _affine_power_lebesgue_base(f, μ)
end

function Random.rand!(rng::Random.AbstractRNG, d::AffinePushfwd, x::AbstractArray{T}) where {T}
    f = getfield(d, :f)
    z = rand(MeasureBase.GenContext{T <: AbstractFloat ? T : Float64}(rng), parent(d))
    sz = size(f) === () ? size(z) : _affine_outsize(f)
    size(x) == sz || throw(DimensionMismatch("expected an array of size $sz, got $(size(x))"))
    _scale!(x, f, z)
    f isa _WithShift && (x .+= f.μ)
    return x
end
Random.rand!(d::AffinePushfwd, x::AbstractArray) = rand!(Random.default_rng(), d, x)

_scale!(x, ::AffineTransform{(:μ,)}, z) = copyto!(x, z)
_scale!(x, f::_WithScale, z) = _mul!(x, f.σ, z)
_scale!(x, f::_WithInverseScale, z) = _div!(x, f.λ, z)
_mul!(x, a::Number, z) = x .= a .* z
_mul!(x, A::AbstractMatrix, z) = mul!(x, A, z)
_mul!(x, A::Factorization, z) = mul!(x, Matrix(A), z)
_div!(x, a::Number, z) = x .= a .\ z
_div!(x, A::AbstractMatrix, z) = ldiv!(x, factorize(A), z)
_div!(x, A::Factorization, z) = ldiv!(x, A, z)

@inline _has_atomic_root(m) =
    MeasureBase._atomic_draw(m) ||
    (MeasureBase._has_basemeasure(typeof(m)) &&
     MeasureBase._root_kind(_root(m)) isa MeasureBase._AtomicRoot)

@inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, d::AffinePushfwd)
    T = MeasureBase.get_precision(ctx)
    z = MeasureBase.rand_impl(ctx, parent(d))
    y = getfield(d, :f)(z)
    _has_atomic_root(parent(d)) || return _convert_realtype(T, y)
    # An atom of the parent is rounded to `T`, and only the image in `T` still shows that it's one
    return z isa T ? _convert_realtype(T, y) : y
end

function MeasureBase.batched_rand_impl(
    ctx::MeasureBase.GenContext,
    d::AffinePushfwd,
    sz::MeasureBase.SizeLike,
)
    Z = MeasureBase.batched_rand_impl(ctx, parent(d), sz)
    Y = getfield(d, :f)(Z)
    return _has_atomic_root(parent(d)) ? Y : _convert_realtype(MeasureBase.get_precision(ctx), Y)
end

MeasureBase._symmetric_about_zero(d::_ScalarAffine) = MeasureBase._symmetric_about_zero(parent(d))
MeasureBase._symmetric_about_zero(d::Union{_ScalarAffine{(:μ,)},_ScalarAffine{(:μ, :σ)},_ScalarAffine{(:μ, :λ)}}) =
    iszero(d.μ) ? MeasureBase._symmetric_about_zero(parent(d)) : False()

@inline function Statistics.mean(d::AffinePushfwd)
    f = getfield(d, :f)
    f(mean(parent(d)))
end

# With a scalar for the linear map, the coordinates are scaled one by one
const _Coordinatewise = Union{
    AffinePushfwd{(:μ,)},
    AffinePushfwd{N,M,<:Union{_ScalarPars,Tuple{AbstractArray,Number}}} where {N,M},
}
Statistics.std(d::_Coordinatewise) = abs.(_scale(getfield(d, :f), std(parent(d))))
Statistics.var(d::_Coordinatewise) = _scale(getfield(d, :f), _scale(getfield(d, :f), var(parent(d))))
Statistics.std(d::AffinePushfwd) = sqrt.(var(d))
Statistics.var(d::AffinePushfwd) = diag(cov(d))
Statistics.cov(d::_Coordinatewise) = _scale(getfield(d, :f), _scale(getfield(d, :f), cov(parent(d))))
function Statistics.cov(d::AffinePushfwd)
    f = getfield(d, :f)
    # `A * C * A'` for the linear map `A`, because `C` is symmetric
    return _scale(f, _scale(f, Matrix(cov(parent(d))))')
end
