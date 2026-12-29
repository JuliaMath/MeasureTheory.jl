
export For
using Random
import Base

struct For{T,F,I} <: AbstractProductMeasure
    f::F
    inds::I

    @inline function For{T}(f::F, inds::I) where {T,F,I<:Tuple}
        new{T,Core.Typeof(f),I}(f, inds)
    end

    @inline For{T,F,I}(f::F, inds::I) where {T,F,I} = new{T,F,I}(f, inds)
end

@generated function For(f::F, inds::I) where {F,I<:Tuple}
    eltypes = Tuple{eltype.(I.types)...}
    quote
        $(Expr(:meta, :inline))
        T = Core.Compiler.return_type(f, $eltypes)
        For{T,F,I}(f, inds)
    end
end

as(d::For) = as(Array, as(first(marginals(d))), size(first(d.inds))...)

# For(f, gen::Base.Generator) = ProductMeasure(Base.Generator(f ∘ gen.f, gen.iter))

# @inline function tailcall_iter(f, iter)
#     iter_result::Tuple = iterate(iter)
#     (val, state) = iter_result
#     tailcall_iter(f, iter, (val, state))
# end

# @inline function tailcall_iter(f, iter, ::Nothing)
#     return unit(f)
# end

# unit(+) = false

# @inline function tailcall_iter(f, iter, (val, state))
#     tailcall_iter(f, iter, (val, state), unit(f))
# end

# @inline function tailcall_iter(f, iter, (val, state), acc)
#     tailcall_iter(f, iter, iterate(iter, state), f(val, acc))
# end

# @inline function tailcall_iter(f, iter, ::Nothing, acc)
#     return acc
# end

# @inline function logdensity_def(d::For{T,F,I}, x::AbstractVector{X}; exec=SequentialEx(simd = true)) where {X,T,F,I<:Tuple{<:AbstractVector}}
#     f(j) = @inbounds logdensity_def(d.f(j), x[j])
#     f(j, ℓ) = ℓ + @inbounds logdensity_def(d.f(j), x[j])

#     tailcall_iter(f, eachindex(x))
# end

@inline function _check_for_length(ind, x)
    length(ind) == length(x) ||
        throw(ArgumentError("Variate doesn't match the structure of the marginals of a product measure"))
    return nothing
end

@inline function MeasureBase.logdensity_def(
    d::For{T,F,I},
    x::AbstractVector{X};
) where {X,T,F,I<:Tuple{<:AbstractVector}}
    ind = only(d.inds)
    _check_for_length(ind, x)
    isempty(ind) && return zero(float(X))
    sum(eachindex(ind, x)) do j
        i = @inbounds ind[j]
        @inbounds logdensity_def(d.f(i), x[j])
    end
end

@inline function MeasureBase.logdensity_def(
    d::For{T,F,I},
    x::AbstractVector{X};
) where {X,T,F,I<:Tuple{<:AbstractUnitRange}}
    ind = only(d.inds)
    _check_for_length(ind, x)
    isempty(ind) && return zero(float(X))
    Δj = firstindex(x) - first(ind)
    sum(ind) do j
        @inbounds logdensity_def(d.f(j), x[j+Δj])
    end
end

function MeasureBase.logdensity_def(d::For, x::AbstractVector)
    _check_for_length(first(d.inds), x)
    isempty(x) && return zero(float(eltype(x)))
    get_i(j) = map(Base.Fix2(getindex, j), d.inds)
    sum(eachindex(x)) do j
        i = get_i(j)
        @inbounds logdensity_def(d.f(i...), x[j])
    end
end

function MeasureBase.marginals(d::For{T,F,Tuple{I}}) where {T,F,I}
    f = d.f
    data = first(d.inds)
    MappedArrays.ReadonlyMappedArray{T,ndims(data),typeof(data),typeof(f)}(f, data)
end

function MeasureBase.marginals(d::For{T,F,I}) where {T,F,I}
    f = d.f
    data = d.inds
    MappedArrays.ReadonlyMultiMappedArray{T,ndims(first(data)),typeof(data),typeof(f)}(
        f,
        data,
    )
end

function MeasureBase.marginals(d::For{T,F,I}) where {N,T,F,I<:NTuple{N,<:Base.Generator}}
    Iterators.map(d.f, d.inds...)
end

@inline function MeasureBase.mspace_elsize(
    d::For{T,F,I},
) where {T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}}
    size(first(d.inds))
end

@inline function MeasureBase.mspace_flatsize(
    d::For{T,F,I},
) where {T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}}
    msz = MeasureBase.mspace_flatsize(T)
    msz isa Tuple && return (msz..., size(first(d.inds))...)
    return MeasureBase.mspace_flatsize(MeasureBase.ProductMeasure(marginals(d)))
end

@inline function MeasureBase.mspace_ndims(
    ::Type{<:For{T,F,I}},
) where {T,F,N,I<:Tuple{AbstractArray{<:Any,N},Vararg{AbstractArray}}}
    nd = MeasureBase.mspace_ndims(T)
    nd isa Integer ? nd + N : MeasureBase.NoMSpaceElementSize{For{T,F,I}}()
end

@inline function MeasureBase.stream_ndims(
    ::Type{<:For{T,F,I}},
) where {T,F,N,I<:Tuple{AbstractArray{<:Any,N},Vararg{AbstractArray}}}
    nd = MeasureBase.stream_ndims(T)
    nd isa Integer ? nd + N : MeasureBase.NoMSpaceElementSize{For{T,F,I}}()
end

@inline function MeasureBase.logdensityof_impl(
    d::For{T,F,I},
    x::AbstractArray,
) where {T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}}
    MeasureBase.logdensityof_impl(MeasureBase.ProductMeasure(marginals(d)), x)
end

function MeasureBase.logdensityof_impl(
    d::For{T,F,I},
    x::AbstractVector,
) where {N,T,F,I<:NTuple{N,<:Base.Generator}}
    mar = marginals(d)
    if isempty(mar)
        isempty(x) || throw(
            ArgumentError(
                "Variate doesn't match the structure of the marginals of a product measure",
            ),
        )
        ET = eltype(x)
        return ET <: Number ? zero(float(ET)) : 0.0
    end
    return invoke(
        MeasureBase.logdensityof_impl,
        Tuple{MeasureBase.AbstractProductMeasure,Any},
        d,
        x,
    )
end

@inline function MeasureBase.batched_logdensityof_impl(
    d::For{T,F,I},
    X::AbstractArray,
) where {T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}}
    MeasureBase.batched_logdensityof_impl(MeasureBase.ProductMeasure(marginals(d)), X)
end

@inline function MeasureBase.fixed_stream_size(
    ::Type{<:For{T,F,I}},
) where {T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}}
    MeasureBase._fixed_array_product_stream(
        MeasureBase.fixed_stream_size(T),
        MeasureBase.mspace_flatsize(T),
    )
end

@inline function MeasureBase.preferred_stdmeasure(
    ::Type{<:For{T,F,I}},
) where {T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}}
    isconcretetype(T) ? MeasureBase.preferred_stdmeasure(T) :
    MeasureBase.NoStdTransport{For{T,F,I}}
end

@inline function MeasureBase.transport_to_std(
    ::Type{S},
    d::For{T,F,I},
    x::AbstractArray,
) where {S<:MeasureBase.StdMeasure,T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}}
    MeasureBase.transport_to_std(S, MeasureBase.ProductMeasure(marginals(d)), x)
end

@inline function MeasureBase.transport_from_std(
    ::Type{S},
    d::For{T,F,I},
    z::AbstractVector,
) where {S<:MeasureBase.StdMeasure,T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}}
    MeasureBase.transport_from_std(S, MeasureBase.ProductMeasure(marginals(d)), z)
end

@inline function MeasureBase.batched_transport_to_std(
    ::Type{S},
    d::For{T,F,I},
    X::AbstractArray,
) where {S<:MeasureBase.StdMeasure,T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}}
    MeasureBase.batched_transport_to_std(S, MeasureBase.ProductMeasure(marginals(d)), X)
end

@inline function MeasureBase.batched_transport_from_std(
    ::Type{S},
    d::For{T,F,I},
    Z::AbstractArray,
) where {S<:MeasureBase.StdMeasure,T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}}
    MeasureBase.batched_transport_from_std(S, MeasureBase.ProductMeasure(marginals(d)), Z)
end

@inline function MeasureBase.batched_transport_from_std_with_rest(
    ::Type{S},
    d::For{T,F,I},
    Z::AbstractArray,
    sz::MeasureBase.SizeLike,
) where {S<:MeasureBase.StdMeasure,T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}}
    MeasureBase.batched_transport_from_std_with_rest(
        S,
        MeasureBase.ProductMeasure(marginals(d)),
        Z,
        sz,
    )
end

@inline function _for_type_depth(::Type{T}) where {T}
    B = Core.Compiler.return_type(basemeasure, Tuple{T})
    (B === T || B === Union{} || !isconcretetype(B)) && return static(0)
    static(1) + _for_type_depth(B)
end

_is_gen_inds(::Type{<:NTuple{N,Base.Generator}}) where {N} = True()
_is_gen_inds(::Type) = False()

@inline function MeasureBase.basemeasure_depth(d::For{T}) where {T}
    B = Core.Compiler.return_type(basemeasure, Tuple{T})
    isconcretetype(B) && return _for_type_depth(T)
    any(isempty, d.inds) && return _for_type_depth(T)
    basemeasure_depth(d.f(map(first, d.inds)...))
end

@inline function MeasureBase.basemeasure(d::For{T}) where {T}
    B = Core.Compiler.return_type(basemeasure, Tuple{T})
    _for_basemeasure(d, B)
end

@generated function _for_basemeasure(d::For{T,F,I}, ::Type{B}) where {T,F,I,B}
    if B === T
        return :(d)
    end
    sing = (isconcretetype(B) && Base.issingletontype(B)) ? True() : False()
    isgen = _is_gen_inds(I)
    :(_for_basemeasure_impl(d, B, $sing, $isgen))
end

@inline function _for_basemeasure_impl(
    d::For{T,F,I},
    ::Type{<:WeightedMeasure{StaticFloat64{0.0},B}},
    ::True,
    ::False,
) where {T,F,I,B}
    dim = size(first(d.inds))
    instance(B)^dim
end

@inline function _for_basemeasure_impl(
    d::For{T,F,I},
    ::Type{<:WeightedMeasure{StaticFloat64{N},B}},
    ::True,
    ::False,
) where {T,F,I,N,B}
    dim = size(first(d.inds))
    weightedmeasure(static(N) * prod(dim), instance(B)^dim)
end

@inline function _for_basemeasure_impl(
    d::For{T,F,I},
    ::Type{W},
    ::False,
    ::False,
) where {T,F,I,N,B,W<:WeightedMeasure{StaticFloat64{N},B}}
    isconcretetype(W) || return MeasureBase.productmeasure(map(basemeasure, marginals(d)))
    dim = size(first(d.inds))
    f(args...) = basemeasure(d.f(args...)).base
    base = For(f, d.inds...)
    weightedmeasure(static(N) * prod(dim), base)
end

@inline function _for_basemeasure_impl(d::For{T,F,I}, ::Type{B}, ::True, ::False) where {T,F,I,B}
    instance(B)^size(first(d.inds))
end

@inline function _for_basemeasure_impl(
    d::For{T,F,I},
    ::Type{B},
    ::False,
    ::False,
) where {T,F,I,B<:AbstractMeasure}
    isconcretetype(B) || return MeasureBase.productmeasure(map(basemeasure, marginals(d)))
    f = basekernel(d.f)
    For{B}(f, d.inds)
end

@inline function _for_basemeasure_impl(d::For{T,F,I}, ::Type{B}, ::False, ::False) where {T,F,I,B}
    MeasureBase.productmeasure(map(basemeasure, marginals(d)))
end

function _for_basemeasure_impl(
    d::For{T,F,I},
    ::Type{B},
    ::True,
    ::True,
) where {T,F,I,B}
    return instance(B)^minimum(length, d.inds)
end

function _for_basemeasure_impl(
    d::For{T,F,I},
    ::Type{B},
    ::False,
    ::True,
) where {T,F,I,B}
    f = basekernel(d.f)
    isconcretetype(B) ? For{B}(f, d.inds) : For(f, d.inds...)
end

function MeasureBase.testvalue(
    ::Type{T},
    d::For{M,F,I},
) where {T,N,M,F,I<:NTuple{N,<:Base.Generator}}
    [testvalue(T, m) for m in marginals(d)]
end

function Base.rand(
    rng::AbstractRNG,
    ::Type{T},
    d::For{M,F,I},
) where {T,N,M,F,I<:NTuple{N,<:Base.Generator}}
    [rand(rng, T, m) for m in marginals(d)]
end

@inline function MeasureBase.rand_impl(
    ctx::MeasureBase.GenContext,
    d::For{M,F,I},
) where {N,M,F,I<:NTuple{N,<:Base.Generator}}
    T = MeasureBase.get_precision(ctx)
    _convert_realtype(T, rand(MeasureBase.get_rng(ctx), T, d))
end

function Pretty.tile(d::For{T}) where {T}
    result = Pretty.literal("For{")
    result *= Pretty.tile(T)
    result *= Pretty.literal("}")
    result *= Pretty.list_layout([
        Pretty.literal(func_string(d.f, Tuple{_eltype.(d.inds)...})),
        Pretty.literal(sprint(show, d.inds; context = :compact => true)),
    ])
end

Statistics.mean(d::For) = [mean(m) for m in marginals(d)]
Statistics.var(d::For) = [var(m) for m in marginals(d)]
Statistics.std(d::For) = [std(m) for m in marginals(d)]

"""
    For(f, base...)

`For` provides a convenient way to construct a `ProductMeasure`. There are
several options for the `base`. With Julia's `do` notation, this can look very
similar to a standard `for` loop, while maintaining semantics structure that's
easier to work with.

------------

# `For(f, base::Int...)`

When one or several `Int` values are passed for `base`, the result is treated as
depending on `CartesianIndices(base)`. 

```
julia> For(3) do β Exponential(β) end |> marginals
3-element mappedarray(..., ::CartesianIndices{1, Tuple{Base.OneTo{Int64}}}) with eltype Exponential{(:β,), Tuple{Int64}}:
 Exponential(β = 1,)
 Exponential(β = 2,)
 Exponential(β = 3,)
```

```
julia> For(4,3) do μ,σ Normal(μ,σ) end |> marginals
4×3 mappedarray(..., ::CartesianIndices{2, Tuple{Base.OneTo{Int64}, Base.OneTo{Int64}}}) with eltype Normal{(:μ, :σ), Tuple{Int64, Int64}}:
 Normal(μ = 1, σ = 1)  Normal(μ = 1, σ = 2)  Normal(μ = 1, σ = 3)
 Normal(μ = 2, σ = 1)  Normal(μ = 2, σ = 2)  Normal(μ = 2, σ = 3)
 Normal(μ = 3, σ = 1)  Normal(μ = 3, σ = 2)  Normal(μ = 3, σ = 3)
 Normal(μ = 4, σ = 1)  Normal(μ = 4, σ = 2)  Normal(μ = 4, σ = 3)
```

-------

# `For(f, base::AbstractArray...)`

In this case, `base` behaves as if the arrays are `zip`ped together before
applying the map.

```
julia> For(rand(3)) do β Exponential(β) end |> marginals
3-element mappedarray(β->Exponential(β), ::Vector{Float64}) with eltype Exponential{(:β,), Tuple{Float64}}:
 Exponential(β = 0.268256,)
 Exponential(β = 0.53044,)
 Exponential(β = 0.08839,)
```

```
julia> For(1:3, 1:3) do μ,σ Normal(μ,σ) end |> marginals
3-element mappedarray((:μ, :σ)->Main.Normal(μ, σ), ::UnitRange{Int64}, ::UnitRange{Int64}) with eltype Normal{(:μ, :σ), Tuple{Int64, Int64}}:
 Normal(μ = 1, σ = 1)
 Normal(μ = 2, σ = 2)
 Normal(μ = 3, σ = 3)
```

----

# `For(f, base::Base.Generator)`

For `Generator`s, the function maps over the values of the generator:

```
julia> For(eachrow(rand(4,2))) do x Normal(x[1], x[2]) end |> marginals |> collect
4-element Vector{Normal{(:μ, :σ), Tuple{Float64, Float64}}}:
 Normal(μ = 0.255024, σ = 0.570142)
 Normal(μ = 0.970706, σ = 0.0776745)
 Normal(μ = 0.731491, σ = 0.505837)
 Normal(μ = 0.563112, σ = 0.98307)
```

"""
@inline For{T}(f, inds...) where {T} = For{T}(f, inds)
@inline For{T}(f, n::Integer) where {T} = For{T}(f, Base.OneTo(n))
@inline function For{T}(f, inds::Integer...) where {T}
    For{T}(i -> f(Tuple(i)...), Base.CartesianIndices(inds))
end

@inline For(f, inds...) = For(f, inds)
@inline For(f, n::Integer) = For(f, Base.OneTo(n))
@inline For(f, inds::Integer...) = For(i -> f(Tuple(i)...), Base.CartesianIndices(inds))
# For(f, inds::Base.Generator) = productmeasure(mymap(f, inds))

function Random.rand!(rng::AbstractRNG, d::For{T,F,I}, x) where {T,F,I}
    mar = marginals(d)
    @inbounds for (j, dⱼ) in enumerate(mar)
        x[j] = rand(rng, dⱼ)
    end
    return x
end

Random.rand!(d::For, x) = rand!(Random.default_rng(), d, x)
