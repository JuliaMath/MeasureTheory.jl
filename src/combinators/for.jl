
export For
using Random
import Base

"""
    For(f, inputs...)

The product of the measures `f(x)` for each `x` in `inputs`. The draws are arrays of independent values, where the
measure of each one depends on its input. This is the usual way to write a regression.

- With one or more arrays, `f` gets one element of each, like in `map`.
- With integers `For(f, m, n)`, it gets indices, and the draws have size `(m, n)`.
- Other iterators work too, for example `zip(xs, ys)` or a generator.

`For` doesn't store the measures. It creates each one when it's needed, and evaluating the density doesn't allocate
memory for them.

```jldoctest
julia> d = For([1.0, 2.0, 4.0]) do x
           Normal(3x, 0.5)
       end;

julia> logdensityof(d, [3.1, 5.8, 12.4])
-1.0973740579341833
```
"""
struct For{T,F,I} <: AbstractProductMeasure
    f::F
    inds::I

    @inline function For{T}(f, inds::I) where {T,I<:Tuple}
        _check_for_inds(inds)
        new{T,Core.Typeof(f),I}(f, inds)
    end

    @inline function For{T,F,I}(f, inds::I) where {T,F,I<:Tuple}
        _check_for_inds(inds)
        new{T,F,I}(f, inds)
    end
end

# Arrays allow random access and batches. Other index collections can only be iterated.
# Only leave out parameters from the right: `_ForArrays{T,F,I} where {I}` would match any `I`.
const _ForArrays{T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}} = For{T,F,I}

@inline _check_for_inds(::Tuple{}) =
    throw(ArgumentError("For requires at least one index collection"))
@inline _check_for_inds(::Tuple) = nothing
@inline _check_for_inds(::Tuple{AbstractArray}) = nothing
@inline function _check_for_inds(inds::Tuple{AbstractArray,AbstractArray,Vararg{AbstractArray}})
    sz1 = size(first(inds))
    all(ind -> size(ind) == sz1, Base.tail(inds)) ||
        throw(DimensionMismatch("For index arrays must have matching sizes, got $(map(size, inds))"))
    return nothing
end

@inline _for_ind_eltypes(::Type{Tuple{}}) = Tuple{}
@inline _for_ind_eltypes(::Type{I}) where {I<:Tuple} =
    Base.tuple_type_cons(_eltype(Base.tuple_type_head(I)), _for_ind_eltypes(Base.tuple_type_tail(I)))

@inline _call_for(f, x) = f(x)
@inline _call_for(f, x, y) = f(x, y)
@inline _call_for(f, args...) = f(args...)

@inline _for_return_type(::Type{FT}, ::Type{Args}) where {FT,Args<:Tuple} =
    Core.Compiler.return_type(_call_for, Base.tuple_type_cons(FT, Args))

@inline function For(f, inds::I) where {I<:Tuple}
    FT = Core.Typeof(f)
    T = _for_return_type(FT, _for_ind_eltypes(I))
    return For{T,FT,I}(f, inds)
end

function MeasureBase.Adapt.adapt_structure(to, d::For)
    return For(MeasureBase.Adapt.adapt(to, d.f), MeasureBase.Adapt.adapt(to, d.inds))
end

# The size of an array with the elements of `itr`. Filtered iterators don't know it.
_iterator_dims(itr) = _iterator_dims(itr, Base.IteratorSize(typeof(itr)))
_iterator_dims(itr, ::Base.HasShape) = size(itr)
_iterator_dims(itr, ::Base.HasLength) = (length(itr),)
_iterator_dims(itr, ::Base.IteratorSize) = (count(Returns(true), itr),)

@inline _for_apply_f_offset(f::F, inds::Tuple{A}, oinds::Tuple{Int}, k::Int) where {F,A} =
    f(@inbounds inds[1][oinds[1] + k])
@inline _for_apply_f_offset(
    f::F,
    inds::Tuple{A,B},
    oinds::Tuple{Int,Int},
    k::Int,
) where {F,A,B} = f(@inbounds(inds[1][oinds[1] + k]), @inbounds(inds[2][oinds[2] + k]))
@inline _for_apply_f_offset(f::F, inds::Tuple, oinds::Tuple, k::Int) where {F} =
    f(ntuple(j -> @inbounds(inds[j][oinds[j] + k]), Val(length(inds)))...)

@inline _for_apply_f_cart(
    f::F,
    inds::Tuple{A},
    coffs::Tuple{CartesianIndex},
    ci,
) where {F,A} = f(@inbounds inds[1][ci + coffs[1]])
@inline _for_apply_f_cart(
    f::F,
    inds::Tuple{A,B},
    coffs::Tuple{CartesianIndex,CartesianIndex},
    ci,
) where {F,A,B} = f(@inbounds(inds[1][ci + coffs[1]]), @inbounds(inds[2][ci + coffs[2]]))
@inline _for_apply_f_cart(f::F, inds::Tuple, coffs::Tuple, ci) where {F} =
    f(ntuple(j -> @inbounds(inds[j][ci + coffs[j]]), Val(length(inds)))...)

@inline _for_sample_ld(f_ld::FL, f::F, x1, args...) where {FL,F} =
    MeasureBase._dynamic_logd(f_ld(f(args...), x1), x1)

@inline function _for_empty_scalar_ld(f_ld::FL, d::For{T,F,I}, x::AbstractArray) where {FL,T,F,I}
    R = Core.Compiler.return_type(
        _for_sample_ld,
        Base.tuple_type_cons(
            FL,
            Base.tuple_type_cons(F, Base.tuple_type_cons(eltype(x), _for_ind_eltypes(I))),
        ),
    )
    return (R !== Union{} && R <: Number && isconcretetype(R)) ? zero(R) :
           zero(MeasureBase._logd_numtype(x))
end

@inline function _for_host_scalar_ld(f_ld::FL, d::_ForArrays, x::AbstractArray) where {FL}
    ind1 = first(d.inds)
    (ndims(x) == ndims(ind1) && size(x) == size(ind1)) || MeasureBase._throw_size_mismatch()
    isempty(x) && return _for_empty_scalar_ld(f_ld, d, x)
    if IndexStyle(x) === IndexLinear() && all(a -> IndexStyle(a) === IndexLinear(), d.inds)
        ox = firstindex(x) - 1
        oinds = map(a -> firstindex(a) - 1, d.inds)
        x1 = @inbounds x[ox + 1]
        m1 = _for_apply_f_offset(d.f, d.inds, oinds, 1)
        acc = MeasureBase._dynamic_logd(f_ld(m1, x1), x1)
        @inbounds for k in 2:length(x)
            mk = _for_apply_f_offset(d.f, d.inds, oinds, k)
            xk = x[ox + k]
            acc = MeasureBase._add_logdensities(acc, MeasureBase._dynamic_logd(f_ld(mk, xk), xk))
        end
        return acc
    end
    it_x = CartesianIndices(x)
    it_i = CartesianIndices(ind1)
    yx = iterate(it_x)
    yi = iterate(it_i)
    (yx === nothing || yi === nothing) && return _for_empty_scalar_ld(f_ld, d, x)
    cx1, sx = yx
    ci1, si = yi
    coffs = map(a -> first(CartesianIndices(a)) - ci1, d.inds)
    x1 = @inbounds x[cx1]
    acc = MeasureBase._dynamic_logd(f_ld(_for_apply_f_cart(d.f, d.inds, coffs, ci1), x1), x1)
    while true
        yx = iterate(it_x, sx)
        yi = iterate(it_i, si)
        (yx === nothing || yi === nothing) && break
        cx, sx = yx
        ci, si = yi
        xk = @inbounds x[cx]
        acc = MeasureBase._add_logdensities(
            acc,
            MeasureBase._dynamic_logd(f_ld(_for_apply_f_cart(d.f, d.inds, coffs, ci), xk), xk),
        )
    end
    return acc
end

@inline _can_fast_scalar_for(::Type{T}, inds::Tuple, x::AbstractArray) where {T} =
    _is_host_scalar_for(T, inds) && MeasureBase._is_host_array(x)
@inline _is_host_scalar_for(::Type{T}, inds::Tuple) where {T} =
    isconcretetype(T) &&
    MeasureBase.stream_ndims(T) === 0 &&
    all(MeasureBase._is_host_array, inds)

@inline function _for_logdensity(f_ld::FL, d::_ForArrays{T}, x::AbstractArray) where {FL,T}
    _can_fast_scalar_for(T, d.inds, x) && return _for_host_scalar_ld(f_ld, d, x)
    return f_ld(_product(d), x)
end
function _for_logdensity(f_ld::FL, d::For, x::AbstractArray) where {FL}
    mar = marginals(d)
    size(x) == _iterator_dims(mar) || MeasureBase._throw_size_mismatch()
    isempty(x) && return zero(MeasureBase._logd_numtype(x))
    return mapreduce(((m, xj),) -> f_ld(m, xj), MeasureBase._add_logdensities, zip(mar, x))
end
_for_logdensity(f_ld, ::For, x) = MeasureBase._throw_size_mismatch()

@inline MeasureBase.logdensity_def(d::For, x) = _for_logdensity(MeasureBase.logdensity_def, d, x)
@inline MeasureBase.logdensityof_impl(d::For, x) = _for_logdensity(MeasureBase.logdensityof_impl, d, x)

function MeasureBase.insupportof(d::For, x::AbstractArray)
    mar = marginals(d)
    size(x) == _iterator_dims(mar) || MeasureBase._throw_size_mismatch()
    return all(((m, xj),) -> insupportof(m, xj), zip(mar, x))
end
MeasureBase.insupportof(::For, _) = false

MeasureBase.marginals(d::For) = Iterators.map(d.f, d.inds...)
MeasureBase.marginals(d::_ForArrays{T}) where {T} = _mapped_marginals(T, d.f, d.inds)

_mapped_marginals(::Type{T}, f::F, (data,)::Tuple{A}) where {T,F,A} =
    MappedArrays.ReadonlyMappedArray{T,ndims(data),A,F}(f, data)
_mapped_marginals(::Type{T}, f::F, data::A) where {T,F,A<:Tuple} =
    MappedArrays.ReadonlyMultiMappedArray{T,ndims(first(data)),A,F}(f, data)

MeasureBase.massof(d::For) = _for_mass(d, marginals(d))
_for_mass(d::For, mar) = isempty(mar) ? static(1.0) : invoke(MeasureBase.massof, Tuple{MeasureBase.AbstractProductMeasure}, d)

@inline MeasureBase.mspace_elsize(d::_ForArrays) = size(first(d.inds))

@inline function MeasureBase.mspace_flatsize(d::_ForArrays{T}) where {T}
    msz = MeasureBase.mspace_flatsize(T)
    msz isa Tuple && return (msz..., size(first(d.inds))...)
    return MeasureBase.mspace_flatsize(_product(d))
end

@inline _for_ndims(::Type{F}, nd) where {F} = MeasureBase.NoMSpaceElementSize{F}()
@inline function _for_ndims(::Type{F}, nd::Integer) where {A,F<:For{<:Any,<:Any,<:Tuple{A,Vararg}}}
    return applicable(ndims, A) ? nd + ndims(A) : MeasureBase.NoMSpaceElementSize{F}()
end
@inline MeasureBase.mspace_ndims(::Type{F}) where {T,F<:_ForArrays{T}} = _for_ndims(F, MeasureBase.mspace_ndims(T))
@inline MeasureBase.stream_ndims(::Type{F}) where {T,F<:_ForArrays{T}} = _for_ndims(F, MeasureBase.stream_ndims(T))

@inline function MeasureBase.fixed_stream_size(::Type{<:_ForArrays{T}}) where {T}
    MeasureBase._fixed_array_product_stream(
        MeasureBase.fixed_stream_size(T),
        MeasureBase.mspace_flatsize(T),
    )
end

@inline function _for_marginal_static_dof(::Type{T}) where {T}
    isconcretetype(T) || return nothing
    D = Core.Compiler.return_type(MeasureBase.fast_dof, Tuple{T})
    return (
        isconcretetype(D) &&
        D <: Union{Static.StaticInteger,MeasureBase.NoDOF} &&
        Base.issingletontype(D)
    ) ? instance(D) : nothing
end

@inline function _for_dof(dof::F, d::_ForArrays{T}) where {F,T}
    sd = _for_marginal_static_dof(T)
    sd isa Static.StaticInteger && return Static.dynamic(sd) * length(first(d.inds))
    sd isa MeasureBase.NoDOF && return isempty(first(d.inds)) ? 0 : sd
    return dof(_product(d))
end
@inline MeasureBase.getdof(d::_ForArrays) = _for_dof(MeasureBase.getdof, d)
@inline MeasureBase.fast_dof(d::_ForArrays) = _for_dof(MeasureBase.fast_dof, d)

@inline function MeasureBase.preferred_stdmeasure(::Type{F}) where {T,F<:_ForArrays{T}}
    isconcretetype(T) ? MeasureBase.preferred_stdmeasure(T) : MeasureBase.NoStdTransport{F}
end

# For arrays, the rest is the same as for a product of an array of measures
@inline _product(d::_ForArrays) = MeasureBase.ProductMeasure(marginals(d))

Base.@propagate_inbounds MeasureBase.checked_arg(d::_ForArrays, x::AbstractArray) = MeasureBase.checked_arg(_product(d), x)
@inline MeasureBase.insupportof(d::_ForArrays, x::AbstractArray) = MeasureBase.insupportof(_product(d), x)
@inline MeasureBase._relative_support(d::_ForArrays, x::AbstractArray) = MeasureBase._relative_support(_product(d), x)
@inline MeasureBase.logdensity_rel_def(μ::_ForArrays, ν::_ForArrays, x::AbstractArray) =
    MeasureBase.logdensity_rel_def(_product(μ), _product(ν), x)
@inline MeasureBase.logdensityof_with_rest(d::_ForArrays, x::AbstractVector) =
    MeasureBase.logdensityof_with_rest(_product(d), x)
@inline MeasureBase.batched_logdensityof_impl(d::_ForArrays, X::AbstractArray) =
    MeasureBase.batched_logdensityof_impl(_product(d), X)
@inline MeasureBase.batched_logdensity_def(d::_ForArrays, X::AbstractArray) =
    MeasureBase.batched_logdensity_def(_product(d), X)
@inline MeasureBase._batch_variates(Y::AbstractArray, d::_ForArrays) = MeasureBase._batch_variates(Y, _product(d))

@inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, d::_ForArrays{T}) where {T}
    _is_host_scalar_for(T, d.inds) || return MeasureBase.rand_impl(ctx, _product(d))
    return map(m -> MeasureBase.rand_impl(ctx, m), marginals(d))
end
@inline MeasureBase.batched_rand_impl(ctx::MeasureBase.GenContext, d::_ForArrays, sz::MeasureBase.SizeLike) =
    MeasureBase.batched_rand_impl(ctx, _product(d), sz)

@inline MeasureBase.transport_to_std(::Type{S}, d::_ForArrays, x::AbstractArray) where {S<:MeasureBase.StdMeasure} =
    MeasureBase.transport_to_std(S, _product(d), x)
@inline MeasureBase.transport_from_std(::Type{S}, d::_ForArrays, z::AbstractVector) where {S<:MeasureBase.StdMeasure} =
    MeasureBase.transport_from_std(S, _product(d), z)
@inline MeasureBase.transport_to_std_with_rest(::Type{S}, d::_ForArrays, x::AbstractVector) where {S<:MeasureBase.StdMeasure} =
    MeasureBase.transport_to_std_with_rest(S, _product(d), x)
@inline MeasureBase.transport_from_std_with_rest(::Type{S}, d::_ForArrays, z::AbstractVector) where {S<:MeasureBase.StdMeasure} =
    MeasureBase.transport_from_std_with_rest(S, _product(d), z)
@inline MeasureBase.batched_transport_to_std(::Type{S}, d::_ForArrays, X::AbstractArray) where {S<:MeasureBase.StdMeasure} =
    MeasureBase.batched_transport_to_std(S, _product(d), X)
@inline MeasureBase.batched_transport_from_std(::Type{S}, d::_ForArrays, Z::AbstractArray) where {S<:MeasureBase.StdMeasure} =
    MeasureBase.batched_transport_from_std(S, _product(d), Z)
@inline MeasureBase.batched_transport_to_std_with_rest(
    ::Type{S}, d::_ForArrays, X::AbstractArray, sz::MeasureBase.SizeLike,
) where {S<:MeasureBase.StdMeasure} = MeasureBase.batched_transport_to_std_with_rest(S, _product(d), X, sz)
@inline MeasureBase.batched_transport_from_std_with_rest(
    ::Type{S}, d::_ForArrays, Z::AbstractArray, sz::MeasureBase.SizeLike,
) where {S<:MeasureBase.StdMeasure} = MeasureBase.batched_transport_from_std_with_rest(S, _product(d), Z, sz)

###############################################################################
# Base measures

@inline function _for_type_depth(::Type{T}) where {T}
    B = Core.Compiler.return_type(basemeasure, Tuple{T})
    (B === T || B === Union{} || !isconcretetype(B)) && return static(0)
    static(1) + _for_type_depth(B)
end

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

@inline function _for_basemeasure(d::For{T}, ::Type{B}) where {T,B}
    B === T && return d
    return _for_basemeasure(d, B, static(isconcretetype(B) && Base.issingletontype(B)))
end

# All marginals have the same base measure
@inline _for_basemeasure(d::_ForArrays, ::Type{B}, ::True) where {B} = instance(B)^size(first(d.inds))
@inline function _for_basemeasure(d::_ForArrays, ::Type{<:WeightedMeasure{StaticFloat64{0.0},B}}, ::True) where {B}
    return instance(B)^size(first(d.inds))
end
@inline function _for_basemeasure(d::_ForArrays, ::Type{<:WeightedMeasure{StaticFloat64{N},B}}, ::True) where {N,B}
    dim = size(first(d.inds))
    return weightedmeasure(static(N) * prod(dim), instance(B)^dim)
end
_for_basemeasure(d::For, ::Type{B}, ::True) where {B} = instance(B)^_iterator_dims(marginals(d))

@inline function _for_basemeasure(d::_ForArrays, ::Type{W}, ::False) where {N,B,W<:WeightedMeasure{StaticFloat64{N},B}}
    isconcretetype(W) || return MeasureBase.productmeasure(map(basemeasure, marginals(d)))
    f(args...) = basemeasure(d.f(args...)).base
    return weightedmeasure(static(N) * prod(size(first(d.inds))), For(f, d.inds...))
end
@inline function _for_basemeasure(d::_ForArrays, ::Type{B}, ::False) where {B}
    B <: AbstractMeasure && isconcretetype(B) ||
        return MeasureBase.productmeasure(map(basemeasure, marginals(d)))
    return For{B}(basekernel(d.f), d.inds)
end
function _for_basemeasure(d::For, ::Type{B}, ::False) where {B}
    f = basekernel(d.f)
    return isconcretetype(B) ? For{B}(f, d.inds) : For(f, d.inds...)
end

###############################################################################
# Draws

MeasureBase.testvalue(::Type{T}, d::For) where {T} = [testvalue(T, m) for m in marginals(d)]
MeasureBase.testvalue(::Type{T}, d::_ForArrays) where {T} = testvalue(T, _product(d))

MeasureBase.rand_impl(ctx::MeasureBase.GenContext, d::For) = [MeasureBase.rand_impl(ctx, m) for m in marginals(d)]

# As in `For(f, 3)` or `For(f, xs)`. An anonymous function is shown by its internal name.
Pretty.tile(d::For) =
    Pretty.list_layout([Pretty.literal(string(d.f)), map(_tile_indices, d.inds)...]; prefix = :For)
_tile_indices(inds) = Pretty.literal(sprint(show, inds; context = (:compact => true, :limit => true)))
_tile_indices(inds::Base.OneTo) = Pretty.tile(length(inds))

Statistics.mean(d::For) = [mean(m) for m in marginals(d)]
Statistics.var(d::For) = [var(m) for m in marginals(d)]
Statistics.std(d::For) = [std(m) for m in marginals(d)]

@inline For{T}(f, inds...) where {T} = For{T}(f, inds)
@inline For{T}(f, n::Integer) where {T} = For{T}(f, Base.OneTo(n))
@inline function For{T}(f, inds::Integer...) where {T}
    For{T}(i -> f(Tuple(i)...), Base.CartesianIndices(inds))
end

@inline For(f, inds...) = For(f, inds)
@inline For(f, n::Integer) = For(f, Base.OneTo(n))
@inline For(f, inds::Integer...) = For(i -> f(Tuple(i)...), Base.CartesianIndices(inds))

function Random.rand!(rng::AbstractRNG, d::For, x::AbstractArray{T}) where {T}
    mar = marginals(d)
    size(x) == _iterator_dims(mar) ||
        throw(DimensionMismatch("expected an array of size $(_iterator_dims(mar)), got $(size(x))"))
    ctx = MeasureBase.GenContext{T <: AbstractFloat ? T : Float64}(rng)
    return _map!(m -> MeasureBase.rand_impl(ctx, m), x, mar)
end

# `map!` is faster, but only takes arrays
_map!(f::F, x, itr::AbstractArray) where {F} = map!(f, x, itr)
_map!(f::F, x, itr) where {F} = copyto!(x, Iterators.map(f, itr))

Random.rand!(d::For, x::AbstractArray) = rand!(Random.default_rng(), d, x)
