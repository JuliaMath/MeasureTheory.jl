
export For
using Random
import Base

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

as(d::For) = as(Array, as(first(marginals(d))), size(first(d.inds))...)

@inline function _check_gen_for_length(mar, x)
    if Base.IteratorSize(typeof(mar)) isa Union{Base.HasLength,Base.HasShape}
        length(mar) == length(x) || throw(
            ArgumentError(
                "Variate doesn't match the structure of the marginals of a product measure",
            ),
        )
    end
    return nothing
end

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

@inline function _for_empty_scalar_ld(
    f_ld::FL,
    d::For{T,F,I},
    x::AbstractArray,
) where {FL,T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}}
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

@inline function _for_host_scalar_ld(
    f_ld::FL,
    d::For{T,F,I},
    x::AbstractArray,
) where {FL,T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}}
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
    isconcretetype(T) &&
    MeasureBase.stream_ndims(T) === 0 &&
    MeasureBase._is_host_array(x) &&
    all(MeasureBase._is_host_array, inds)

@inline function MeasureBase.logdensity_def(
    d::For{T,F,I},
    x::AbstractArray,
) where {T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}}
    if _can_fast_scalar_for(T, d.inds, x)
        return _for_host_scalar_ld(MeasureBase.logdensity_def, d, x)
    end
    return MeasureBase.logdensity_def(MeasureBase.ProductMeasure(marginals(d)), x)
end

function MeasureBase.logdensity_def(
    d::For{T,F,I},
    x::AbstractVector,
) where {N,T,F,I<:NTuple{N,<:Base.Generator}}
    mar = marginals(d)
    _check_gen_for_length(mar, x)
    if isempty(mar)
        isempty(x) || throw(
            ArgumentError(
                "Variate doesn't match the structure of the marginals of a product measure",
            ),
        )
        ET = eltype(x)
        return ET <: Number ? zero(float(ET)) : 0.0
    end
    return mapreduce(
        ((m, xj),) -> logdensity_def(m, xj),
        MeasureBase._add_logdensities,
        zip(mar, x),
    )
end

function MeasureBase.insupportof(
    d::For{T,F,I},
    x::AbstractVector,
) where {N,T,F,I<:NTuple{N,<:Base.Generator}}
    mar = marginals(d)
    _check_gen_for_length(mar, x)
    return all(((m, xj),) -> insupportof(m, xj), zip(mar, x))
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
    if _can_fast_scalar_for(T, d.inds, x)
        return _for_host_scalar_ld(MeasureBase.logdensityof_impl, d, x)
    end
    return MeasureBase.logdensityof_impl(MeasureBase.ProductMeasure(marginals(d)), x)
end

function MeasureBase.logdensityof_impl(
    d::For{T,F,I},
    x::AbstractVector,
) where {N,T,F,I<:NTuple{N,<:Base.Generator}}
    mar = marginals(d)
    _check_gen_for_length(mar, x)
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

@inline function MeasureBase.batched_logdensity_def(
    d::For{T,F,I},
    X::AbstractArray,
) where {T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}}
    MeasureBase.batched_logdensity_def(MeasureBase.ProductMeasure(marginals(d)), X)
end

@inline function MeasureBase.logdensityof_with_rest(
    d::For{T,F,I},
    x::AbstractVector,
) where {T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}}
    MeasureBase.logdensityof_with_rest(MeasureBase.ProductMeasure(marginals(d)), x)
end

@inline function MeasureBase.fixed_stream_size(
    ::Type{<:For{T,F,I}},
) where {T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}}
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

@inline function MeasureBase.getdof(
    d::For{T,F,I},
) where {T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}}
    sd = _for_marginal_static_dof(T)
    sd isa Static.StaticInteger && return Static.dynamic(sd) * length(first(d.inds))
    sd isa MeasureBase.NoDOF && return isempty(first(d.inds)) ? 0 : sd
    return MeasureBase.getdof(MeasureBase.ProductMeasure(marginals(d)))
end

@inline function MeasureBase.fast_dof(
    d::For{T,F,I},
) where {T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}}
    sd = _for_marginal_static_dof(T)
    sd isa Static.StaticInteger && return Static.dynamic(sd) * length(first(d.inds))
    sd isa MeasureBase.NoDOF && return isempty(first(d.inds)) ? 0 : sd
    return MeasureBase.fast_dof(MeasureBase.ProductMeasure(marginals(d)))
end

Base.@propagate_inbounds function MeasureBase.checked_arg(
    d::For{T,F,I},
    x::AbstractArray,
) where {T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}}
    MeasureBase.checked_arg(MeasureBase.ProductMeasure(marginals(d)), x)
end

@inline function MeasureBase.insupportof(
    d::For{T,F,I},
    x::AbstractArray{<:Number},
) where {T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}}
    MeasureBase.insupportof(MeasureBase.ProductMeasure(marginals(d)), x)
end

@inline function MeasureBase._relative_support(
    d::For{T,F,I},
    x::AbstractArray,
) where {T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}}
    MeasureBase._relative_support(MeasureBase.ProductMeasure(marginals(d)), x)
end

@inline function MeasureBase.logdensity_rel_def(
    μ::For{T1,F1,I1},
    ν::For{T2,F2,I2},
    x::AbstractArray,
) where {
    T1,
    F1,
    I1<:Tuple{AbstractArray,Vararg{AbstractArray}},
    T2,
    F2,
    I2<:Tuple{AbstractArray,Vararg{AbstractArray}},
}
    MeasureBase.logdensity_rel_def(
        MeasureBase.ProductMeasure(marginals(μ)),
        MeasureBase.ProductMeasure(marginals(ν)),
        x,
    )
end

@inline function MeasureBase._batch_variates(
    Y::AbstractArray,
    d::For{T,F,I},
) where {T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}}
    MeasureBase._batch_variates(Y, MeasureBase.ProductMeasure(marginals(d)))
end

@inline function MeasureBase.rand_impl(
    ctx::MeasureBase.GenContext,
    d::For{T,F,I},
) where {T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}}
    MeasureBase.rand_impl(ctx, MeasureBase.ProductMeasure(marginals(d)))
end

@inline function MeasureBase.batched_rand_impl(
    ctx::MeasureBase.GenContext,
    d::For{T,F,I},
    sz::MeasureBase.SizeLike,
) where {T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}}
    MeasureBase.batched_rand_impl(ctx, MeasureBase.ProductMeasure(marginals(d)), sz)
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

@inline function MeasureBase.transport_to_std_with_rest(
    ::Type{S},
    d::For{T,F,I},
    x::AbstractVector,
) where {S<:MeasureBase.StdMeasure,T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}}
    MeasureBase.transport_to_std_with_rest(S, MeasureBase.ProductMeasure(marginals(d)), x)
end

@inline function MeasureBase.transport_from_std_with_rest(
    ::Type{S},
    d::For{T,F,I},
    z::AbstractVector,
) where {S<:MeasureBase.StdMeasure,T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}}
    MeasureBase.transport_from_std_with_rest(S, MeasureBase.ProductMeasure(marginals(d)), z)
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

@inline function MeasureBase.batched_transport_to_std_with_rest(
    ::Type{S},
    d::For{T,F,I},
    X::AbstractArray,
    sz::MeasureBase.SizeLike,
) where {S<:MeasureBase.StdMeasure,T,F,I<:Tuple{AbstractArray,Vararg{AbstractArray}}}
    MeasureBase.batched_transport_to_std_with_rest(
        S,
        MeasureBase.ProductMeasure(marginals(d)),
        X,
        sz,
    )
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

@inline function _for_basemeasure(d::For{T,F,I}, ::Type{B}) where {T,F,I,B}
    B === T && return d
    sing = static(isconcretetype(B) && Base.issingletontype(B))
    return _for_basemeasure_impl(d, B, sing, _is_gen_inds(I))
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
    [MeasureBase.rand_impl(ctx, m) for m in marginals(d)]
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
