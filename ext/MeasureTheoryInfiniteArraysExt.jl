module MeasureTheoryInfiniteArraysExt

using InfiniteArrays: InfiniteArrays, ℵ₀, OneToInf, InfiniteCardinal
using MeasureBase: MeasureBase, AbstractMeasure
using MeasureTheory: MeasureTheory, AbstractInfiniteVector, IID, iid

Base.length(::AbstractInfiniteVector) = ℵ₀
Base.size(::AbstractInfiniteVector) = (ℵ₀,)
Base.axes(::AbstractInfiniteVector) = (OneToInf(),)

struct InfiniteArrayView{T,V<:AbstractInfiniteVector{T}} <: AbstractVector{T}
    parent::V
end

Base.size(::InfiniteArrayView) = (ℵ₀,)
Base.axes(::InfiniteArrayView) = (OneToInf(),)
Base.length(::InfiniteArrayView) = ℵ₀
Base.getindex(v::InfiniteArrayView, i::Int) = v.parent[i]
function Base.setindex!(v::InfiniteArrayView, x, i::Int)
    v.parent[i] = x
    return v
end

Base.AbstractVector(v::AbstractInfiniteVector{T}) where {T} =
    InfiniteArrayView{T,typeof(v)}(v)
Base.AbstractArray(v::AbstractInfiniteVector) = AbstractVector(v)

Base.:^(μ::AbstractMeasure, ::InfiniteCardinal{0}) = iid(μ)
Base.:^(μ::AbstractMeasure, ::Tuple{InfiniteCardinal{0}}) = iid(μ)
Base.:^(μ::AbstractMeasure, ::OneToInf) = iid(μ)
Base.:^(μ::AbstractMeasure, ::Tuple{OneToInf}) = iid(μ)

MeasureTheory.iid(μ::AbstractMeasure, ::InfiniteCardinal{0}) = iid(μ)
MeasureTheory.iid(μ::MeasureTheory.Dists.Distribution, ::InfiniteCardinal{0}) = iid(μ)
MeasureTheory.iid(::InfiniteCardinal{0}) = iid

end # module MeasureTheoryInfiniteArraysExt
