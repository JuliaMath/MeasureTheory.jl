"""
    Summarized(array, summary::NamedTuple)

An array parameter together with what's computed from it only once, when the measure is made: for example the total of
a vector of weights, or the Cholesky factorization of a covariance matrix. In every other way, it behaves like `array`.
"""
struct Summarized{T,N,A<:AbstractArray{T,N},S<:NamedTuple} <: AbstractArray{T,N}
    array::A
    summary::S
end

Base.size(x::Summarized) = size(x.array)
Base.axes(x::Summarized) = axes(x.array)
Base.IndexStyle(::Type{<:Summarized{T,N,A}}) where {T,N,A} = IndexStyle(A)
Base.@propagate_inbounds Base.getindex(x::Summarized, i::Int...) = x.array[i...]
Base.parent(x::Summarized) = x.array
Base.broadcastable(x::Summarized) = x.array
Base.copy(x::Summarized) = copy(x.array)
Base.show(io::IO, x::Summarized) = show(io, x.array)
Base.show(io::IO, m::MIME"text/plain", x::Summarized) = show(io, m, x.array)

MeasureBase.Adapt.adapt_structure(to, x::Summarized) =
    Summarized(MeasureBase.Adapt.adapt(to, x.array), map(s -> _adapt_param(to, s), x.summary))
