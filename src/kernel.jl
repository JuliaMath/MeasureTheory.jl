export AbstractTransitionKernel,
    GenericTransitionKernel, TypedTransitionKernel, ParameterizedTransitionKernel
export kernel, kleisli

abstract type AbstractTransitionKernel <: Function end

struct GenericTransitionKernel{F} <: AbstractTransitionKernel
    f::F
end

(k::GenericTransitionKernel)(x) = k.f(x)

struct TypedTransitionKernel{M,F} <: AbstractTransitionKernel
    m::M
    f::F
end

function (k::TypedTransitionKernel)(x)
    y = k.f(x)
    if y isa Tuple && k.m isa Type && k.m <: ParameterizedMeasure
        return k.m(y...)
    end
    return k.m(y)
end

struct ParameterizedTransitionKernel{M,S,N,T} <: AbstractTransitionKernel
    m::M
    suff::S
    param_maps::NamedTuple{N,T}

    function ParameterizedTransitionKernel(
        ::Type{M},
        suff::S,
        param_maps::NamedTuple{N,T},
    ) where {M,S,N,T}
        new{Type{M},S,N,T}(M, suff, param_maps)
    end
    function ParameterizedTransitionKernel(
        m::M,
        suff::S,
        param_maps::NamedTuple{N,T},
    ) where {M,S,N,T}
        new{M,S,N,T}(m, suff, param_maps)
    end
end

function kernel end

mapcall(t, x) = map(func -> func(x), t)

function (k::ParameterizedTransitionKernel)(x)
    s = k.suff(x)
    k.m(; mapcall(k.param_maps, s)...)
end

(k::AbstractTransitionKernel)(x1, x2, xs...) = k((x1, x2, xs...))

(k::AbstractTransitionKernel)(; kwargs...) = k(NamedTuple(kwargs))

function Base.show(io::IO, k::AbstractTransitionKernel)
    io = IOContext(io, :compact => true)
    Pretty.pprint(io, k)
end

function Pretty.tile(k::K) where {K<:AbstractTransitionKernel}
    Pretty.list_layout(
        Pretty.tile.([getproperty(k, p) for p in propertynames(k)]),
        prefix = nameof(constructorof(K)),
    )
end

const kleisli = kernel

kernel(k::AbstractTransitionKernel) = k

function kernel(::M) where {M<:ParameterizedMeasure}
    kernel(M)
end

function kernel(d::PowerMeasure)
    Base.Fix2(powermeasure, MeasureBase.pwr_axes(d)) ∘ kernel(MeasureBase.pwr_base(d))
end

function kernel(f)
    T = Core.Compiler.return_type(f, Tuple{Any})
    _kernel(f, T)
end

function _kernel(f, ::Type{T}) where {T}
    GenericTransitionKernel(f)
end

function _kernel(f, ::Type{P}) where {N,P<:ParameterizedMeasure{N}}
    k = length(N)
    C = constructorof(P)
    maps = ntuple(Val(k)) do i
        x -> @inbounds x[i]
    end

    kernel(paramsof ∘ f, C, NamedTuple{N}(maps))
end

kernel(f::F, ::Type{M}; kwargs...) where {F<:Function,M} = kernel(f, M, NamedTuple(kwargs))

function kernel(f::F, ::Type{M}, nt::NamedTuple) where {F<:Function,M}
    ParameterizedTransitionKernel(M, f, nt)
end

function kernel(f::F, ::Type{M}, ::NamedTuple{()}) where {F<:Function,M}
    T = Core.Compiler.return_type(f, Tuple{Any})
    _kernel(f, M, T)
end

_typed_kernel_ctor(::Type{M}) where {M} = isconcretetype(M) ? constructorof(M) : M

kernel(::Type{P}, nt::NamedTuple) where {P<:ParameterizedMeasure} = kernel(identity, P, nt)

kernel(::Type{T}; kwargs...) where {T} = kernel(T, NamedTuple(kwargs))

function kernel(::Type{P}, ::NamedTuple{()}) where {P<:ParameterizedMeasure}
    TypedTransitionKernel(_typed_kernel_ctor(P), identity)
end

function kernel(::Type{M}, ::NamedTuple{()}) where {M}
    TypedTransitionKernel(_typed_kernel_ctor(M), identity)
end

function _kernel(f::F, ::Type{M}, ::Type{NT}) where {M,F,N,NT<:NamedTuple{N}}
    k = length(N)
    maps = ntuple(Val(k)) do i
        x -> @inbounds x[i]
    end

    ParameterizedTransitionKernel(M, values ∘ f, NamedTuple{N}(maps))
end

function _kernel(f::F, ::Type{M}, ::Type) where {M,F}
    TypedTransitionKernel(M, f)
end

kernel(f::F; kwargs...) where {F<:Function} = kernel(f, NamedTuple(kwargs))

kernel(m::F, nt::NamedTuple) where {F<:Function} = ParameterizedTransitionKernel(m, identity, nt)

function kernel(f::F, ::NamedTuple{()}) where {F<:Function}
    T = Core.Compiler.return_type(f, Tuple{Any})
    _kernel(f, T)
end
