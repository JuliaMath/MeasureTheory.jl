# DynamicIterators-free sequential & projective infinite stochastic process measures:
# - `MarkovChain` / `markov_chain` (first-order Markov trajectory measures)
# - `Autoregressive` / `autoregressive` & `interpolate_kernels` (context-growing sequence measures)
# - `InfiniteIID`, `InfiniteGaussianProcess`, `MemoizedSequence`, `MemoizedGPRealization`,
#   and `project_finite` (projective infinite measures with persistent lazy realizations).

export MarkovChain, markov_chain
export Autoregressive, autoregressive, interpolate_kernels
export MemoizedSequence, InfiniteIID, InfiniteGaussianProcess, MemoizedGPRealization, project_finite

###############################################################################
# 1. First-order Markov chains (`MarkovChain` / `markov_chain`)

"""
    MarkovChain(initial::AbstractMeasure, transition, n::Integer)

The measure of a sequence of `n` values. The first one is drawn from `initial`, and each later one from
`transition(x)`, where `x` is the value before it. See [`markov_chain`](@ref).
"""
struct MarkovChain{I<:AbstractMeasure,K} <: AbstractMeasure
    initial::I
    transition::K
    n::Int

    function MarkovChain(initial::I, transition::K, n::Integer) where {I<:AbstractMeasure,K}
        n >= 1 || throw(ArgumentError("MarkovChain length n must be >= 1, got $n"))
        return new{I,K}(initial, transition, Int(n))
    end
end

"""
    markov_chain(transition, initial::AbstractMeasure, n::Integer)
    markov_chain(initial::AbstractMeasure, transition, n::Integer)

A [`MarkovChain`](@ref) with `n` values. The first one is drawn from `initial`, and each later one from
`transition(x)`, where `x` is the value before it.

```jldoctest
julia> walk = markov_chain(Normal(0.0, 1.0), 3) do x
           Normal(x, 0.5)
       end;

julia> logdensityof(walk, [0.2, 0.9, 0.7])
-2.4505212384941277
```
"""
markov_chain(initial::AbstractMeasure, transition, n::Integer) =
    MarkovChain(initial, transition, n)
markov_chain(transition, initial::AbstractMeasure, n::Integer) =
    MarkovChain(initial, transition, n)
markov_chain(initial::AbstractMeasure, transition::AbstractMeasure, n::Integer) =
    MarkovChain(initial, transition, n)

Base.:(==)(a::MarkovChain, b::MarkovChain) =
    a.initial == b.initial && a.transition == b.transition && a.n == b.n
Base.isequal(a::MarkovChain, b::MarkovChain) =
    isequal(a.initial, b.initial) && isequal(a.transition, b.transition) && a.n == b.n
Base.hash(mc::MarkovChain, h::UInt) =
    hash(mc.n, hash(mc.transition, hash(mc.initial, hash(:MarkovChain, h))))

MeasureBase.Adapt.adapt_structure(to, mc::MarkovChain) =
    MarkovChain(
        MeasureBase.Adapt.adapt(to, mc.initial),
        MeasureBase.Adapt.adapt(to, mc.transition),
        mc.n,
    )

@inline _call_mc_step(k, x) = k(x)
@inline _call_mc_step_ld(k, a, b) = DensityInterface.logdensityof(k(a), b)

@inline function _mc_same_scalar_shape(::Type{I}, ::Type{K}) where {I,K}
    MeasureBase.mspace_ndims(I) === 0 || return false
    TVT = Core.Compiler.return_type(testvalue, Tuple{Type{Float64},I})
    M2 = Core.Compiler.return_type(_call_mc_step, Tuple{K,TVT})
    return isconcretetype(M2) && MeasureBase.mspace_ndims(M2) === 0
end

@inline function MeasureBase.mspace_ndims(::Type{MC}) where {I,K,MC<:MarkovChain{I,K}}
    return _mc_same_scalar_shape(I, K) ? 1 : MeasureBase.NoMSpaceElementSize{MC}()
end

MeasureBase.mspace_elsize(mc::MarkovChain) = (mc.n,)
function MeasureBase.mspace_flatsize(mc::MarkovChain{I,K}) where {I,K}
    return _mc_same_scalar_shape(I, K) ? (mc.n,) : MeasureBase.NoMSpaceElementSize{typeof(mc)}()
end

# A kernel can return any measure for any state. These say what holds for all of them,
# as far as the types show it, where `X` has the types of the kernel's arguments.
@inline _step_testvalue(k, x) = testvalue(Float64, k(x))
@inline _step_massof(k, x) = MeasureBase.massof(k(x))
@inline _step_rootmeasure(k, x) = MeasureBase.rootmeasure(k(x))

@inline _steps_normalized(::Type{K}, ::Type{X}) where {K,X} =
    Core.Compiler.return_type(_step_massof, Tuple{K,X}) === typeof(static(1.0))
@inline _steps_rootmeasure(::Type{K}, ::Type{X}) where {K,X} =
    _instance(Core.Compiler.return_type(_step_rootmeasure, Tuple{K,X}))
@inline _instance(::Type{T}) where {T} = Base.issingletontype(T) ? T.instance : nothing

# The types of the states, or `Any` if they keep changing
@inline function _mc_statetype(::Type{I}, ::Type{K}) where {I,K}
    X0 = Core.Compiler.return_type(testvalue, Tuple{Type{Float64},I})
    X1 = Union{X0,Core.Compiler.return_type(_step_testvalue, Tuple{K,X0})}
    X2 = Union{X1,Core.Compiler.return_type(_step_testvalue, Tuple{K,X1})}
    return X2 === X1 ? X1 : Any
end
@inline _steptypes(mc::MarkovChain{I}) where {I} =
    (Core.Typeof(mc.transition), _mc_statetype(I, Core.Typeof(mc.transition)))

# The measure of step `t`, given an array that has the earlier steps
@inline _step(mc::MarkovChain, xs, t::Int) = t == 1 ? mc.initial : mc.transition(xs[begin + t - 2])

function MeasureBase.massof(mc::MarkovChain)
    (mc.n == 1 || _steps_normalized(_steptypes(mc)...)) && return MeasureBase.massof(mc.initial)
    return MeasureBase.UnknownMass()
end

MeasureBase.basemeasure_depth(::MarkovChain) = static(1)

function MeasureBase.basemeasure(mc::MarkovChain)
    r0 = MeasureBase.rootmeasure(mc.initial)
    if mc.n == 1
        r0 isa MeasureBase.LebesgueBase && return MeasureBase.LebesgueBase()^1
        r0 isa Union{MeasureBase.CountingBase,MeasureBase.Counting} &&
            return MeasureBase.CountingBase()^1
        return MeasureBase.OpaqueRoot((:MarkovChain, r0), (1,))
    end
    r1 = _steps_rootmeasure(_steptypes(mc)...)
    if r0 isa MeasureBase.LebesgueBase && r1 isa MeasureBase.LebesgueBase
        return MeasureBase.LebesgueBase()^mc.n
    elseif r0 isa Union{MeasureBase.CountingBase,MeasureBase.Counting} &&
           r1 isa Union{MeasureBase.CountingBase,MeasureBase.Counting}
        return MeasureBase.CountingBase()^mc.n
    end
    return MeasureBase.OpaqueRoot((:MarkovChain, r0, r1 === nothing ? mc.transition : r1), (mc.n,))
end

# At given values, a trajectory has the density of the product of its steps. That gives
# relative densities if the steps don't all have the same reference measure.
function MeasureBase.localmeasure(mc::MarkovChain, xs::AbstractVector)
    (length(xs) == mc.n && MeasureBase.rootmeasure(mc) isa MeasureBase.OpaqueRoot) || return mc
    return productmeasure([
        MeasureBase.localmeasure(_step(mc, xs, t), xs[begin + t - 1]) for t in 1:(mc.n)
    ])
end

function MeasureBase.insupportof(mc::MarkovChain, xs::AbstractVector)
    length(xs) == mc.n || return false
    i0 = firstindex(xs)
    MeasureBase.insupportof(mc.initial, xs[i0]) || return false
    prev = xs[i0]
    @inbounds for off in 1:(mc.n - 1)
        cur = xs[i0 + off]
        MeasureBase.insupportof(mc.transition(prev), cur) || return false
        prev = cur
    end
    return true
end
MeasureBase.insupportof(::MarkovChain, _) = false

@inline function _mc_promoted_ld_type(mc::MarkovChain, ::Type{EX}) where {EX}
    TVT = typeof(testvalue(mc.initial))
    AX = (EX <: Number && isconcretetype(EX)) ? EX : TVT
    R0 = Base.promote_op(DensityInterface.logdensityof, typeof(mc.initial), AX)
    R1 = Base.promote_op(_call_mc_step_ld, typeof(mc.transition), AX, AX)
    if R0 !== Union{} && R0 <: Real && isconcretetype(R0)
        if R1 !== Union{} && R1 <: Real && isconcretetype(R1)
            return float(promote_type(R0, R1))
        end
        return float(R0)
    end
    return (EX <: Number && isconcretetype(EX)) ? float(EX) : Float64
end

function _mc_logdensity(mc::MarkovChain, xs::AbstractVector)
    length(xs) == mc.n || MeasureBase._throw_size_mismatch()
    R = _mc_promoted_ld_type(mc, eltype(xs))
    i0 = firstindex(xs)
    prev = @inbounds xs[i0]
    ℓ0 = DensityInterface.logdensityof(mc.initial, prev)
    RT0 = (R !== Union{} && R <: Real && isconcretetype(R)) ? promote_type(typeof(ℓ0), R) : typeof(ℓ0)
    ℓ::Any = convert(RT0, ℓ0)
    _primal_val(ℓ) > -Inf || return ℓ
    for off in 1:(mc.n - 1)
        cur = @inbounds xs[i0 + off]
        Δℓ = DensityInterface.logdensityof(mc.transition(prev), cur)
        # One comparison per step catches both -Inf and NaN, which later steps can't change
        _primal_val(ℓ + Δℓ) > -Inf || return MeasureBase._add_logdensities(ℓ, Δℓ)
        ℓ += Δℓ
        prev = cur
    end
    return ℓ
end

MeasureBase.logdensity_def(mc::MarkovChain, xs::AbstractVector) = _mc_logdensity(mc, xs)
MeasureBase.logdensity_def(::MarkovChain, x) = MeasureBase._throw_size_mismatch()
MeasureBase.logdensityof_impl(mc::MarkovChain, xs::AbstractVector) = _mc_logdensity(mc, xs)
MeasureBase.logdensityof_impl(::MarkovChain, x) = MeasureBase._throw_size_mismatch()

function _widen_push_at!(xs::Vector{T}, idx::Int, val::V, n::Int) where {T,V}
    NT = val isa T ? T : promote_type(T, V)
    if NT === T
        @inbounds xs[idx] = val
        return xs
    end
    out = Vector{NT}(undef, n)
    @inbounds for j in 1:(idx - 1)
        out[j] = xs[j]
    end
    @inbounds out[idx] = val
    return out
end

@inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, mc::MarkovChain)
    x1 = MeasureBase.rand_impl(ctx, mc.initial)
    xs = Vector{typeof(x1)}(undef, mc.n)
    xs[1] = x1
    prev = x1
    for t in 2:mc.n
        xt = MeasureBase.rand_impl(ctx, mc.transition(prev))
        xs = _widen_push_at!(xs, t, xt, mc.n)
        prev = xt
    end
    return xs
end

function MeasureBase.testvalue(::Type{T}, mc::MarkovChain) where {T}
    v1 = MeasureBase.testvalue(T, mc.initial)
    out = Vector{typeof(v1)}(undef, mc.n)
    out[1] = v1
    prev = v1
    for t in 2:mc.n
        vt = MeasureBase.testvalue(T, mc.transition(prev))
        out = _widen_push_at!(out, t, vt, mc.n)
        prev = vt
    end
    return out
end

function Pretty.tile(mc::MarkovChain)
    Pretty.list_layout(
        [Pretty.tile(mc.initial), Pretty.literal(string(mc.transition)), Pretty.tile(mc.n)];
        prefix = :MarkovChain,
    )
end

###############################################################################
# 2. Autoregressive sequence measures & convex kernel interpolation

"""
    Autoregressive(kernel, prefix::AbstractVector, n::Integer)

The measure of a sequence of `n` values, where each one is drawn from `kernel(history)`. The history has all values
before it, and starts with those in `prefix`. See [`autoregressive`](@ref).
"""
struct Autoregressive{K,P<:AbstractVector} <: AbstractMeasure
    kernel::K
    prefix::P
    n::Int

    function Autoregressive(kernel::K, prefix::P, n::Integer) where {K,P<:AbstractVector}
        n >= 0 || throw(ArgumentError("Autoregressive length n must be >= 0, got $n"))
        return new{K,P}(kernel, prefix, Int(n))
    end
end

"""
    autoregressive(kernel, prefix::AbstractVector, n::Integer)

An [`Autoregressive`](@ref) measure with `n` values, where each one is drawn from `kernel(history)`. The history has
all values before it, and starts with those in `prefix`, which aren't part of the result.

```jldoctest
julia> d = autoregressive([1.0, 2.0], 3) do history
           Normal(2 * history[end] - history[end-1], 0.5)
       end;

julia> logdensityof(d, [3.2, 4.1, 5.3])
-1.1173740579341844
```
"""
autoregressive(kernel, prefix::AbstractVector, n::Integer) =
    Autoregressive(kernel, prefix, n)

Base.:(==)(a::Autoregressive, b::Autoregressive) =
    a.kernel == b.kernel && a.prefix == b.prefix && a.n == b.n
Base.isequal(a::Autoregressive, b::Autoregressive) =
    isequal(a.kernel, b.kernel) && isequal(a.prefix, b.prefix) && a.n == b.n
Base.hash(ar::Autoregressive, h::UInt) =
    hash(ar.n, hash(ar.prefix, hash(ar.kernel, hash(:Autoregressive, h))))

MeasureBase.Adapt.adapt_structure(to, ar::Autoregressive) =
    Autoregressive(
        MeasureBase.Adapt.adapt(to, ar.kernel),
        MeasureBase.Adapt.adapt(to, ar.prefix),
        ar.n,
    )

@inline _call_ar_first(k, p) = k(collect(p))

@inline function _ar_same_scalar_shape(::Type{K}, ::Type{P}) where {K,P}
    M1 = Core.Compiler.return_type(_call_ar_first, Tuple{K,P})
    return isconcretetype(M1) && MeasureBase.mspace_ndims(M1) === 0
end

@inline function MeasureBase.mspace_ndims(::Type{AR}) where {K,P,AR<:Autoregressive{K,P}}
    return _ar_same_scalar_shape(K, P) ? 1 : MeasureBase.NoMSpaceElementSize{AR}()
end

MeasureBase.mspace_elsize(ar::Autoregressive) = (ar.n,)
function MeasureBase.mspace_flatsize(ar::Autoregressive{K,P}) where {K,P}
    return _ar_same_scalar_shape(K, P) ? (ar.n,) : MeasureBase.NoMSpaceElementSize{typeof(ar)}()
end

@inline _ar_contexttype(::Type{T}) where {T} =
    SubArray{T,1,Vector{T},Tuple{UnitRange{Int}},true}
@inline function _ar_steptypes(::Type{K}, ::Type{T}) where {K,T}
    T1 = promote_type(T, Core.Compiler.return_type(_step_testvalue, Tuple{K,_ar_contexttype(T)}))
    T2 = promote_type(T1, Core.Compiler.return_type(_step_testvalue, Tuple{K,_ar_contexttype(T1)}))
    return (K, T2 === T1 ? Union{_ar_contexttype(T),_ar_contexttype(T1)} : SubArray)
end
@inline _steptypes(ar::Autoregressive) = _ar_steptypes(Core.Typeof(ar.kernel), eltype(ar.prefix))

# Here `xs` has the prefix and the earlier steps
@inline _step(ar::Autoregressive, xs, t::Int) = ar.kernel(@view(xs[1:(length(ar.prefix) + t - 1)]))

function MeasureBase.massof(ar::Autoregressive)
    ar.n == 0 && return static(1.0)
    ar.n == 1 && return MeasureBase.massof(ar.kernel(collect(ar.prefix)))
    return _steps_normalized(_steptypes(ar)...) ? static(1.0) : MeasureBase.UnknownMass()
end

MeasureBase.basemeasure_depth(::Autoregressive) = static(1)

function MeasureBase.basemeasure(ar::Autoregressive)
    r = ar.n > 1 ? _steps_rootmeasure(_steptypes(ar)...) :
        MeasureBase.rootmeasure(ar.kernel(collect(ar.prefix)))
    if r isa MeasureBase.LebesgueBase
        return MeasureBase.LebesgueBase()^ar.n
    elseif r isa Union{MeasureBase.CountingBase,MeasureBase.Counting}
        return MeasureBase.CountingBase()^ar.n
    end
    return MeasureBase.OpaqueRoot(
        (:Autoregressive, (r === nothing ? (ar.kernel, ar.prefix) : (r,))...),
        (ar.n,),
    )
end

function MeasureBase.localmeasure(ar::Autoregressive, xs::AbstractVector)
    (length(xs) == ar.n && MeasureBase.rootmeasure(ar) isa MeasureBase.OpaqueRoot) || return ar
    ctx = _ar_context(ar, xs)
    return productmeasure([
        MeasureBase.localmeasure(_step(ar, ctx, t), xs[begin + t - 1]) for t in 1:(ar.n)
    ])
end

function MeasureBase.insupportof(ar::Autoregressive, xs::AbstractVector)
    length(xs) == ar.n || return false
    ctx = _ar_context(ar, xs)
    return all(((t, x),) -> MeasureBase.insupportof(_step(ar, ctx, t), x), enumerate(xs))
end
MeasureBase.insupportof(::Autoregressive, _) = false

# The log-density of an empty sequence, of the type that the first step would give
function _ar_empty_logdensity(ar::Autoregressive, xs::AbstractVector)
    d1 = ar.kernel(collect(ar.prefix))
    TVT = typeof(testvalue(d1))
    EX = eltype(xs)
    AX = (EX <: Number && isconcretetype(EX)) ? EX : TVT
    R = Base.promote_op(DensityInterface.logdensityof, typeof(d1), AX)
    if R !== Union{} && R <: Real && isconcretetype(R)
        return zero(float(R))
    end
    NT = MeasureBase._logd_numtype(xs)
    return (NT <: Number && isconcretetype(NT)) ? zero(float(NT)) : 0.0
end

# The prefix and the variate, one after the other
@inline function _ar_context(ar::Autoregressive, xs::AbstractVector)
    ET = promote_type(eltype(ar.prefix), eltype(xs))
    isempty(ar.prefix) && xs isa Vector{ET} && return xs
    return convert(Vector{ET}, vcat(ar.prefix, xs))
end

function _ar_logdensity(ar::Autoregressive, xs::AbstractVector)
    length(xs) == ar.n || MeasureBase._throw_size_mismatch()
    ar.n == 0 && return _ar_empty_logdensity(ar, xs)
    ctx = _ar_context(ar, xs)
    ℓ = DensityInterface.logdensityof(_step(ar, ctx, 1), first(xs))
    for t in 2:ar.n
        # Later steps can't change -Inf or NaN, and their kernels may not accept such a context
        _primal_val(ℓ) > -Inf || return ℓ
        ℓ = MeasureBase._add_logdensities(ℓ, DensityInterface.logdensityof(_step(ar, ctx, t), xs[begin + t - 1]))
    end
    return ℓ
end

MeasureBase.logdensity_def(ar::Autoregressive, xs::AbstractVector) = _ar_logdensity(ar, xs)
MeasureBase.logdensity_def(::Autoregressive, x) = MeasureBase._throw_size_mismatch()
MeasureBase.logdensityof_impl(ar::Autoregressive, xs::AbstractVector) = _ar_logdensity(ar, xs)
MeasureBase.logdensityof_impl(::Autoregressive, x) = MeasureBase._throw_size_mismatch()

@inline function MeasureBase.rand_impl(ctx_gen::MeasureBase.GenContext, ar::Autoregressive)
    if ar.n == 0
        d1 = ar.kernel(collect(ar.prefix))
        v1 = MeasureBase.testvalue(MeasureBase.get_precision(ctx_gen), d1)
        return Vector{typeof(v1)}(undef, 0)
    end
    ctx_buf = collect(ar.prefix)
    plen = length(ctx_buf)
    x1 = MeasureBase.rand_impl(ctx_gen, ar.kernel(ctx_buf))
    ET = promote_type(eltype(ctx_buf), typeof(x1))
    ctx = Vector{ET}(undef, plen + ar.n)
    !isempty(ctx_buf) && copyto!(ctx, 1, ctx_buf, 1, plen)
    out = Vector{typeof(x1)}(undef, ar.n)
    out[1] = x1
    ctx[plen + 1] = x1
    for t in 2:ar.n
        cur_len = plen + t - 1
        xt = MeasureBase.rand_impl(ctx_gen, ar.kernel(@view(ctx[1:cur_len])))
        out = _widen_push_at!(out, t, xt, ar.n)
        if !(xt isa eltype(ctx))
            NCT = promote_type(eltype(ctx), typeof(xt))
            new_ctx = Vector{NCT}(undef, plen + ar.n)
            copyto!(new_ctx, 1, ctx, 1, cur_len)
            ctx = new_ctx
        end
        ctx[cur_len + 1] = xt
    end
    return out
end

function MeasureBase.testvalue(::Type{T}, ar::Autoregressive) where {T}
    FT = T <: AbstractFloat ? T : Float64
    return MeasureBase.rand_impl(MeasureBase.GenContext{FT}(ConstantRNG()), ar)
end

function Pretty.tile(ar::Autoregressive)
    Pretty.list_layout(
        [Pretty.literal(string(ar.kernel)), Pretty.tile(ar.prefix), Pretty.tile(ar.n)];
        prefix = :Autoregressive,
    )
end

"""
    interpolate_kernels(k1, k2, λ)

A function that maps `x` to the mixture of `k1(x)` with weight `λ`, and `k2(x)` with weight `1 - λ`. The weight is a
number from 0 to 1, or a function of `x`.

```jldoctest
julia> k = interpolate_kernels(x -> Normal(x, 1.0), x -> Normal(0.0, 1.0), 0.75);

julia> densityof(k(2.0), 1.0)
0.24197072451914342
```
"""
function interpolate_kernels(k1, k2, λ::Real)
    _check_interpolation_weight(λ)
    if !_is_ad_dual(λ)
        iszero(λ) && return ctx -> MeasureBase.asmeasure(k2(ctx))
        isone(λ) && return ctx -> MeasureBase.asmeasure(k1(ctx))
    end
    logw1, logw2 = _safe_logweight(λ), _safe_log1mweight(λ)
    return ctx -> _interpolate(k1(ctx), k2(ctx), logw1, logw2)
end
function interpolate_kernels(k1, k2, λ_fn)
    return ctx -> begin
        w = λ_fn(ctx)
        _check_interpolation_weight(w)
        if !_is_ad_dual(w)
            iszero(w) && return MeasureBase.asmeasure(k2(ctx))
            isone(w) && return MeasureBase.asmeasure(k1(ctx))
        end
        return _interpolate(k1(ctx), k2(ctx), _safe_logweight(w), _safe_log1mweight(w))
    end
end
_interpolate(μ, ν, logw1, logw2) =
    MeasureBase.superpose((_weighted_component(logw1, μ), _weighted_component(logw2, ν)))
_check_interpolation_weight(λ) =
    zero(λ) <= λ <= one(λ) || throw(DomainError(λ, "the interpolation weight must be in [0, 1]"))

"""
    MemoizedSequence

A draw from [`InfiniteIID`](@ref). `x[i]` is drawn when you first ask for it, and stays the same from then on.
"""
mutable struct MemoizedSequence{M<:AbstractMeasure,C<:MeasureBase.GenContext,V}
    const base::M
    const ctx::C
    const cache::Dict{Int,V}
end

Base.show(io::IO, x::MemoizedSequence) = print(io, "a draw from ", InfiniteIID(x.base), " (known values: ", length(x.cache), ")")

"""
    InfiniteIID(base::AbstractMeasure)

An independent value from `base` for every integer. A draw is a [`MemoizedSequence`](@ref), which you can index with
any integer.

There's no density for infinitely many values. Use [`project_finite`](@ref) to get the measure of some of them.
"""
struct InfiniteIID{M<:AbstractMeasure} <: AbstractMeasure
    base::M
end

Base.:(==)(a::InfiniteIID, b::InfiniteIID) = a.base == b.base
Base.isequal(a::InfiniteIID, b::InfiniteIID) = isequal(a.base, b.base)
Base.hash(d::InfiniteIID, h::UInt) = hash(d.base, hash(:InfiniteIID, h))

MeasureBase.Adapt.adapt_structure(to, d::InfiniteIID) =
    InfiniteIID(MeasureBase.Adapt.adapt(to, d.base))

function MeasureBase.massof(inf::InfiniteIID)
    m = MeasureBase.massof(inf.base)
    return m === static(1.0) ? static(1.0) : MeasureBase.UnknownMass()
end

MeasureBase.insupportof(inf::InfiniteIID, seq::MemoizedSequence) =
    all(v -> MeasureBase.insupportof(inf.base, v), values(seq.cache))
MeasureBase.insupportof(::InfiniteIID, _) = false

function Base.getindex(seq::MemoizedSequence, i::Integer)
    idx = Int(i)
    return get!(seq.cache, idx) do
        MeasureBase.rand_impl(seq.ctx, seq.base)
    end
end

Base.getindex(seq::MemoizedSequence{M,C,V}, idxs::AbstractVector{<:Integer}) where {M,C,V} =
    V[seq[i] for i in idxs]

function _make_memoized_sequence(ctx::MeasureBase.GenContext, inf::InfiniteIID)
    rng = MeasureBase.get_rng(ctx)
    T = MeasureBase.get_precision(ctx)
    sub_rng = rng isa ConstantRNG ? ConstantRNG() : Random.Xoshiro(rand(rng, UInt64))
    sub_ctx = MeasureBase.GenContext{T}(sub_rng)
    V = Core.Compiler.return_type(MeasureBase.rand_impl, Tuple{typeof(sub_ctx),typeof(inf.base)})
    VT = isconcretetype(V) && V !== Union{} ? V : Any
    return MemoizedSequence(inf.base, sub_ctx, Dict{Int,VT}())
end

@inline MeasureBase.rand_impl(ctx::MeasureBase.GenContext, inf::InfiniteIID) =
    _make_memoized_sequence(ctx, inf)

MeasureBase.testvalue(::Type{T}, inf::InfiniteIID) where {T} =
    _make_memoized_sequence(MeasureBase.GenContext{T <: AbstractFloat ? T : Float64}(ConstantRNG()), inf)

function MeasureBase.logdensityof_impl(::InfiniteIID, _)
    throw(
        ArgumentError(
            "InfiniteIID does not admit a global σ-finite reference density; evaluate `logdensityof` on a finite projection `project_finite(μ, indices).measure` instead",
        ),
    )
end

function Pretty.tile(inf::InfiniteIID)
    Pretty.list_layout([Pretty.tile(inf.base)]; prefix = :InfiniteIID)
end

"""
    InfiniteGaussianProcess(mean_fn, kernel_fn; jitter::Real = 1e-10)

A Gaussian process, which is a measure on functions of a real number. `mean_fn(x)` is the mean at `x`, and
`kernel_fn(x, y)` is the covariance of the values at `x` and `y`. A draw is a [`MemoizedGPRealization`](@ref), which
you can call like a function.

There's no density for a whole function. Use [`project_finite`](@ref) to get the measure of its values at given points.

`jitter` is added to the variances, because rounding errors could otherwise make a covariance matrix unusable when some
points are close to each other.
"""
struct InfiniteGaussianProcess{MF,KF,TJ<:Real} <: AbstractMeasure
    mean_fn::MF
    kernel_fn::KF
    jitter::TJ

    function InfiniteGaussianProcess(mean_fn::MF, kernel_fn::KF; jitter::TJ = 1e-10) where {MF,KF,TJ<:Real}
        (isfinite(jitter) && jitter >= zero(jitter)) ||
            throw(ArgumentError("GP jitter must be finite and nonnegative, got $jitter"))
        return new{MF,KF,TJ}(mean_fn, kernel_fn, jitter)
    end
end

Base.:(==)(a::InfiniteGaussianProcess, b::InfiniteGaussianProcess) =
    a.mean_fn == b.mean_fn && a.kernel_fn == b.kernel_fn && a.jitter == b.jitter
Base.isequal(a::InfiniteGaussianProcess, b::InfiniteGaussianProcess) =
    isequal(a.mean_fn, b.mean_fn) &&
    isequal(a.kernel_fn, b.kernel_fn) &&
    isequal(a.jitter, b.jitter)
Base.hash(gp::InfiniteGaussianProcess, h::UInt) =
    hash(gp.jitter, hash(gp.kernel_fn, hash(gp.mean_fn, hash(:InfiniteGaussianProcess, h))))

MeasureBase.Adapt.adapt_structure(to, gp::InfiniteGaussianProcess) =
    InfiniteGaussianProcess(
        MeasureBase.Adapt.adapt(to, gp.mean_fn),
        MeasureBase.Adapt.adapt(to, gp.kernel_fn);
        jitter = gp.jitter,
    )

MeasureBase.massof(::InfiniteGaussianProcess) = static(1.0)

function Pretty.tile(gp::InfiniteGaussianProcess)
    Pretty.list_layout(
        [Pretty.literal(string(gp.mean_fn)), Pretty.literal(string(gp.kernel_fn))];
        prefix = :InfiniteGaussianProcess,
    )
end

function MeasureBase.logdensityof_impl(::InfiniteGaussianProcess, _)
    throw(
        ArgumentError(
            "InfiniteGaussianProcess does not admit a global Lebesgue/Counting reference density; evaluate `logdensityof` on `project_finite(gp, xs).measure` instead",
        ),
    )
end

"""
    MemoizedGPRealization

A draw from an [`InfiniteGaussianProcess`](@ref). `f(x)` is drawn when you first ask for it, given all the values that
you've already seen, and stays the same from then on. `f[xs]` does this for several points.
"""
struct MemoizedGPRealization{GP<:InfiniteGaussianProcess,RNG<:AbstractRNG,T<:AbstractFloat} <: Function
    gp::GP
    rng::RNG
    xs::Vector{T}
    fs::Vector{T}
    # `fs = mean + L * zs`, where `L * L'` is the covariance, and `rows` has the rows of `L`
    zs::Vector{T}
    rows::Vector{Vector{T}}
end

Base.show(io::IO, f::MemoizedGPRealization) = print(io, "a draw from ", f.gp, " (known values: ", length(f.xs), ")")
Base.show(io::IO, ::MIME"text/plain", f::MemoizedGPRealization) = show(io, f)

MeasureBase.insupportof(::InfiniteGaussianProcess, r::MemoizedGPRealization) =
    all(isfinite, r.xs) && all(isfinite, r.fs)
MeasureBase.insupportof(::InfiniteGaussianProcess, _) = false

# The jitter has to be large enough to change a covariance of type `T`
_gp_jitter(gp::InfiniteGaussianProcess, ::Type{T}) where {T} =
    iszero(gp.jitter) ? zero(T) : max(convert(T, gp.jitter), 16 * eps(T))

function _gp_variance(gp::InfiniteGaussianProcess, x, ::Type{T}) where {T}
    v = convert(T, gp.kernel_fn(x, x))
    isfinite(v) && v >= zero(v) ||
        throw(DomainError(v, "GP kernel variance k(x, x) must be finite and nonnegative"))
    return v
end

function _eval_gp_at!(r::MemoizedGPRealization{GP,RNG,T}, x_raw::Real)::T where {GP,RNG,T}
    isfinite(x_raw) || throw(DomainError(x_raw, "GP query coordinate must be finite"))
    x = _canonical_gp_coord(convert(T, x_raw))
    k = findfirst(==(x), r.xs)
    k === nothing || return r.fs[k]

    mean = convert(T, r.gp.mean_fn(x))
    isfinite(mean) || throw(DomainError(mean, "GP mean must be finite"))
    var = _gp_variance(r.gp, x, T)

    # One more row of the Cholesky factor
    row = Vector{T}(undef, length(r.xs) + 1)
    for (i, xi) in enumerate(r.xs)
        Lᵢ = r.rows[i]
        explained = dot(@view(Lᵢ[1:(i - 1)]), @view(row[1:(i - 1)]))
        row[i] = (convert(T, r.gp.kernel_fn(xi, x)) - explained) / Lᵢ[i]
    end
    known = @view row[1:(end - 1)]
    # Rounding can leave a variance of zero or less, but later rows divide by its root
    unexplained = max(var + _gp_jitter(r.gp, T) - sum(abs2, known), 16 * length(row) * eps(T) * max(one(T), var))
    row[end] = sqrt(unexplained)

    z = r.rng isa ConstantRNG ? zero(T) : randn(r.rng, T)
    f = mean + dot(known, r.zs) + row[end] * z
    push!(r.xs, x)
    push!(r.fs, f)
    push!(r.zs, z)
    push!(r.rows, row)
    return f
end

(r::MemoizedGPRealization)(x::Real) = _eval_gp_at!(r, x)
Base.getindex(r::MemoizedGPRealization, x::Real) = _eval_gp_at!(r, x)
Base.getindex(r::MemoizedGPRealization{GP,RNG,T}, xs::AbstractVector{<:Real}) where {GP,RNG,T} =
    T[_eval_gp_at!(r, x) for x in xs]

function _make_gp_realization(ctx::MeasureBase.GenContext, gp::InfiniteGaussianProcess)
    rng = MeasureBase.get_rng(ctx)
    T = MeasureBase.get_precision(ctx)
    sub_rng = rng isa ConstantRNG ? ConstantRNG() : Random.Xoshiro(rand(rng, UInt64))
    return MemoizedGPRealization(gp, sub_rng, T[], T[], T[], Vector{T}[])
end

@inline MeasureBase.rand_impl(ctx::MeasureBase.GenContext, gp::InfiniteGaussianProcess) =
    _make_gp_realization(ctx, gp)

MeasureBase.testvalue(::Type{T}, gp::InfiniteGaussianProcess) where {T} =
    _make_gp_realization(MeasureBase.GenContext{T <: AbstractFloat ? T : Float64}(ConstantRNG()), gp)

"""
    project_finite(μ::InfiniteIID, indices::AbstractVector{<:Integer})
    project_finite(μ::InfiniteGaussianProcess, indices::AbstractVector{<:Real})

The measure of the values at the given indices, as a named tuple with these fields:

- `distinct_indices`: the indices without repetitions
- `measure`: the measure of the values at `distinct_indices`
- `slot_map`: the position in `distinct_indices` for each element of `indices`

```jldoctest
julia> p = project_finite(InfiniteIID(Normal()), [1, 37, 1]);

julia> p.measure
Normal() ^ 2

julia> p.slot_map == [1, 2, 1]
true
```
"""
function project_finite(inf::InfiniteIID, indices::AbstractVector{<:Integer})
    distinct = Int[]
    pos_of = Dict{Int,Int}()
    slot_map = Vector{Int}(undef, length(indices))
    for (t, raw_i) in enumerate(indices)
        idx = Int(raw_i)
        slot = get!(pos_of, idx) do
            push!(distinct, idx)
            length(distinct)
        end
        slot_map[t] = slot
    end
    finite_m = MeasureBase.powermeasure(inf.base, length(distinct))
    return (; distinct_indices = distinct, measure = finite_m, slot_map)
end

@inline _canonical_gp_coord(x::AbstractFloat) = iszero(x) ? zero(x) : x
@inline _canonical_gp_coord(x::Real) = x

# The jitter only counts if it carries derivatives: its precision says nothing about the process
_gp_eltype(gp::InfiniteGaussianProcess, Ts::Type...) =
    float(promote_type(Ts..., _is_ad_dual_type(typeof(gp.jitter)) ? typeof(gp.jitter) : Union{}))

function project_finite(gp::InfiniteGaussianProcess, indices::AbstractVector{<:Real})
    IX = float(eltype(indices))
    distinct = IX[]
    slot_map = Vector{Int}(undef, length(indices))
    if !_is_ad_dual_type(IX)
        pos_of = Dict{IX,Int}()
        for (t, raw_x) in enumerate(indices)
            isfinite(raw_x) || throw(DomainError(raw_x, "GP projection coordinate must be finite"))
            x = _canonical_gp_coord(convert(IX, raw_x))
            slot = get!(pos_of, x) do
                push!(distinct, x)
                length(distinct)
            end
            slot_map[t] = slot
        end
    else
        # Linear scan with exact value+partial comparison (compatible with both ForwardDiff 0.10 and 1.x)
        for (t, raw_x) in enumerate(indices)
            isfinite(raw_x) || throw(DomainError(raw_x, "GP projection coordinate must be finite"))
            x = convert(IX, raw_x)
            found = 0
            for (s, dx) in enumerate(distinct)
                if isequal(dx, x)
                    found = s
                    break
                end
            end
            if found == 0
                push!(distinct, x)
                found = length(distinct)
            end
            slot_map[t] = found
        end
    end
    k = length(distinct)
    if k == 0
        T0 = _gp_eltype(gp, IX)
        return (;
            distinct_indices = distinct,
            measure = MvNormal((μ = T0[], Σ = cholesky(Symmetric(zeros(T0, 0, 0))))),
            slot_map,
        )
    end
    m1 = gp.mean_fn(distinct[1])
    k11 = gp.kernel_fn(distinct[1], distinct[1])
    T = _gp_eltype(gp, IX, typeof(m1), typeof(k11))
    μ = T[convert(T, gp.mean_fn(x)) for x in distinct]
    Σ = Matrix{T}(undef, k, k)
    jit = _gp_jitter(gp, T)
    @inbounds for i in 1:k
        Σ[i, i] = _gp_variance(gp, distinct[i], T) + jit
        for j in 1:(i - 1)
            v = convert(T, gp.kernel_fn(distinct[i], distinct[j]))
            Σ[i, j] = v
            Σ[j, i] = v
        end
    end
    return (;
        distinct_indices = distinct,
        measure = MvNormal((μ = μ, Σ = cholesky(Symmetric(Σ)))),
        slot_map,
    )
end
