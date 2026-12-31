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
    markov_chain(initial::AbstractMeasure, transition, n::Integer)
    markov_chain(transition, initial::AbstractMeasure, n::Integer)

First-order Markov trajectory measure of length `n >= 1`:
`x[1] ~ initial` and `x[t] ~ transition(x[t - 1])` for `t = 2:n`.
The `(transition, initial, n)` overload supports `do`-block syntax:
`markov_chain(initial, n) do x ... end`.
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
    markov_chain(initial::AbstractMeasure, transition, n::Integer)
    markov_chain(transition, initial::AbstractMeasure, n::Integer)

Construct a [`MarkovChain`](@ref) measure of length `n >= 1`. Supports `do`-block
syntax via `markov_chain(initial, n) do x ... end`.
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
    R = _mc_promoted_ld_type(mc, eltype(xs))
    if length(xs) != mc.n
        return oftype(zero(R), -Inf)
    end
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
MeasureBase.logdensity_def(::MarkovChain, x) = _neg_inf(x)
MeasureBase.logdensityof_impl(mc::MarkovChain, xs::AbstractVector) = _mc_logdensity(mc, xs)
MeasureBase.logdensityof_impl(::MarkovChain, x) = _neg_inf(x)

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

function Base.rand(rng::AbstractRNG, ::Type{T}, mc::MarkovChain) where {T}
    FT = T <: AbstractFloat ? T : Float64
    return MeasureBase.rand_impl(MeasureBase.GenContext{FT}(rng), mc)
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
    autoregressive(kernel, prefix::AbstractVector, n::Integer)

Autoregressive sequence measure generating `n >= 0` draws `x₁, ..., x_n` where
each `x_t ~ kernel(vcat(prefix, x_{1:t-1}))`, with exact chain-rule log-density
`∑_{t=1}^n logdensityof(kernel(vcat(prefix, x_{1:t-1})), x_t)`.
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

Construct an [`Autoregressive`](@ref) sequence measure generating `n` steps
conditioned on `prefix`.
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
    ctx = vcat(ar.prefix, xs)
    return productmeasure([
        MeasureBase.localmeasure(_step(ar, ctx, t), xs[begin + t - 1]) for t in 1:(ar.n)
    ])
end

function MeasureBase.insupportof(ar::Autoregressive, xs::AbstractVector)
    length(xs) == ar.n || return false
    ar.n == 0 && return true
    plen = length(ar.prefix)
    ET = promote_type(eltype(ar.prefix), eltype(xs))
    ctx = Vector{ET}(undef, plen + ar.n)
    !isempty(ar.prefix) && copyto!(ctx, 1, ar.prefix, firstindex(ar.prefix), plen)
    for (off, x) in enumerate(xs)
        cur_len = plen + off - 1
        MeasureBase.insupportof(ar.kernel(@view(ctx[1:cur_len])), x) || return false
        ctx[cur_len + 1] = x
    end
    return true
end
MeasureBase.insupportof(::Autoregressive, _) = false

function _ar_empty_zero(ar::Autoregressive, xs::AbstractVector)
    d1 = ar.kernel(collect(ar.prefix))
    TVT = typeof(testvalue(d1))
    EX = eltype(xs)
    AX = (EX <: Number && isconcretetype(EX)) ? promote_type(TVT, EX) : TVT
    R = Base.promote_op(DensityInterface.logdensityof, typeof(d1), AX)
    if R !== Union{} && R <: Real && isconcretetype(R)
        return zero(float(R))
    end
    NT = MeasureBase._logd_numtype(xs)
    return (NT <: Number && isconcretetype(NT)) ? zero(float(NT)) : 0.0
end

function _ar_logdensity(ar::Autoregressive, xs::AbstractVector)
    z = _ar_empty_zero(ar, xs)
    if length(xs) != ar.n
        return oftype(z, -Inf)
    end
    ar.n == 0 && return z
    plen = length(ar.prefix)
    ET = promote_type(eltype(ar.prefix), eltype(xs))
    ctx = Vector{ET}(undef, plen + ar.n)
    !isempty(ar.prefix) && copyto!(ctx, 1, ar.prefix, firstindex(ar.prefix), plen)
    i0 = firstindex(xs)
    x1 = @inbounds xs[i0]
    ℓ1 = DensityInterface.logdensityof(ar.kernel(@view(ctx[1:plen])), x1)
    RT0 = promote_type(typeof(z), typeof(ℓ1))
    ℓ::Any = convert(RT0, ℓ1)
    ctx[plen + 1] = x1
    for off in 2:ar.n
        (isnan(ℓ) || (isinf(ℓ) && signbit(ℓ))) && return ℓ
        xt = @inbounds xs[i0 + off - 1]
        cur_len = plen + off - 1
        ℓ = MeasureBase._add_logdensities(ℓ, DensityInterface.logdensityof(ar.kernel(@view(ctx[1:cur_len])), xt))
        ctx[cur_len + 1] = xt
    end
    return ℓ
end

MeasureBase.logdensity_def(ar::Autoregressive, xs::AbstractVector) = _ar_logdensity(ar, xs)
MeasureBase.logdensity_def(::Autoregressive, x) = _neg_inf(x)
MeasureBase.logdensityof_impl(ar::Autoregressive, xs::AbstractVector) = _ar_logdensity(ar, xs)
MeasureBase.logdensityof_impl(::Autoregressive, x) = _neg_inf(x)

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

function Base.rand(rng::AbstractRNG, ::Type{T}, ar::Autoregressive) where {T}
    FT = T <: AbstractFloat ? T : Float64
    return MeasureBase.rand_impl(MeasureBase.GenContext{FT}(rng), ar)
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

Construct the convexly interpolated transition kernel
`ctx -> λ * k1(ctx) + (1 - λ) * k2(ctx)` using `MeasureBase.SuperpositionMeasure`,
where `λ` is either a constant weight in `[0, 1]` (including `ForwardDiff.Dual`)
or a context-dependent callable `λ(ctx) -> weight`.
"""
function interpolate_kernels(k1, k2, λ::Real)
    (zero(λ) <= λ <= one(λ)) ||
        throw(DomainError(λ, "interpolation weight λ must be in [0, 1]"))
    if !_is_ad_dual(λ)
        iszero(λ) && return ctx -> MeasureBase.asmeasure(k2(ctx))
        isone(λ) && return ctx -> MeasureBase.asmeasure(k1(ctx))
    end
    w1 = _safe_logweight(λ)
    w2 = _safe_log1mweight(λ)
    return ctx -> MeasureBase.superpose((
        weightedmeasure(w1, MeasureBase.asmeasure(k1(ctx))),
        weightedmeasure(w2, MeasureBase.asmeasure(k2(ctx))),
    ))
end

function interpolate_kernels(k1, k2, λ_fn)
    return ctx -> begin
        w = λ_fn(ctx)
        (zero(w) <= w <= one(w)) ||
            throw(DomainError(w, "context weight λ(ctx) must be in [0, 1]"))
        if !_is_ad_dual(w) && iszero(w)
            return MeasureBase.asmeasure(k2(ctx))
        elseif !_is_ad_dual(w) && isone(w)
            return MeasureBase.asmeasure(k1(ctx))
        end
        MeasureBase.superpose((
            weightedmeasure(_safe_logweight(w), MeasureBase.asmeasure(k1(ctx))),
            weightedmeasure(_safe_log1mweight(w), MeasureBase.asmeasure(k2(ctx))),
        ))
    end
end

###############################################################################
# 3. Projective infinite stochastic measures (`InfiniteIID`, `InfiniteGaussianProcess`)

"""
    MemoizedSequence

Lazily sampled, extensionally consistent realization of an [`InfiniteIID`](@ref)
measure. Indexing `seq[i]` draws coordinate `i` on first access and caches it so
repeated queries (`seq[10^9] == seq[10^9]`, or slice queries `seq[indices]`)
always return the same value.
"""
mutable struct MemoizedSequence{M<:AbstractMeasure,C<:MeasureBase.GenContext,V}
    const base::M
    const ctx::C
    const cache::Dict{Int,V}
end

"""
    InfiniteIID(base::AbstractMeasure)

Projective product measure `base^(⊗ ℤ)` specified by Kolmogorov's extension
theorem through its finite-dimensional projections [`project_finite`](@ref).
Sampling returns a persistent lazy [`MemoizedSequence`](@ref). Global
`logdensityof` is intentionally refused because distinct i.i.d. infinite
product measures are mutually singular (`P ⊥ Q`) by Kakutani's theorem and
`ℝ^ℤ` admits no σ-finite translation-invariant Lebesgue/Counting reference
measure; evaluate densities on finite projections
`project_finite(μ, indices).measure` instead.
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

function Base.rand(rng::AbstractRNG, ::Type{T}, inf::InfiniteIID) where {T}
    FT = T <: AbstractFloat ? T : Float64
    return _make_memoized_sequence(MeasureBase.GenContext{FT}(rng), inf)
end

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

Projective Gaussian process specified by its consistent finite-dimensional
`MvNormal` marginals ([`project_finite`](@ref)) at any finite index vector
(stabilized by diagonal `jitter` when `jitter > 0`).
Sampling returns an extensionally consistent callable / indexable
[`MemoizedGPRealization`](@ref) that conditions each newly queried location on
all previously realized locations.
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

Callable and indexable lazy realization of an [`InfiniteGaussianProcess`](@ref).
Evaluating `f(x)` or `f[xs]` draws from the Gaussian conditional given all
previously queried locations (stabilized by diagonal `jitter` when `jitter > 0`)
and caches `(x, f(x))` for extensional consistency.
"""
mutable struct MemoizedGPRealization{GP<:InfiniteGaussianProcess,RNG<:AbstractRNG,T<:AbstractFloat} <: Function
    const gp::GP
    const rng::RNG
    const xs::Vector{T}
    const fs::Vector{T}
end

MeasureBase.insupportof(::InfiniteGaussianProcess, r::MemoizedGPRealization) =
    all(isfinite, r.xs) && all(isfinite, r.fs)
MeasureBase.insupportof(::InfiniteGaussianProcess, _) = false

function _gp_stabilized_cholesky!(K_nn::Matrix{T}, base_jit::T, scale::T) where {T<:AbstractFloat}
    n = size(K_nn, 1)
    jit = max(base_jit, scale * T(16) * eps(T))
    @inbounds for i in 1:n
        K_nn[i, i] += jit
    end
    chol = cholesky(Symmetric(K_nn); check = false)
    LinearAlgebra.issuccess(chol) && return chol
    extra = max(jit, scale * T(16) * eps(T))
    for _ in 1:8
        extra *= T(10)
        @inbounds for i in 1:n
            K_nn[i, i] += extra
        end
        chol = cholesky(Symmetric(K_nn); check = false)
        LinearAlgebra.issuccess(chol) && return chol
    end
    return cholesky(Symmetric(K_nn))
end

function _eval_gp_at!(r::MemoizedGPRealization{GP,RNG,T}, x_raw::Real)::T where {GP,RNG,T}
    isfinite(x_raw) || throw(DomainError(x_raw, "GP query coordinate must be finite"))
    x0 = convert(T, x_raw)
    x = iszero(x0) ? zero(T) : x0
    @inbounds for k in eachindex(r.xs)
        r.xs[k] == x && return r.fs[k]
    end
    m_x = convert(T, r.gp.mean_fn(x))
    k_xx = convert(T, r.gp.kernel_fn(x, x)) + convert(T, r.gp.jitter)
    (isfinite(m_x) && isfinite(k_xx) && k_xx >= -sqrt(eps(T))) ||
        throw(DomainError(k_xx, "GP kernel variance k(x, x) must be finite and nonnegative"))
    z_draw = r.rng isa ConstantRNG ? zero(T) : randn(r.rng, T)
    if isempty(r.xs)
        val = m_x + sqrt(max(zero(T), k_xx)) * z_draw
        push!(r.xs, x)
        push!(r.fs, val)
        return val
    end
    n = length(r.xs)
    K_nn = Matrix{T}(undef, n, n)
    k_nx = Vector{T}(undef, n)
    m_n = Vector{T}(undef, n)
    scale = max(one(T), abs(k_xx))
    @inbounds for i in 1:n
        xi = r.xs[i]
        m_n[i] = convert(T, r.gp.mean_fn(xi))
        k_nx[i] = convert(T, r.gp.kernel_fn(xi, x))
        kii = convert(T, r.gp.kernel_fn(xi, xi))
        K_nn[i, i] = kii
        scale = max(scale, abs(kii))
        for j in 1:(i - 1)
            v = convert(T, r.gp.kernel_fn(xi, r.xs[j]))
            K_nn[i, j] = v
            K_nn[j, i] = v
        end
    end
    chol = _gp_stabilized_cholesky!(K_nn, convert(T, r.gp.jitter), scale)
    α = chol \ (r.fs .- m_n)
    cond_mean = m_x + dot(k_nx, α)
    cond_var = max(zero(T), k_xx - dot(k_nx, chol \ k_nx))
    val = cond_mean + sqrt(cond_var) * z_draw
    push!(r.xs, x)
    push!(r.fs, val)
    return val
end

(r::MemoizedGPRealization)(x::Real) = _eval_gp_at!(r, x)
Base.getindex(r::MemoizedGPRealization, x::Real) = _eval_gp_at!(r, x)
Base.getindex(r::MemoizedGPRealization{GP,RNG,T}, xs::AbstractVector{<:Real}) where {GP,RNG,T} =
    T[_eval_gp_at!(r, x) for x in xs]

function _make_gp_realization(ctx::MeasureBase.GenContext, gp::InfiniteGaussianProcess)
    rng = MeasureBase.get_rng(ctx)
    T = MeasureBase.get_precision(ctx)
    sub_rng = rng isa ConstantRNG ? ConstantRNG() : Random.Xoshiro(rand(rng, UInt64))
    return MemoizedGPRealization(gp, sub_rng, T[], T[])
end

@inline MeasureBase.rand_impl(ctx::MeasureBase.GenContext, gp::InfiniteGaussianProcess) =
    _make_gp_realization(ctx, gp)

function Base.rand(rng::AbstractRNG, ::Type{T}, gp::InfiniteGaussianProcess) where {T}
    FT = T <: AbstractFloat ? T : Float64
    return _make_gp_realization(MeasureBase.GenContext{FT}(rng), gp)
end

MeasureBase.testvalue(::Type{T}, gp::InfiniteGaussianProcess) where {T} =
    _make_gp_realization(MeasureBase.GenContext{T <: AbstractFloat ? T : Float64}(ConstantRNG()), gp)

"""
    project_finite(inf::InfiniteIID, indices::AbstractVector{<:Integer})
    project_finite(gp::InfiniteGaussianProcess, indices::AbstractVector{<:Real})

Project a projective infinite stochastic measure onto the finite ordered set of
distinct coordinates in `indices`, returning `(; distinct_indices, measure, slot_map)`
where `slot_map[t]` gives the coordinate slot in `measure` corresponding to `indices[t]`
(preserving deterministic sharing when indices repeat, e.g. `[1, 37, 1]`).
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
        T0 = float(promote_type(IX, typeof(gp.jitter)))
        return (;
            distinct_indices = distinct,
            measure = MvNormal((μ = T0[], Σ = cholesky(Symmetric(zeros(T0, 0, 0))))),
            slot_map,
        )
    end
    m1 = gp.mean_fn(distinct[1])
    k11 = gp.kernel_fn(distinct[1], distinct[1])
    T = float(promote_type(IX, typeof(m1), typeof(k11), typeof(gp.jitter)))
    μ = T[convert(T, gp.mean_fn(x)) for x in distinct]
    Σ = Matrix{T}(undef, k, k)
    jit = convert(T, gp.jitter)
    @inbounds for i in 1:k
        kii = convert(T, gp.kernel_fn(distinct[i], distinct[i]))
        (isfinite(kii) && kii >= zero(kii)) ||
            throw(DomainError(kii, "GP kernel diagonal k(x, x) must be finite and nonnegative"))
        Σ[i, i] = kii + jit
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
