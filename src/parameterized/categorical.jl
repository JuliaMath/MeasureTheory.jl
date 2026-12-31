# Categorical distribution

export Categorical

using FillArrays

@parameterized Categorical(p)

@doc """
    Categorical(p::AbstractVector)
    Categorical(logp = logp)
    Categorical(k::Integer)
    Categorical(sticks::StickSequence)

Categorical distribution over integer indices `1:K` (or `{1, 2, ...}` for a
[`StickSequence`](@ref), returning [`StickBreakingDiscrete`](@ref)):

- `Categorical(p)` / `Categorical(p = p)`: non-negative weight vector `p`
  (normalized automatically)
- `Categorical(logp = logp)`: unnormalized log-probabilities / logits `logp`
- `Categorical(k)`: discrete uniform distribution over `1:k`
- `Categorical(sticks::StickSequence)`: nonparametric discrete distribution
  backed by stick-breaking weights
""" Categorical

@kwstruct Categorical(p)
@kwstruct Categorical(logp)

function Categorical(k::Integer)
    (!(k isa Bool) && k >= 1) ||
        throw(ArgumentError("Categorical requires an integer category count >= 1, got $k"))
    return Categorical((p = Fill(inv(float(k)), Int(k)),))
end

MeasureBase.mspace_flatsize(::Type{<:Categorical}) = ()
MeasureBase.mspace_elsize(::Categorical) = ()
MeasureBase.massof(::Categorical) = static(1.0)
MeasureBase.basemeasure(::Categorical) = CountingBase()

@inline _cat_length(d::Categorical{(:p,)}) = length(d.p)
@inline _cat_length(d::Categorical{(:logp,)}) = length(d.logp)

@inline _cat_eltype(d::Categorical{(:p,)}) = eltype(d.p)
@inline _cat_eltype(d::Categorical{(:logp,)}) = eltype(d.logp)

MeasureBase.testvalue(::Type{T}, d::Categorical{(:p,)}) where {T} =
    isempty(d.p) ? 1 : argmax(d.p)
MeasureBase.testvalue(::Type{T}, d::Categorical{(:logp,)}) where {T} =
    isempty(d.logp) ? 1 : argmax(d.logp)

@inline function _cat_p_valid_and_sum(p::AbstractVector)
    Base.require_one_based_indexing(p)
    K = length(p)
    W = float(eltype(p))
    K == 0 && return (false, zero(W))
    tot = zero(W)
    @inbounds for i in 1:K
        pi = p[i]
        (_isfinite_real(pi) && _primal_val(pi) >= 0) || return (false, zero(W))
        tot += pi
    end
    return (_ispos_real(_primal_val(tot)), tot)
end

@inline function _cat_logp_valid(lp::AbstractVector)
    Base.require_one_based_indexing(lp)
    isempty(lp) && return false
    any(isnan, lp) && return false
    any(v -> isinf(_primal_val(v)) && !signbit(_primal_val(v)), lp) && return false
    return isfinite(_primal_val(LogExpFunctions.logsumexp(lp)))
end

@inline function MeasureBase.insupportof(d::Categorical{(:p,)}, x)
    K = length(d.p)
    (ok, _) = _cat_p_valid_and_sum(d.p)
    return ok && !(x isa Bool) && x isa Real && isfinite(x) && isinteger(x) && 1 <= x <= K
end

@inline function MeasureBase.insupportof(d::Categorical{(:logp,)}, x)
    K = length(d.logp)
    return _cat_logp_valid(d.logp) && !(x isa Bool) && x isa Real && isfinite(x) && isinteger(x) && 1 <= x <= K
end

@inline function _cat_safe_index(x, K::Int)
    if x isa Real && isfinite(x)
        x <= 1 && return 1
        x >= K && return K
        return trunc(Int, x)
    end
    return 1
end

@inline _cat_in_range(x, K::Int) = x isa Real && !(x isa Bool) && isinteger(x) && 1 <= x <= K

# The generic method validates and sums the weights twice: for the support, and for the density
@inline function MeasureBase.logdensityof_impl(d::Categorical{(:p,)}, x)
    (ok, tot) = _cat_p_valid_and_sum(d.p)
    neginf = oftype(zero(promote_type(typeof(tot), MeasureBase._logd_numtype(x))), -Inf)
    (ok && _cat_in_range(x, length(d.p))) || return neginf
    pj = @inbounds d.p[trunc(Int, x)]
    return _primal_val(pj) > 0 ? oftype(neginf, log(pj) - log(tot)) : neginf
end

@inline function MeasureBase.logdensityof_impl(d::Categorical{(:logp,)}, x)
    lp = d.logp
    Base.require_one_based_indexing(lp)
    neginf = oftype(zero(promote_type(float(eltype(lp)), MeasureBase._logd_numtype(x))), -Inf)
    _cat_in_range(x, length(lp)) || return neginf
    # `logsumexp` is finite exactly when no entry is NaN or +Inf and some entry is finite
    lse = LogExpFunctions.logsumexp(lp)
    isfinite(_primal_val(lse)) || return neginf
    v = @inbounds lp[trunc(Int, x)]
    return isfinite(_primal_val(v)) ? oftype(neginf, v - lse) : neginf
end

@inline function MeasureBase.logdensity_def(d::Categorical{(:p,)}, x)
    p = d.p
    (ok, tot) = _cat_p_valid_and_sum(p)
    T = float(typeof(tot))
    !ok && return oftype(zero(T), -Inf)
    idx = _cat_safe_index(x, length(p))
    pj = @inbounds p[idx]
    _primal_val(pj) <= 0 && return oftype(zero(T), -Inf)
    return log(pj) - log(tot)
end

function MeasureBase.batched_logdensity_def(d::Categorical{(:p,)}, X::AbstractArray)
    p = d.p
    if !MeasureBase._is_host_array(X)
        return MeasureBase._default_batched_kernel(MeasureBase.logdensity_def, d, X, static(0))
    end
    (ok, tot) = _cat_p_valid_and_sum(p)
    T = float(promote_type(typeof(tot), MeasureBase._logd_numtype(X)))
    if !ok
        out = similar(X, T)
        fill!(out, oftype(zero(T), -Inf))
        return out
    end
    K = length(p)
    ltot = log(tot)
    # capture a value of type `T` rather than `T` itself, which would defeat inference before Julia 1.11
    neginf = oftype(zero(T), -Inf)
    return map(X) do x
        pj = @inbounds p[_cat_safe_index(x, K)]
        _primal_val(pj) > 0 ? oftype(neginf, log(pj) - ltot) : neginf
    end
end

@inline function MeasureBase.logdensity_def(d::Categorical{(:logp,)}, x)
    lp = d.logp
    Base.require_one_based_indexing(lp)
    K = length(lp)
    K == 0 && return oftype(zero(float(eltype(lp))), -Inf)
    idx = _cat_safe_index(x, K)
    lse = LogExpFunctions.logsumexp(lp)
    v = @inbounds lp[idx]
    (!isfinite(lse) || !isfinite(v)) && return oftype(v - lse, -Inf)
    return v - lse
end

function MeasureBase.batched_logdensity_def(d::Categorical{(:logp,)}, X::AbstractArray)
    lp = d.logp
    Base.require_one_based_indexing(lp)
    if !MeasureBase._is_host_array(X)
        return MeasureBase._default_batched_kernel(MeasureBase.logdensity_def, d, X, static(0))
    end
    K = length(lp)
    T = float(promote_type(eltype(lp), MeasureBase._logd_numtype(X)))
    if K == 0
        out = similar(X, T)
        fill!(out, oftype(zero(T), -Inf))
        return out
    end
    lse = LogExpFunctions.logsumexp(lp)
    if !isfinite(lse)
        out = similar(X, T)
        fill!(out, oftype(zero(T), -Inf))
        return out
    end
    neginf = oftype(zero(T), -Inf)
    return map(X) do x
        v = @inbounds lp[_cat_safe_index(x, K)]
        isfinite(v) ? oftype(neginf, v - lse) : neginf
    end
end

function _categorical_validate_p(p::AbstractVector)
    Base.require_one_based_indexing(p)
    K = length(p)
    K > 0 || throw(ArgumentError("Categorical requires a non-empty probability vector"))
    W = float(eltype(p))
    tot = zero(W)
    first_pos = 0
    last_pos = K
    @inbounds for i in 1:K
        pi = p[i]
        (isfinite(pi) && pi >= zero(pi)) ||
            throw(DomainError(pi, "Categorical probabilities must be finite and nonnegative"))
        if pi > zero(pi)
            first_pos == 0 && (first_pos = i)
            last_pos = i
        end
        tot += pi
    end
    (first_pos > 0 && isfinite(tot) && tot > zero(tot)) ||
        throw(DomainError(tot, "Categorical probabilities must have finite positive sum"))
    return tot, first_pos, last_pos
end

function _categorical_draw_p(rng::AbstractRNG, p::AbstractVector)
    tot, first_pos, last_pos = _categorical_validate_p(p)
    rng isa ConstantRNG && return argmax(p)
    W = typeof(tot)
    FT = W <: AbstractFloat ? W : Float64
    u = rand(rng, FT) * tot
    cum = zero(W)
    @inbounds for i in first_pos:last_pos
        pi = p[i]
        if pi > zero(pi)
            cum += pi
            u < cum && return i
        end
    end
    return last_pos
end

function _categorical_norm_probs(d::Categorical{(:p,)})
    p = d.p
    tot, first_pos, last_pos = _categorical_validate_p(p)
    return p, tot, first_pos, last_pos
end

function _categorical_norm_probs(d::Categorical{(:logp,)})
    lp = d.logp
    Base.require_one_based_indexing(lp)
    K = length(lp)
    K > 0 || throw(ArgumentError("Categorical requires a non-empty logp vector"))
    any(isnan, lp) && throw(DomainError(lp, "Categorical logp cannot contain NaN"))
    any(v -> isinf(v) && !signbit(v), lp) &&
        throw(DomainError(lp, "Categorical logp cannot contain +Inf"))
    lse = LogExpFunctions.logsumexp(lp)
    isfinite(lse) || throw(DomainError(lp, "Categorical logp cannot be all -Inf"))
    p = [exp(v - lse) for v in lp]
    tot, first_pos, last_pos = _categorical_validate_p(p)
    return p, tot, first_pos, last_pos
end

Base.rand(rng::AbstractRNG, ::Type, d::Categorical{(:p,)}) = _categorical_draw_p(rng, d.p)

function Base.rand(rng::AbstractRNG, ::Type, d::Categorical{(:logp,)})
    p, _, _, _ = _categorical_norm_probs(d)
    rng isa ConstantRNG && return argmax(d.logp)
    return _categorical_draw_p(rng, p)
end

function MeasureBase.batched_rand_impl(
    ctx::MeasureBase.GenContext,
    d::Categorical,
    sz::MeasureBase.SizeLike,
)
    MeasureBase._on_host(ctx) || return MeasureBase._rand_default(ctx, d, sz)
    rng = MeasureBase.get_rng(ctx)
    sz_ns = MeasureBase.asnonstatic(sz)
    p_vec, tot, first_pos, last_pos = _categorical_norm_probs(d)
    if rng isa ConstantRNG
        return MeasureBase._const_batch(ctx, testvalue(Int, d), sz)
    end
    sz_ns === () && return _categorical_draw_p(rng, p_vec)
    out = Array{Int}(undef, sz_ns...)
    isempty(out) && return out
    W = typeof(tot)
    FT = W <: AbstractFloat ? W : Float64
    K = length(p_vec)
    cums = Vector{W}(undef, K)
    acc = zero(W)
    @inbounds for i in 1:K
        pi = p_vec[i]
        if pi > zero(pi)
            acc += pi
        end
        cums[i] = acc
    end
    @inbounds for idx in eachindex(out)
        u = rand(rng, FT) * tot
        i = searchsortedfirst(cums, u)
        if i < first_pos
            i = first_pos
        end
        while i < last_pos && (cums[i] <= u || p_vec[i] <= zero(p_vec[i]))
            i += 1
        end
        out[idx] = min(i, last_pos)
    end
    return out
end

function MeasureBase.smf(d::Categorical, x::Real)
    T = float(promote_type(_cat_eltype(d), typeof(x)))
    isnan(x) && return convert(T, NaN)
    K = _cat_length(d)
    (K == 0 || x < 1) && return zero(T)
    p, tot, first_pos, last_pos = _categorical_norm_probs(d)
    x < first_pos && return zero(T)
    x >= last_pos && return one(T)
    k = trunc(Int, floor(x))
    acc = zero(T)
    @inbounds for i in first_pos:k
        pi = p[i]
        if pi > zero(pi)
            acc += pi
        end
    end
    return clamp(convert(T, acc / tot), zero(T), one(T))
end

function MeasureBase.smf(d::Categorical, x::Real, y::Real)
    T = float(promote_type(_cat_eltype(d), typeof(x), typeof(y)))
    (isnan(x) || isnan(y)) && return convert(T, NaN)
    K = _cat_length(d)
    K == 0 && return zero(T)
    p, tot, first_pos, last_pos = _categorical_norm_probs(d)
    kx = x < 1 ? 0 : (x >= K ? K : trunc(Int, floor(x)))
    ky = y < 1 ? 0 : (y >= K ? K : trunc(Int, floor(y)))
    kx == ky && return zero(T)
    if kx > ky
        return -MeasureBase.smf(d, y, x)
    end
    (kx < first_pos && ky >= last_pos) && return one(T)
    lo = max(kx + 1, first_pos)
    hi = min(ky, last_pos)
    lo > hi && return zero(T)
    acc = zero(T)
    @inbounds for i in lo:hi
        pi = p[i]
        if pi > zero(pi)
            acc += pi
        end
    end
    return clamp(convert(T, acc / tot), zero(T), one(T))
end

function MeasureBase.invsmf(d::Categorical, q::Real)
    isnan(q) && return NaN
    p, tot, first_pos, last_pos = _categorical_norm_probs(d)
    q <= zero(q) && return first_pos
    q >= one(q) && return last_pos
    T = float(promote_type(eltype(p), typeof(q)))
    target = clamp(convert(T, q), zero(T), one(T))
    acc = zero(T)
    @inbounds for i in first_pos:last_pos
        pi = p[i]
        if pi > zero(pi)
            acc += pi
            Fi = i == last_pos ? one(T) : clamp(convert(T, acc / tot), zero(T), one(T))
            Fi >= target && return i
        end
    end
    return last_pos
end

@inline function _cat_prev_pos(p, idx::Int, first_pos::Int)
    @inbounds for j in idx:-1:first_pos
        p[j] > zero(p[j]) && return j
    end
    return first_pos
end

function MeasureBase.invsmf(d::Categorical, a::Real, Δq::Real)
    (isnan(a) || isnan(Δq)) && return NaN
    p, tot, first_pos, last_pos = _categorical_norm_probs(d)
    K = length(p)
    ka = a < 1 ? 0 : (a >= K ? K : trunc(Int, floor(a)))
    if iszero(Δq)
        ka <= first_pos && return first_pos
        return _cat_prev_pos(p, min(ka, last_pos), first_pos)
    end
    T = float(promote_type(eltype(p), typeof(a), typeof(Δq)))
    if Δq > zero(Δq)
        ka >= last_pos && return last_pos
        dq = convert(T, Δq)
        acc = zero(T)
        start_i = max(ka + 1, first_pos)
        @inbounds for i in start_i:last_pos
            pi = p[i]
            if pi > zero(pi)
                acc += pi
                step_mass = (ka < first_pos && i == last_pos) ? one(T) :
                            clamp(convert(T, acc / tot), zero(T), one(T))
                step_mass >= dq && return i
            end
        end
        return last_pos
    else
        ka < first_pos && return first_pos
        mdq = -convert(T, Δq)
        acc = zero(T)
        start_j = min(ka, last_pos)
        @inbounds for j in start_j:-1:first_pos
            pj = p[j]
            if pj > zero(pj)
                acc += pj
                drop = (ka >= last_pos && j == first_pos) ? one(T) :
                       clamp(convert(T, acc / tot), zero(T), one(T))
                if drop > mdq
                    return j
                elseif drop == mdq
                    return j == first_pos ? first_pos : _cat_prev_pos(p, j - 1, first_pos)
                end
            end
        end
        return first_pos
    end
end
