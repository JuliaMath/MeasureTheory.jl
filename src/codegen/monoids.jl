# Typed commutative/associative monoids & mergeable single-pass accumulators:
# - Elementary monoids: `SumMonoid`, `ProdMonoid`, `MaxMonoid`, `MinMonoid`, `LogSumExpMonoid`, `AllTrueMonoid`
# - Numerically stable centered-moment monoids: `WelfordMonoid` (Chan 1979), `WelfordCovMonoid`
# - Transcendental-free IEEE bit-decomposed sum-of-logs: `SumLogMonoid` (512-chunk `significand`/`exponent`)
# - Single-pass fused product & support-guarded monoids: `ProductMonoid`, `GuardedProductMonoid`

abstract type AbstractMonoid end

struct SumMonoid <: AbstractMonoid end
struct ProdMonoid <: AbstractMonoid end
struct MaxMonoid <: AbstractMonoid end
struct MinMonoid <: AbstractMonoid end
struct LogSumExpMonoid <: AbstractMonoid end
struct AllTrueMonoid <: AbstractMonoid end
struct WelfordMonoid <: AbstractMonoid end
struct WelfordCovMonoid <: AbstractMonoid end
struct SumLogMonoid <: AbstractMonoid end

struct ProductMonoid{M<:Tuple{Vararg{AbstractMonoid}}} <: AbstractMonoid
    monoids::M
end
ProductMonoid(ms::AbstractVector{<:AbstractMonoid}) = ProductMonoid(Tuple(ms))

"""
    GuardedProductMonoid(monoids::Tuple{Vararg{AbstractMonoid}})

Single-pass product reduction guarded by a leading boolean support predicate
`(pred_i, v₁_i, …, vₖ_i)`. On each element, `pred_i` is checked **before** any
`vⱼ_i` is accumulated; if `!pred_i`, the loop short-circuits immediately with
`(false, ...)` so out-of-support data never triggers `DomainError` (e.g. `log(-1.0)`).
"""
struct GuardedProductMonoid{M<:Tuple{Vararg{AbstractMonoid}}} <: AbstractMonoid
    monoids::M
end
GuardedProductMonoid(ms::AbstractVector{<:AbstractMonoid}) = GuardedProductMonoid(Tuple(ms))

Base.:(==)(a::ProductMonoid, b::ProductMonoid) = a.monoids == b.monoids
Base.isequal(a::ProductMonoid, b::ProductMonoid) = a == b
Base.hash(m::ProductMonoid, h::UInt) = hash(m.monoids, xor(h, 0x50726f644d % UInt))

Base.:(==)(a::GuardedProductMonoid, b::GuardedProductMonoid) = a.monoids == b.monoids
Base.isequal(a::GuardedProductMonoid, b::GuardedProductMonoid) = a == b
Base.hash(m::GuardedProductMonoid, h::UInt) = hash(m.monoids, xor(h, 0x4750726f64 % UInt))

###############################################################################
# Accumulator protocol (`monoid_empty`, `monoid_embed`, `monoid_step`, `monoid_combine`, `monoid_finalize`)

@inline monoid_empty(::SumMonoid) = 0.0
@inline monoid_embed(::SumMonoid, x) = x
@inline monoid_step(::SumMonoid, acc, x) = acc + x
@inline monoid_combine(::SumMonoid, a, b) = a + b
@inline monoid_finalize(::SumMonoid, acc) = acc

@inline monoid_empty(::ProdMonoid) = 1.0
@inline monoid_embed(::ProdMonoid, x) = x
@inline monoid_step(::ProdMonoid, acc, x) = acc * x
@inline monoid_combine(::ProdMonoid, a, b) = a * b
@inline monoid_finalize(::ProdMonoid, acc) = acc

@inline monoid_empty(::MaxMonoid) = -Inf
@inline monoid_embed(::MaxMonoid, x) = x
@inline monoid_step(::MaxMonoid, acc, x) = max(acc, x)
@inline monoid_combine(::MaxMonoid, a, b) = max(a, b)
@inline monoid_finalize(::MaxMonoid, acc) = acc

@inline monoid_empty(::MinMonoid) = Inf
@inline monoid_embed(::MinMonoid, x) = x
@inline monoid_step(::MinMonoid, acc, x) = min(acc, x)
@inline monoid_combine(::MinMonoid, a, b) = min(a, b)
@inline monoid_finalize(::MinMonoid, acc) = acc

@inline monoid_empty(::AllTrueMonoid) = true
@inline monoid_embed(::AllTrueMonoid, x) = Bool(x)
@inline monoid_step(::AllTrueMonoid, acc::Bool, x) = acc & Bool(x)
@inline monoid_combine(::AllTrueMonoid, a::Bool, b::Bool) = a & b
@inline monoid_finalize(::AllTrueMonoid, acc::Bool) = acc

# Streaming mergeable online log-sum-exp accumulator `(max_val, sum_exp_shifted)`:
# Calls `log` only ONCE at `monoid_finalize` instead of `log1pexp` on every element!
@inline monoid_empty(::LogSumExpMonoid) = (-Inf, 0.0)
@inline function monoid_embed(::LogSumExpMonoid, x)
    xf = float(x)
    return isinf(xf) && xf < 0 ? (xf, zero(xf)) : (xf, one(xf))
end
@inline function monoid_step(::LogSumExpMonoid, acc::Tuple{Any,Any}, x)
    m, s = acc
    xf = float(x)
    if isinf(xf) && xf < 0
        return (oftype(xf, m), oftype(xf, s))
    elseif isinf(m) && m < 0
        return (xf, one(xf))
    elseif xf <= m
        return (oftype(xf, m), s + exp(xf - m))
    else
        return (xf, s * exp(m - xf) + one(xf))
    end
end
@inline function monoid_combine(::LogSumExpMonoid, a::Tuple{Any,Any}, b::Tuple{Any,Any})
    mA, sA = a
    mB, sB = b
    (isinf(mB) && mB < 0) && return a
    (isinf(mA) && mA < 0) && return b
    if mA >= mB
        return (mA, sA + sB * exp(mB - mA))
    else
        return (mB, sA * exp(mA - mB) + sB)
    end
end
@inline function monoid_finalize(::LogSumExpMonoid, acc::Tuple{Any,Any})
    m, s = acc
    iszero(s) && return m
    return m + log(s)
end

# Welford / Chan (1979) mergeable centered second-moment monoid `(n::Int, mean, M2)`
@inline monoid_empty(::WelfordMonoid) = (0, 0.0, 0.0)
@inline function monoid_embed(::WelfordMonoid, x)
    xf = float(x)
    return (1, xf, zero(xf))
end
@inline function monoid_step(::WelfordMonoid, acc::Tuple{Int,Any,Any}, x)
    n, μ, m2 = acc
    xf = float(x)
    n == 0 && return (1, xf, zero(xf))
    n1 = n + 1
    δ = xf - μ
    μ1 = μ + δ / n1
    m2_1 = m2 + δ * (xf - μ1)
    return (n1, μ1, m2_1)
end
@inline function monoid_combine(::WelfordMonoid, a::Tuple{Int,Any,Any}, b::Tuple{Int,Any,Any})
    nA, μA, m2A = a
    nB, μB, m2B = b
    nA == 0 && return b
    nB == 0 && return a
    n = nA + nB
    δ = μB - μA
    μ = μA + δ * (nB / n)
    m2 = m2A + m2B + (δ * δ) * ((nA * nB) / n)
    return (n, μ, m2)
end
@inline monoid_finalize(::WelfordMonoid, acc::Tuple{Int,Any,Any}) = acc

# Bivariate Welford / Chan covariance monoid `(n::Int, mx, my, Mxx, Myy, Cxy)`
@inline monoid_empty(::WelfordCovMonoid) = (0, 0.0, 0.0, 0.0, 0.0, 0.0)
@inline function monoid_embed(::WelfordCovMonoid, xy::Tuple{Any,Any})
    xf, yf = float(xy[1]), float(xy[2])
    z = zero(xf + yf)
    return (1, oftype(z, xf), oftype(z, yf), z, z, z)
end
@inline function monoid_step(::WelfordCovMonoid, acc::Tuple{Int,Any,Any,Any,Any,Any}, xy::Tuple{Any,Any})
    n, mx, my, mxx, myy, cxy = acc
    xf, yf = float(xy[1]), float(xy[2])
    if n == 0
        z = zero(xf + yf)
        return (1, oftype(z, xf), oftype(z, yf), z, z, z)
    end
    n1 = n + 1
    δx = xf - mx
    mx1 = mx + δx / n1
    δy = yf - my
    my1 = my + δy / n1
    mxx1 = mxx + δx * (xf - mx1)
    myy1 = myy + δy * (yf - my1)
    cxy1 = cxy + δx * (yf - my1)
    return (n1, mx1, my1, mxx1, myy1, cxy1)
end
@inline function monoid_combine(
    ::WelfordCovMonoid,
    a::Tuple{Int,Any,Any,Any,Any,Any},
    b::Tuple{Int,Any,Any,Any,Any,Any},
)
    nA, mxA, myA, mxxA, myyA, cxyA = a
    nB, mxB, myB, mxxB, myyB, cxyB = b
    nA == 0 && return b
    nB == 0 && return a
    n = nA + nB
    δx = mxB - mxA
    δy = myB - myA
    w = (nA * nB) / n
    mx = mxA + δx * (nB / n)
    my = myA + δy * (nB / n)
    mxx = mxxA + mxxB + (δx * δx) * w
    myy = myyA + myyB + (δy * δy) * w
    cxy = cxyA + cxyB + (δx * δy) * w
    return (n, mx, my, mxx, myy, cxy)
end
@inline monoid_finalize(::WelfordCovMonoid, acc::Tuple{Int,Any,Any,Any,Any,Any}) = acc

###############################################################################
# `SumLogMonoid`: IEEE `significand` / `exponent` bit-decomposition with 512-chunk
# renormalization (`∑ᵢ log(aᵢ * 2^bᵢ) = log(∏ᵢ aᵢ) + log(2) * ∑ᵢ bᵢ`, 1 single `log`!)

# Extension hooks specialized by `MeasureTheoryForwardDiffExt` for `ForwardDiff.Dual`
_is_first_order_ieee_dual(_) = false
_dual_primal(x) = x
_dual_partials(_) = nothing
_dual_reconstruct(_, primal, _) = primal

# Accumulator tuple for general `SumLogMonoid` combine/step:
# `(mantissa::Float64_or_T, exp2::Int64, special_state::Int8, aux_partials)`
# `special_state`: 0 = normal positive, 1 = saw zero (-Inf), 2 = saw NaN, -1 = fallback generic sum
@inline monoid_empty(::SumLogMonoid) = (1.0, Int64(0), Int8(0), nothing)

@inline function _normalize_mantissa_pair(m::T, e::Int64) where {T<:Base.IEEEFloat}
    return (significand(m), e + Int64(exponent(m)))
end

@inline function monoid_embed(::SumLogMonoid, x)
    if x isa Base.IEEEFloat
        isnan(x) && return (x, Int64(0), Int8(2), nothing)
        iszero(x) && return (one(x), Int64(0), Int8(1), nothing)
        x < 0 && throw(DomainError(x, "SumLogMonoid requires positive arguments"))
        isinf(x) && return (x, Int64(0), Int8(2), nothing)
        return (significand(x), Int64(exponent(x)), Int8(0), nothing)
    elseif x isa Real && !(x isa SymTerm) && Meta.isexpr(typeof(x), :nothing) == false && !_is_first_order_ieee_dual(x)
        # Integer / Rational -> promote to Float64 IEEE representation
        if x isa Union{Integer,Rational}
            return monoid_embed(SumLogMonoid(), Float64(x))
        end
        return (log(x), Int64(0), Int8(-1), nothing)
    elseif _is_first_order_ieee_dual(x)
        v = _dual_primal(x)
        Δ = _dual_partials(x)
        isnan(v) && return (v, Int64(0), Int8(2), Δ / v)
        iszero(v) && return (one(v), Int64(0), Int8(1), Δ / v)
        v < 0 && throw(DomainError(v, "SumLogMonoid requires positive arguments"))
        return (significand(v), Int64(exponent(v)), Int8(0), (Δ / v, typeof(x)))
    else
        return (log(x), Int64(0), Int8(-1), nothing)
    end
end

@inline function monoid_combine(::SumLogMonoid, a::Tuple{Any,Int64,Int8,Any}, b::Tuple{Any,Int64,Int8,Any})
    mA, eA, stA, pA = a
    mB, eB, stB, pB = b
    if stA == Int8(-1) || stB == Int8(-1)
        valA = stA == Int8(-1) ? mA : monoid_finalize(SumLogMonoid(), a)
        valB = stB == Int8(-1) ? mB : monoid_finalize(SumLogMonoid(), b)
        return (valA + valB, Int64(0), Int8(-1), nothing)
    end
    p_comb = if pA === nothing
        pB
    elseif pB === nothing
        pA
    else
        (pA[1] + pB[1], pA[2])
    end
    stA == Int8(2) && return (mA, Int64(0), Int8(2), p_comb)
    stB == Int8(2) && return (mB, Int64(0), Int8(2), p_comb)
    (stA == Int8(1) || stB == Int8(1)) && return (one(promote_type(typeof(mA), typeof(mB))), Int64(0), Int8(1), p_comb)
    prod_m = mA * mB # in [1, 4) since mA, mB in [1, 2)
    nm, ne = _normalize_mantissa_pair(prod_m, eA + eB)
    return (nm, ne, Int8(0), p_comb)
end

@inline monoid_step(m::SumLogMonoid, acc, x) = monoid_combine(m, acc, monoid_embed(m, x))

@inline function monoid_finalize(::SumLogMonoid, acc::Tuple{Any,Int64,Int8,Any})
    m, e, st, p = acc
    st == Int8(-1) && return m
    primal = if st == Int8(2)
        log(m)
    elseif st == Int8(1)
        oftype(float(m), -Inf)
    else
        log(m) + e * log(oftype(float(m), 2))
    end
    p === nothing && return primal
    return _dual_reconstruct(p[2], primal, p[1])
end

# Dedicated fast-path 512-chunk loop for standalone `SumLogMonoid` over `AbstractArray{T}` / ranges!
function reduce_sumlog_fast(f, domain)
    it = iterate(domain)
    it === nothing && return 0.0
    i1, state = it
    x1 = f(i1)
    if x1 isa Union{Integer,Rational}
        x1 = Float64(x1)
    end
    if x1 isa Base.IEEEFloat
        T = typeof(x1)
        isnan(x1) && return x1
        x1 < 0 && throw(DomainError(x1, "SumLogMonoid requires positive arguments"))
        saw_zero = iszero(x1)
        saw_inf = isinf(x1)
        prod_ai = (saw_zero || saw_inf) ? one(T) : significand(x1)
        sum_bi = (saw_zero || saw_inf) ? Int64(0) : Int64(exponent(x1))
        chunk = 1
        next_it = iterate(domain, state)
        while next_it !== nothing
            idx, state = next_it
            xi = T(f(idx))
            isnan(xi) && return xi
            xi < 0 && throw(DomainError(xi, "SumLogMonoid requires positive arguments"))
            if iszero(xi)
                saw_zero = true
            elseif isinf(xi)
                saw_inf = true
            elseif !saw_zero && !saw_inf
                prod_ai *= significand(xi)
                sum_bi += Int64(exponent(xi))
                chunk += 1
                if chunk == 512
                    sum_bi += Int64(exponent(prod_ai))
                    prod_ai = significand(prod_ai)
                    chunk = 0
                end
            end
            next_it = iterate(domain, state)
        end
        (saw_zero && saw_inf) && return T(NaN)
        saw_zero && return T(-Inf)
        saw_inf && return T(Inf)
        return log(prod_ai) + sum_bi * log(T(2))
    elseif _is_first_order_ieee_dual(x1)
        acc = monoid_embed(SumLogMonoid(), x1)
        next_it = iterate(domain, state)
        while next_it !== nothing
            idx, state = next_it
            acc = monoid_step(SumLogMonoid(), acc, f(idx))
            next_it = iterate(domain, state)
        end
        return monoid_finalize(SumLogMonoid(), acc)
    else
        acc_g = log(x1)
        next_it = iterate(domain, state)
        while next_it !== nothing
            idx, state = next_it
            acc_g = acc_g + log(f(idx))
            next_it = iterate(domain, state)
        end
        return acc_g
    end
end

###############################################################################
# `ProductMonoid` & `GuardedProductMonoid`: single-pass fused loop accumulators

@inline monoid_empty(pm::ProductMonoid) = map(monoid_empty, pm.monoids)
@inline monoid_embed(pm::ProductMonoid, xs::Tuple) = map(monoid_embed, pm.monoids, xs)
@inline monoid_step(pm::ProductMonoid, accs::Tuple, xs::Tuple) = map(monoid_step, pm.monoids, accs, xs)
@inline monoid_combine(pm::ProductMonoid, a::Tuple, b::Tuple) = map(monoid_combine, pm.monoids, a, b)
@inline monoid_finalize(pm::ProductMonoid, accs::Tuple) = map(monoid_finalize, pm.monoids, accs)

@inline monoid_empty(gm::GuardedProductMonoid) = (true, map(monoid_empty, gm.monoids)...)
@inline function monoid_finalize(gm::GuardedProductMonoid, acc::Tuple)
    ok = acc[1]::Bool
    ok || return (false, map(monoid_empty, gm.monoids)...)
    rest = Base.tail(acc)
    return (true, map(monoid_finalize, gm.monoids, rest)...)
end

"""
    execute_monoid_reduction(monoid::AbstractMonoid, domain, body_fn)

Execute a single-pass reduction of `body_fn` over `domain` under `monoid`.
"""
function execute_monoid_reduction(::SumLogMonoid, domain, body_fn)
    return reduce_sumlog_fast(body_fn, domain)
end

function execute_monoid_reduction(::AllTrueMonoid, domain, body_fn)
    for idx in domain
        Bool(body_fn(idx)) || return false
    end
    return true
end

function execute_monoid_reduction(gm::GuardedProductMonoid, domain, guard_and_body_fn)
    # `guard_and_body_fn` is either a `(guard_fn, body_tuple_fn)` pair (so `body_tuple_fn`
    # is NOT evaluated when `!guard_fn(idx)`!) or a callable returning `(ok, v1, ..., vk)`.
    accs = map(monoid_empty, gm.monoids)
    first_iter = true
    if guard_and_body_fn isa Tuple{Any,Any}
        guard_fn, body_fn = guard_and_body_fn
        for idx in domain
            if !Bool(guard_fn(idx))
                return (false, map(monoid_empty, gm.monoids)...)
            end
            vals = body_fn(idx)
            accs = first_iter ? map(monoid_embed, gm.monoids, vals) : map(monoid_step, gm.monoids, accs, vals)
            first_iter = false
        end
    else
        for idx in domain
            tup = guard_and_body_fn(idx)
            if !Bool(tup[1])
                return (false, map(monoid_empty, gm.monoids)...)
            end
            vals = Base.tail(tup)
            accs = first_iter ? map(monoid_embed, gm.monoids, vals) : map(monoid_step, gm.monoids, accs, vals)
            first_iter = false
        end
    end
    return (true, map(monoid_finalize, gm.monoids, accs)...)
end

function execute_monoid_reduction(monoid::AbstractMonoid, domain, body_fn)
    it = iterate(domain)
    it === nothing && return monoid_finalize(monoid, monoid_empty(monoid))
    i1, state = it
    acc = monoid_embed(monoid, body_fn(i1))
    next_it = iterate(domain, state)
    while next_it !== nothing
        idx, state = next_it
        acc = monoid_step(monoid, acc, body_fn(idx))
        next_it = iterate(domain, state)
    end
    return monoid_finalize(monoid, acc)
end
