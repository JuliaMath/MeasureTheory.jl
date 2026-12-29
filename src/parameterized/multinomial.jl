# Multinomial distribution

export Multinomial

@parameterized Multinomial(n, p)

MeasureBase.mspace_ndims(::Type{<:Multinomial}) = 1
MeasureBase.mspace_flatsize(d::Multinomial{(:n, :p)}) = (length(d.p),)
MeasureBase.mspace_elsize(d::Multinomial{(:n, :p)}) = (length(d.p),)
MeasureBase.massof(::Multinomial) = static(1.0)

MeasureBase.basemeasure(d::Multinomial{(:n, :p)}) = Counting()^length(d.p)

@inline function MeasureBase.insupportof(d::Multinomial{(:n, :p)}, x)
    x isa AbstractVector || return false
    length(x) == length(d.p) || return false
    all(_isnonneg_int, x) || return false
    sum(x) == d.n || return false
    return true
end

@kwstruct Multinomial(n, p)

@inline function MeasureBase.logdensity_def(d::Multinomial{(:n, :p)}, x)
    p = d.p
    s = float(loggamma(d.n + 1))
    @inbounds for j in Base.OneTo(min(length(x), length(p)))
        xj = _nonneg(x[j])
        s += _xlogy(xj, p[j]) - loggamma(xj + 1)
    end
    return s
end

function Base.rand(rng::AbstractRNG, T::Type, μ::Multinomial)
    _dist_rand(rng, T, Dists.Multinomial(μ.n, μ.p))
end

MeasureBase.proxy(d::Multinomial{(:n, :p)}) = Dists.Multinomial(d.n, d.p)

function MeasureBase.testvalue(::Type{T}, d::Multinomial{(:n, :p)}) where {T}
    n = d.n
    l = length(d.p)
    q, r = divrem(n, l)
    x = fill(q, l)
    x[1] += r
    return x
end
