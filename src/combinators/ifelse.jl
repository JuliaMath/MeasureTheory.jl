struct IfElseMeasure{B,T,F} <: AbstractMeasure
    b::B
    t::T
    f::F
end

@inline function MeasureBase.mspace_flatsize(::Type{<:IfElseMeasure{B,T,F}}) where {B,T,F}
    st = MeasureBase.mspace_flatsize(T)
    sf = MeasureBase.mspace_flatsize(F)
    st isa Tuple && st === sf ? st : MeasureBase.NoMSpaceElementSize{IfElseMeasure{B,T,F}}()
end

@inline function MeasureBase.mspace_ndims(::Type{<:IfElseMeasure{B,T,F}}) where {B,T,F}
    nt = MeasureBase.mspace_ndims(T)
    nf = MeasureBase.mspace_ndims(F)
    nt isa Integer && nt === nf ? nt : MeasureBase.NoMSpaceElementSize{IfElseMeasure{B,T,F}}()
end

@inline function MeasureBase.stream_ndims(::Type{<:IfElseMeasure{B,T,F}}) where {B,T,F}
    nt = MeasureBase.stream_ndims(T)
    nf = MeasureBase.stream_ndims(F)
    nt isa Integer && nt === nf ? nt : MeasureBase.NoMSpaceElementSize{IfElseMeasure{B,T,F}}()
end

@inline function MeasureBase.mspace_flatsize(d::IfElseMeasure)
    st = MeasureBase.mspace_flatsize(d.t)
    sf = MeasureBase.mspace_flatsize(d.f)
    st isa Tuple && st == sf ? st : MeasureBase.NoMSpaceElementSize{typeof(d)}()
end

@inline function MeasureBase.mspace_elsize(d::IfElseMeasure)
    st = MeasureBase.mspace_elsize(d.t)
    sf = MeasureBase.mspace_elsize(d.f)
    st isa Tuple && st == sf ? st : MeasureBase.NoMSpaceElementSize{typeof(d)}()
end

@inline function MeasureBase.proxy(d::IfElseMeasure)
    p = mean(d.b)
    p * d.t + (1 - p) * d.f
end

@inline MeasureBase.basemeasure(μ::IfElseMeasure) = basemeasure(proxy(μ))
@inline MeasureBase.rootmeasure(μ::IfElseMeasure) = rootmeasure(proxy(μ))
@inline MeasureBase.insupportof(μ::IfElseMeasure) = insupportof(proxy(μ))
@inline MeasureBase.insupportof(μ::IfElseMeasure, x) = insupportof(proxy(μ), x)
@inline MeasureBase.getdof(μ::IfElseMeasure) = MeasureBase.getdof(proxy(μ))
@inline MeasureBase.fast_dof(μ::IfElseMeasure) = MeasureBase.fast_dof(proxy(μ))
@inline MeasureBase.localmeasure(μ::IfElseMeasure, x) = MeasureBase.localmeasure(proxy(μ), x)
@inline MeasureBase.transportmeasure(μ::IfElseMeasure, x) = MeasureBase.transportmeasure(proxy(μ), x)
@inline MeasureBase.massof(μ::IfElseMeasure) = massof(proxy(μ))
@inline MeasureBase.massof(μ::IfElseMeasure, s) = massof(proxy(μ), s)
@inline function MeasureBase.massof(μ::IfElseMeasure, s::MeasureBase.IntervalSets.AbstractInterval)
    massof(proxy(μ), s)
end
@inline MeasureBase.smf(μ::IfElseMeasure, x) = smf(proxy(μ), x)
@inline MeasureBase.invsmf(μ::IfElseMeasure, x) = invsmf(proxy(μ), x)
@inline MeasureBase.csmf(μ::IfElseMeasure, x) = MeasureBase.csmf(proxy(μ), x)
@inline MeasureBase.invcsmf(μ::IfElseMeasure, x) = MeasureBase.invcsmf(proxy(μ), x)
@inline MeasureBase.logsmf(μ::IfElseMeasure, x) = MeasureBase.logsmf(proxy(μ), x)
@inline MeasureBase.logcsmf(μ::IfElseMeasure, x) = MeasureBase.logcsmf(proxy(μ), x)
@inline MeasureBase.invlogsmf(μ::IfElseMeasure, x) = MeasureBase.invlogsmf(proxy(μ), x)
@inline MeasureBase.invlogcsmf(μ::IfElseMeasure, x) = MeasureBase.invlogcsmf(proxy(μ), x)
(μ::IfElseMeasure)(s) = proxy(μ)(s)

@inline function _ifelse_branch_logd(w, m, J, r, x)
    ℓm = logdensityof(m, x)
    T = typeof(w + ℓm)
    ℓ = (w == -Inf || ℓm == -Inf) ? T(-Inf) : (w + ℓm)
    J isa MeasureBase.MeasureJoin || return ℓ
    return MeasureBase._rel_to_join(ℓ, MeasureBase._log_djoin(J, r, x))
end

@inline function MeasureBase.logdensity_def(d::IfElseMeasure, x)
    p = mean(d.b)
    rt = rootmeasure(MeasureBase.localmeasure(d.t, x))
    rf = rootmeasure(MeasureBase.localmeasure(d.f, x))
    J = MeasureBase._measure_join((rt, rf))
    ℓt = _ifelse_branch_logd(log(p), d.t, J, rt, x)
    ℓf = _ifelse_branch_logd(log1p(-p), d.f, J, rf, x)
    return LogExpFunctions.logaddexp(ℓt, ℓf)
end

@inline MeasureBase.unsafe_logdensityof(d::IfElseMeasure, x) = logdensity_def(d, x)

@inline function Base.rand(rng::AbstractRNG, ::Type{T}, m::IfElseMeasure) where {T}
    c = rand(rng, T, m.b)
    result = ifelse(c, m.t, m.f)
    rand(rng, T, result)
end

@inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, m::IfElseMeasure)
    T = MeasureBase.get_precision(ctx)
    _convert_realtype(T, rand(MeasureBase.get_rng(ctx), T, m))
end

IfElse.ifelse(b::Bernoulli, t, f) = IfElseMeasure(b, t, f)
