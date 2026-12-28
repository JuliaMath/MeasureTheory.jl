struct IfElseMeasure{B,T,F} <: AbstractMeasure
    b::B
    t::T
    f::F
end

function MeasureBase.mspace_flatsize(::Type{IfElseMeasure{B,T,F}}) where {B,T,F}
    st = MeasureBase.mspace_flatsize(T)
    sf = MeasureBase.mspace_flatsize(F)
    st === sf ? st : MeasureBase.NoMSpaceElementSize{IfElseMeasure{B,T,F}}()
end

function proxy(d::IfElseMeasure)
    p = mean(d.b)
    p * d.t + (1 - p) * d.f
end

@useproxy IfElseMeasure

@inline function Base.rand(rng::AbstractRNG, ::Type{T}, m::IfElseMeasure) where {T}
    c = rand(rng, T, m.b)
    result = ifelse(c, m.t, m.f)
    rand(rng, T, result)
end

@inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, m::IfElseMeasure)
    rand(MeasureBase.get_rng(ctx), MeasureBase.get_precision(ctx), m)
end

IfElse.ifelse(b::Bernoulli, t, f) = IfElseMeasure(b, t, f)
