# Measures, kernels, and questions about them as symbolic terms.

"Supertype of the terms defined here. They stand for a measure unless `sortof` says otherwise."
abstract type AbstractMeasureSymTerm <: SymTerm end
SymbolicCodegen.sortof(::AbstractMeasureSymTerm) = SORT_MEASURE

# `@term Name(field, ...)` defines a term with these fields, which are lifted by `tosym`
macro term(signature)
    name, fields = signature.args[1], signature.args[2:end]
    return esc(
        quote
            Base.@__doc__ struct $name <: AbstractMeasureSymTerm
                $(fields...)
                $name($(fields...)) = new($((:(tosym($f)) for f in fields)...))
            end
        end,
    )
end

###############################################################################
# Measures

"The measure that is zero everywhere"
struct ZeroMeasure <: AbstractMeasureSymTerm end
TI.isexpr(::ZeroMeasure) = false

"""
    LebesgueTerm(domain = ℝ)

Lebesgue measure on `domain`.
"""
@term LebesgueTerm(domain)
LebesgueTerm() = LebesgueTerm(MeasureBase.ℝ)

"""
    CountingTerm(domain = ℤ)

Counting measure on `domain`: each of its elements has mass one.
"""
@term CountingTerm(domain)
CountingTerm() = CountingTerm(MeasureBase.ℤ)

"""
    DiracTerm(atom)

The probability measure with all its mass at `atom`.
"""
@term DiracTerm(atom)

"""
    KwArg(name::Symbol, value)
    kw(name::Symbol, value)

A keyword argument of a [`Dist`](@ref).
"""
@term KwArg(key, val)
const kw = KwArg
SymbolicCodegen.sortof(::KwArg) = SORT_POINT
SymbolicCodegen.is_value(::KwArg) = false
Base.show(io::IO, a::KwArg) = print(io, a.key, " = ", a.val)

"""
    Dist(family, kwargs::Vector{KwArg}, args::Vector{Any})

A member of a parametric family, such as `Normal` or `BetaBinomial`. The keyword arguments are
sorted, so `Normal(σ = s, μ = m) == Normal(μ = m, σ = s)`.
"""
struct Dist <: AbstractMeasureSymTerm
    ctor::Any
    kwargs::Vector{KwArg}
    args::Vector{Any}
    Dist(ctor, kwargs::AbstractVector{KwArg} = KwArg[], args::AbstractVector = Any[]) =
        new(ctor, sort(kwargs; by = a -> a.key), Any[tosym(a) for a in args])
end
TI.operation(d::Dist) = d.ctor
TI.arguments(d::Dist) = Any[d.args..., d.kwargs...]
SymbolicCodegen.construct_term(family::Type{<:AbstractMeasure}, args) =
    Dist(family, KwArg[a for a in args if a isa KwArg], Any[a for a in args if !(a isa KwArg)])
Base.show(io::IO, d::Dist) = (print(io, d.ctor, "("); join(io, TI.arguments(d), ", "); print(io, ")"))

"Whether a weight is a function. A variable stands for a number."
is_function(w) = w isa Union{Lambda,OpaqueMap}

"The parameters of a [`Dist`](@ref) as a `NamedTuple`"
parameters(d::Dist) = NamedTuple{Tuple(a.key for a in d.kwargs)}(Tuple(a.val for a in d.kwargs))

"The positive half of a measure that is symmetric about zero, with twice the density"
@term HalfTerm(base)

# Half checks symmetry and the root measure via an affine proxy. When
# the scale is symbolic, defer these checks until the parent has a value.
for P in (Normal, Cauchy, Logistic, Laplace), k in (:σ, :λ)
    D = P{(k,),<:Tuple{SymTerm}}
    @eval MeasureBase.Half(parent::$D) = HalfTerm(parent)
end
for (P, shape) in ((StudentT, :ν), (GeneralizedNormal, :β)), k in (:σ, :λ)
    D = P{(shape, k),<:Tuple{Any,SymTerm}}
    @eval MeasureBase.Half(parent::$D) = HalfTerm(parent)
end

"""
    Scale(factor, base)

The measure `factor * base`, for a number `0 <= factor <= Inf`.
"""
@term Scale(factor, base)

"""
    Weight(potential, base)

The measure `w(x) * base(dx)`, for a function or number `w >= 0`.
"""
@term Weight(potential, base)
Weight(w::Function, base) = Weight(lift_function(w, :x), base)

"""
    LogWeight(logpotential, base)

The measure `exp(ℓ(x)) * base(dx)`, for a function or number `ℓ`.
"""
@term LogWeight(logpotential, base)
LogWeight(ℓ::Function, base) = LogWeight(lift_function(ℓ, :x), base)

"""
    RestrictTerm(predicate, base)

The part of `base` where `predicate(x)` is true.
"""
@term RestrictTerm(predicate, base)
RestrictTerm(p::Function, base) = RestrictTerm(lift_function(p, :x), base)

"""
    Superpose(components...)
    Superpose(components::Vector)

The sum of measures.
"""
struct Superpose <: AbstractMeasureSymTerm
    components::Vector{Any}
    Superpose(cs::AbstractVector) = new(Any[tosym(c) for c in cs])
end
Superpose(cs...) = Superpose(Any[cs...])
TI.arguments(s::Superpose) = s.components

"""
    Product(factors::Vector)

The product of independent measures, on tuples.
"""
struct Product <: AbstractMeasureSymTerm
    factors::Vector{Any}
    Product(fs::AbstractVector) = new(Any[tosym(f) for f in fs])
end
Product(fs...) = Product(Any[fs...])
TI.arguments(p::Product) = p.factors

"""
    NamedProduct(names::Tuple{Vararg{Symbol}}, factors::Vector)
    NamedProduct(factors::NamedTuple)

The product of independent measures, on `NamedTuple`s.
"""
struct NamedProduct <: AbstractMeasureSymTerm
    names::Tuple{Vararg{Symbol}}
    factors::Vector{Any}
    function NamedProduct(names::Tuple{Vararg{Symbol}}, factors::AbstractVector)
        length(names) == length(factors) ||
            throw(ArgumentError("NamedProduct needs a factor for each name, got $(length(names)) names and $(length(factors)) factors"))
        return new(names, Any[tosym(f) for f in factors])
    end
end
NamedProduct(names::Tuple{Vararg{Symbol}}, factors...) = NamedProduct(names, Any[factors...])
NamedProduct(nt::NamedTuple{N}) where {N} = NamedProduct(N, collect(Any, values(nt)))
TI.arguments(p::NamedProduct) = Any[p.names, p.factors...]
Base.show(io::IO, p::NamedProduct) = print(io, "NamedProduct", NamedTupleTerm(p.names, p.factors))

"""
    Power(base, dims)

The product of independent copies of `base`, on arrays of size `dims`.
"""
@term Power(base, dims)

_dims(n) = Any[n]
_dims(t::Tuple) = Any[t...]
_dims(t::TupleTerm) = t.elems
_has_finite_size(m::Power) = all(n -> n isa Union{Integer,SymTerm}, _dims(m.dims))

"""
    IndexedProduct(index_set, kernel)

The product of the independent measures `kernel(i)` for `i ∈ index_set`, on arrays with the
shape of `index_set`. With several index arrays of the same size, each factor is
`kernel(A[i], B[i], ...)` at one position, as in `For(kernel, A, B, ...)`.
"""
@term IndexedProduct(index_set, kernel)

_index_sets(D) = (D,)
_index_sets(D::Tuple) = D
_index_sets(D::TupleTerm) = Tuple(D.elems)
_index_sets(m::IndexedProduct) = _index_sets(m.index_set)

# Replacing a product by a power also removes the call to the kernel.
# Check its arity and the full shape of every index array first.
function _product_dims(D, kernel)
    sets = _index_sets(D)
    kernel isa Lambda && length(kernel.vars) == length(sets) || return nothing
    isempty(sets) && return nothing
    length(sets) == 1 && return _domain_dims(first(sets))
    all(d -> d isa AbstractArray, sets) || return nothing
    all(d -> size(d) == size(first(sets)), sets) || return nothing
    return _domain_dims(first(sets))
end
_domain_dims(_) = nothing
_domain_dims(d::AbstractArray) = ndims(d) == 1 ? length(d) : size(d)
_domain_dims(d::SymCall) = d.op isa Colon && is_finite_domain(d) === true ? domain_length_expr(d) : nothing

# At a particular position a vector, like any other array element, is one argument.
_factor(m::IndexedProduct, k) = beta_reduce(m.kernel(map(D -> _element_at(D, k), _index_sets(m))...))
_element_at(D::AbstractArray, k::Integer) = D[k]
_element_at(D, k) = _index(D, k)


"""
    SymPushforward(map, base)

The distribution of `map(x)` for `x ~ base`. Also written `pushfwd(map, base)` or `map ⋄ base`.
"""
@term SymPushforward(map, base)

"""
    SymBind(base, kernel)

The distribution of `y` for `x ~ base; y ~ kernel(x)`.
"""
@term SymBind(base, kernel)

"""
    Joint(base, kernel, combinator = :tuple)

The joint distribution for `x ~ base` and `y ~ kernel(x)`. The default `:tuple` returns
`(x, y)`. With `:merge` the result is `merge(x, y)`. Only `:merge` requires the field names
of `x` and `y` to be disjoint for every draw, as in `MeasureBase.mbind`. The constructor
checks this when the names are known.
"""
struct Joint <: AbstractMeasureSymTerm
    base::Any
    kernel::Any
    combinator::Symbol
    function Joint(base, kernel, combinator::Symbol = :tuple)
        combinator in (:tuple, :merge) ||
            throw(ArgumentError("Joint combinator must be :tuple or :merge, got :$combinator"))
        base, kernel = tosym(base), tosym(kernel)
        combinator === :merge && _merged_names(base, kernel)
        return new(base, kernel, combinator)
    end
end

# The names in a variate, or `nothing` if they aren't known
_names(_) = nothing
_names(m::NamedProduct) = m.names
_names(m::Union{Scale,Weight,LogWeight,RestrictTerm}) = _names(m.base)
function _names(m::Superpose)
    isempty(m.components) && return nothing
    names = _names(first(m.components))
    names === nothing && return nothing
    return all(c -> _names(c) === names, Iterators.drop(m.components, 1)) ? names : nothing
end
_names(m::Joint) = m.combinator === :merge ? _merged_names(m.base, m.kernel) : nothing
_merged_names(_, _) = nothing
function _merged_names(base, kernel::Lambda)
    a, b = _names(base), _names(kernel.body)
    (a === nothing || b === nothing) && return nothing
    isdisjoint(a, b) || throw(ArgumentError("Joint with :merge requires disjoint field names, got $a and $b"))
    return (a..., b...)
end

"""
    Scan(init, kernel, index_set)

A Markov chain `x[1] ~ init`, `x[k + 1] ~ kernel(t, x[k])` for the `k`-th element `t` of
`index_set`. A kernel with a single argument is called as `kernel(x[k])`.
"""
@term Scan(init, kernel, index_set)

###############################################################################
# Questions about measures

"""
    Mass(measure)

The total mass of `measure`.
"""
@term Mass(measure)

"""
    LogMass(measure)

The logarithm of the total mass of `measure`.
"""
@term LogMass(measure)

"""
    Integral(integrand, measure)

The integral of a real-valued function with respect to a measure. Write the
function as a symbolic lambda to expose its structure to [`simplify`](@ref).
For example, `Integral(@λ(x -> x^2), Normal())` is the second moment. The
measure need not be normalized. For a signed integrand the caller must ensure
absolute integrability. In particular a conditional mean alone cannot establish
that a marginal mean exists. When the rule for iterated integration cannot
justify the step, it leaves the query available to the other rules.
"""
@term Integral(integrand, measure)
Integral(f::Function, m) = Integral(lift_function(f, :x), m)
function Integral(f::Union{typeof(identity),typeof(abs2)}, m)
    v = variable(:x)
    return Integral(Lambda(v, f(v)), m)
end
SymbolicCodegen.sortof(::Integral) = SORT_QUERY

"""
    NormalizeAndMass(measure)

Both [`Normalize`](@ref)`(measure)` and [`Mass`](@ref)`(measure)`, as a tuple. This is what
`normalize_and_mass` gives for a term.
"""
@term NormalizeAndMass(measure)
SymbolicCodegen.sortof(::Union{Mass,LogMass,NormalizeAndMass}) = SORT_QUERY

"""
    Normalize(measure)

`measure` divided by its mass, which must be positive and finite. Also written
`normalize_measure(measure)`.
"""
@term Normalize(measure)
_names(m::Normalize) = _names(m.measure)

"""
    Marginal(measure, coords)

The distribution of some coordinates of `measure`, given by position (`2`, `(1, 3)`, `[1, 3]`) or
name (`:x`, `(:x, :z)`).
"""
@term Marginal(measure, coords)

"""
    Disintegrate(measure, target, reference = :auto)

The function that takes a value of coordinate `target` to the measure of the other coordinates,
as in [`Conditioned`](@ref). Densities of `target` are relative to `reference`.
"""
@term Disintegrate(measure, target, reference)
Disintegrate(measure, target) = Disintegrate(measure, target, :auto)
SymbolicCodegen.sortof(::Disintegrate) = SORT_KERNEL

"""
    Conditioned(measure, target, obs, reference = :auto)

The measure of the other coordinates of `measure` when coordinate `target` is `obs`. It is not
normalized: its mass is the density of `target` at `obs`.
"""
@term Conditioned(measure, target, obs, reference)
Conditioned(measure, target, obs) = Conditioned(measure, target, obs, :auto)

"The log-density of `measure` at `point`, as a number"
@term LogDensity(measure, point)

"The log-density of `target` with respect to `base` at `point`, as a number"
@term LogDensityRel(target, base, point)
SymbolicCodegen.sortof(::Union{LogDensity,LogDensityRel}) = SORT_POINT

"""
    marginal(measure, coords)

The distribution of some coordinates of `measure`, as a [`Marginal`](@ref). Use [`simplify`](@ref)
to find out which distribution it is.
"""
marginal(μ, coords) = Marginal(μ, coords)

"""
    condition_measure(measure, target, obs, reference = :auto)

The measure of the other coordinates when coordinate `target` is `obs`, as a
[`Conditioned`](@ref). For a joint distribution of parameters and data, `obs` is the data, and
the result is the posterior, before it is normalized. Its mass is the density of the observation
relative to `reference`, or the usual density of the observation for `:auto`.
Automatic likelihood weighting requires a reference that stays fixed as the
latent value varies. When this cannot be established, the query remains
symbolic. You can supply a single measure dominating all the likelihoods.
"""
condition_measure(μ, target, obs, reference = :auto) = Conditioned(μ, target, obs, reference)

"""
    normalize_measure(measure)

`measure` divided by its mass, as a [`Normalize`](@ref).
"""
normalize_measure(μ) = Normalize(μ)
MeasureTheory.normalize_and_mass(μ::SymTerm) = NormalizeAndMass(μ)

###############################################################################
# Lifting measures

SymbolicCodegen.contains_sym(::AbstractMeasure) = true
SymbolicCodegen.sym_measure_pow(a::SymTerm, b) = Power(a, b)

# Measures without a method below are constants. They can't depend on a variable: the
# density would be computed with the variable itself in place of its value.
function SymbolicCodegen.tosym(d::AbstractMeasure)
    v = hidden_variable(d)
    v === nothing || throw(ArgumentError("A symbolic $(nameof(typeof(d))) is not supported, so it can't depend on `$v`"))
    return d
end

"A variable that a measure or function holds where the symbolic code can't see it, or `nothing`"
hidden_variable(x) = _find_variable(x, Base.IdSet{Any}())
_find_variable(::Union{Number,AbstractArray{<:Number},Type,Module}, _) = nothing
_find_variable(t::SymTerm, _) = (vs = freevars(t); isempty(vs) ? nothing : first(vs))
_find_variable(xs::Array{<:Number}, _) = nothing
function _find_variable(x, seen)
    x in seen && return nothing     # a recursive closure holds itself
    push!(seen, x)
    return _first_variable(_contents(x), seen)
end
_contents(x) = (getfield(x, k) for k in 1:nfields(x) if isdefined(x, k))
_contents(xs::Array) = (xs[k] for k in eachindex(xs) if isassigned(xs, k))
function _first_variable(xs, seen)
    for x in xs
        v = _find_variable(x, seen)
        v === nothing || return v
    end
    return nothing
end

"""
    lift_function(f, names...)

`f` as a [`Lambda`](@ref) if it uses a symbolic variable, which must be visible for `f` to have
a value. Other functions stay as they are: calling them on variables could fail, or decide a
branch the wrong way.
"""
lift_function(f::SymTerm, names::Symbol...) = f
function lift_function(f, names::Symbol...)
    vars = Variable[variable(name) for name in names]
    hidden_variable(f) === nothing && !_shows_variable(f, vars) && return OpaqueMap(f)
    return Lambda(vars, trace_call(f, vars...))
end
# A function that refers to a variable as a global doesn't hold it, but has it in its result
function _shows_variable(f, vars)
    body = try
        tosym(trace_call(f, vars...))
    catch
        return false
    end
    return !(freevars(body) ⊆ vars)
end

function SymbolicCodegen.tosym(d::MeasureBase.ParameterizedMeasure{N}) where {N}
    pars = MeasureBase.paramsof(d)
    return Dist(Base.typename(typeof(d)).wrapper, KwArg[KwArg(k, getfield(pars, k)) for k in N])
end
SymbolicCodegen.tosym(d::MeasureBase.Lebesgue) = LebesgueTerm(d.support)
SymbolicCodegen.tosym(::MeasureBase.LebesgueBase) = LebesgueTerm()
SymbolicCodegen.tosym(d::MeasureBase.Counting) = CountingTerm(d.support)
SymbolicCodegen.tosym(d::MeasureBase.Dirac) = DiracTerm(d.x)
SymbolicCodegen.tosym(d::MeasureBase.Half) = HalfTerm(MeasureBase.unhalf(d))
SymbolicCodegen.tosym(d::MeasureBase.PowerMeasure) =
    Power(d.parent, length(d.axes) == 1 ? length(d.axes[1]) : map(length, d.axes))
SymbolicCodegen.tosym(d::MeasureBase.WeightedMeasure) = LogWeight(MeasureBase.asnonstatic(d.logweight), d.base)
SymbolicCodegen.tosym(d::MeasureBase.SuperpositionMeasure) = Superpose(Any[d.components...])
SymbolicCodegen.tosym(d::MeasureBase.PushforwardMeasure) = SymPushforward(lift_function(d.f, :x), d.origin)

SymbolicCodegen.tosym(d::MeasureBase.ProductMeasure) = _lift_product(d, MeasureBase.marginals(d))
_lift_product(_, marginals::NamedTuple) = NamedProduct(marginals)
_lift_product(_, marginals::Tuple) = Product(Any[marginals...])
_lift_product(d, _) = invoke(tosym, Tuple{AbstractMeasure}, d)
function _lift_product(d, marginals::Vector)
    hidden_variable(marginals) === nothing && return d
    list = SymCall(Base.vect, marginals)
    return IndexedProduct(eachindex(marginals), @λ i -> list[i])
end

function SymbolicCodegen.tosym(d::MeasureTheory.For)
    length(d.inds) == 1 || return IndexedProduct(d.inds, lift_function(d.f, (Symbol(:i, k) for k in eachindex(d.inds))...))
    # The tuple of arguments in For(f, (1, 2)) is ((1, 2),). Keep that outer
    # tuple when the single argument is itself a tuple, or could become one.
    domain = only(d.inds)
    sets = domain isa Union{Tuple,TupleTerm,Variable} ? d.inds : domain
    return IndexedProduct(sets, lift_function(d.f, :i))
end

SymbolicCodegen.tosym(d::MeasureBase.Bind) = _lift_bind(d.f_c, d.α, lift_function(d.f_β, :x))
_lift_bind(::Union{typeof(tuple),Type{Tuple}}, base, kernel) = Joint(base, kernel, :tuple)
_lift_bind(::typeof(merge), base, kernel) = Joint(base, kernel, :merge)
_lift_bind(_, base, kernel) = SymBind(base, kernel)

function SymbolicCodegen.tosym(mc::MeasureTheory.MarkovChain)
    mc.n == 1 && return Power(mc.initial, 1)
    t, x = variable(:t), variable(:x_prev)
    return Scan(mc.initial, Lambda((t, x), _lift_step(mc.transition, x)), 2:mc.n)
end
# A transition that can't be traced, such as one that branches on the state, stays opaque
function _lift_step(transition, x)
    step = try
        tosym(trace_call(transition, x))
    catch
        hidden_variable(transition) === nothing || rethrow()
        nothing
    end
    return step isa SymTerm ? step : SymCall(transition, Any[x])
end

MeasureBase.pushfwd(f::SymTerm, μ::Union{AbstractMeasure,SymTerm}; varsize = nothing) = SymPushforward(f, μ)
MeasureBase.mbind(k::SymTerm, α::AbstractMeasure) = SymBind(α, k)
MeasureBase.mbind(k::SymTerm, α::SymTerm) = SymBind(α, k)
MeasureBase.MeasureOperators.:⋄(f::SymTerm, μ::AbstractMeasure) = SymPushforward(f, μ)
MeasureBase.MeasureOperators.:⋄(f::SymTerm, μ::SymTerm) = SymPushforward(f, μ)
MeasureBase.MeasureOperators.:▷(μ::SymTerm, k::SymTerm) = SymBind(μ, k)
MeasureBase.MeasureOperators.:▷(μ::AbstractMeasure, k::SymTerm) = SymBind(μ, k)
Base.:^(μ::AbstractMeasure, n::SymTerm) = Power(μ, n)
Base.:^(μ::AbstractMeasure, ns::Tuple{SymTerm,Vararg{Union{SymTerm,Integer}}}) = Power(μ, ns)
Base.:^(μ::AbstractMeasure, ns::Tuple{Integer,SymTerm,Vararg{Union{SymTerm,Integer}}}) = Power(μ, ns)
Base.:^(μ::AbstractMeasureSymTerm, ns::Tuple) = Power(μ, ns)
Base.:*(w::SymTerm, μ::AbstractMeasure) = Scale(w, μ)
MeasureBase.weightedmeasure(w::SymTerm, μ::AbstractMeasure) = LogWeight(w, μ)

###############################################################################
# Domains

SymbolicCodegen.is_finite_domain(::Union{MeasureBase.RealValues,MeasureBase.IntegerValues}) = false
SymbolicCodegen.is_finite_domain(c::CountingTerm) = is_finite_domain(c.domain)
SymbolicCodegen.is_finite_domain(d::MeasureBase.BoundedInts) = isfinite(d.lower) && isfinite(d.upper)
