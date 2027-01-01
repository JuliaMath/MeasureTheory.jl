# Simplification of measures, by type of term.
#
# Each method of `simplify_node` gets a term whose arguments are simplified already, and returns
# an equal one, or the term itself. The rules hold for measures, so densities may differ on a
# set of measure zero. Variables are assumed to have values that make sense where they are used:
# a parameter is valid for its family, and a weight is a finite number.

"""
    simplify_node(term, theories)

`term`, simplified at its root by the rules in `theories` (see [`DEFAULT_THEORY_NAMES`](@ref)).
"""
simplify_node(t, _) = t

_simplify_tree(t, theories) = simplify_node(rebuild(a -> _simplify_tree(a, theories), t), theories)

# `value` if the group of rules is in use, and there is a value
_if(name, theories, value, otherwise) = name in theories ? something(value(), Some(otherwise)) : otherwise

###############################################################################
# Weights

simplify_node(m::Scale, theories) = _if(:cone_weight, theories, () -> _scale(m.factor, m.base), m)
_scale(c, base) = _is(c, 1) ? base : _is(c, 0) ? ZeroMeasure() : Scale(c, base)
_scale(c, base::ZeroMeasure) = base
function _scale(c, base::Scale)
    _is(c, 0) && return ZeroMeasure()
    _is(c, 1) && return base
    # Each factor contributes its own logarithm when materialized. Keep
    # symbolic and dual factors separate so their values and derivatives
    # need never pass through a product that overflows or underflows.
    a, b = _float_weight(c), _float_weight(base.factor)
    a isa AbstractFloat && b isa AbstractFloat || return Scale(c, base)
    product = _times(Linear(), a, b)
    return product === nothing ? Scale(c, base) : _scale(product, base.base)
end

simplify_node(m::LogWeight, theories) = _if(:cone_weight, theories, () -> _logweight(m.logpotential, m.base), m)
_logweight(ℓ, base) = _is(ℓ, 0) ? base : _is(ℓ, Inf) ? Scale(Inf, base) : _is(ℓ, -Inf) ? ZeroMeasure() : LogWeight(ℓ, base)
_logweight(ℓ::Lambda, base) = isdisjoint(ℓ.vars, freevars(ℓ.body)) ? _logweight(ℓ.body, base) : LogWeight(ℓ, base)
_logweight(ℓ::Real, base::LogWeight) = is_function(base.logpotential) ? LogWeight(ℓ, base) :
    _logweight(_times(Logarithmic(), _float_weight(ℓ), _float_weight(base.logpotential)), base.base)

# A discarded draw contributes its whole mass. Keep explicit scales and unknown
# masses as such. For a composite measure, exponentiating each log weight before
# combining them would give zero for weights like +1000 and -1000.
_with_mass(base, m::Scale) = _scale(m.factor, _with_mass(base, m.base))
_with_mass(base, m) = _apply_mass(c -> _scale(c, base), ℓ -> _is(ℓ, 0) ? base : _logweight(ℓ, base), m)
_with_masses(base, factors) = foldl(_with_mass, factors; init = base)

simplify_node(m::Normalize, theories) = _normalized(m.measure, m)
_normalized(m, t) = is_probability(m) === true ? m : t
_normalized(m::Normalize, _) = m
_normalized(m::LogWeight, t) = _can_normalize(m.logpotential) ? _normalized(m.base, Normalize(m.base)) : t
_can_normalize(ℓ) = !is_function(ℓ)
_can_normalize(ℓ::Real) = isfinite(ℓ)
function _can_normalize(ℓ::GetField)
    t = ℓ.obj
    ℓ.field === :evidence && t isa SymCall || return true
    if t.op === _normal_batch
        stats = last(t.args)
        isempty(freevars(stats)) && !_finite_if_known(symfield(stats, :rms)) && return false
    end
    return _finite_if_known(ℓ)
end
function _can_normalize(ℓ::SymCall)
    if ℓ.op in (_binomial_evidence, _poisson_evidence)
        return _finite_if_known(symfield(last(ℓ.args), :c)) && _finite_if_known(ℓ)
    end
    ℓ.op in (_beta_evidence, _gamma_evidence) || return true
    # The data alone can establish impossibility even for an unknown prior.
    c = last(ℓ.args)
    return _finite_if_known(c) && _finite_if_known(ℓ)
end
# If evidence is known, discarding a zero likelihood would turn an impossible
# observation into a proper posterior. A symbolic observation is assumed valid.
function _can_normalize(ℓ::Union{LogDensity,LogDensityRel})
    d = ℓ isa LogDensity ? ℓ.measure : ℓ.target
    d isa ZeroMeasure && return false
    if d isa Dist && d.ctor in (BetaBinomial, NegativeBinomial, Bernoulli) && ℓ.point isa Real
        p = parameters(d)
        # The prior parameters can be unknown even when the data are impossible.
        isinteger(ℓ.point) && ℓ.point >= 0 || return false
        n = d.ctor === Bernoulli ? 1 : get(p, :n, nothing)
        n isa Real && ℓ.point > n && return false
    elseif d isa Dist && d.ctor === DirichletMultinomial && ℓ.point isa AbstractVector
        p = parameters(d)
        categories = get(p, :α, get(p, :logα, get(p, :μ, nothing)))
        categories isa AbstractVector && length(categories) != length(ℓ.point) && return false
        if p.n isa Real
            MeasureTheory._counts_add_up(p.n, ℓ.point) || return false
        else
            all(MeasureTheory._isnonneg_int, ℓ.point) || return false
        end
    end
    return _finite_if_known(ℓ)
end
function _finite_if_known(ℓ)
    isempty(freevars(ℓ)) || return true
    # An unknown density or a point of the wrong shape cannot establish
    # that the weight is finite. Keep the normalization in either case.
    try
        return isfinite(materialize(ℓ))
    catch e
        e isa Union{InterruptException,OutOfMemoryError,StackOverflowError} && rethrow()
        return false
    end
end
_normalized(m::Union{Scale,Weight}, t) = _normalized_scale(m isa Scale ? m.factor : m.potential, m.base, t)
_normalized_scale(c, base, t) = is_function(c) || c isa Real && !(0 < c < Inf) ? t : _normalized(base, Normalize(base))
_normalized(m::Product, t) = _is_normalizable(m) ? Product(Any[_normalized(f, Normalize(f)) for f in m.factors]) : t

simplify_node(m::NormalizeAndMass, theories) =
    TupleTerm(Any[simplify_node(Normalize(m.measure), theories), _linear_mass(m.measure)])

###############################################################################
# Mass

simplify_node(m::Mass, theories) = _if(:mass_marginal, theories, () -> _linear_mass(m.measure), m)
simplify_node(m::LogMass, theories) = _if(:mass_marginal, theories, () -> total_mass(Logarithmic(), m.measure), m)

###############################################################################
# Projections of products, for the pushforward theory

_push(_, _, _) = nothing
function _push(f::Lambda, base, theories)
    length(f.vars) == 1 || return nothing
    x = only(f.vars)
    coordinate = _projection(f.body, x)
    coordinate === nothing || return _projected(base, coordinate, theories)
    return _push_body(x, f.body, base, theories)
end

# `i` for `x[i]`, `:name` for `x.name`
_projection(_, _) = nothing
_projection(t::GetField, x) = t.obj == x ? t.field : nothing
_projection(t::GetIndex, x) = t.arr == x && length(t.indices) == 1 && t.indices[1] isa Integer ? t.indices[1] : nothing
_projected(_, _, _) = nothing
_projected(m::Union{Product,NamedProduct,Joint}, coordinate, theories) = simplify_node(Marginal(m, coordinate), theories)

_push_body(_, _, _, _) = nothing
function _push_body(x, body, base::NamedProduct, theories)
    fields = _fields(body, x)
    fields === base.names && body isa NamedTupleTerm && body.names === base.names && return base
    # A function of a single field is a function of a number
    if length(base.names) == 1
        y = variable(only(base.names))
        body = _replace_field_access(body, x, only(base.names), y)
        return x in freevars(body) ? nothing : SymPushforward(Lambda(y, body), only(base.factors))
    end
    fields !== nothing && body isa TupleTerm && fields ⊆ base.names || return nothing
    kept, omitted = _select(base, unique(fields))
    allunique(fields) && return _with_masses(Product(kept), omitted)
    length(kept) < length(base.factors) || return nothing
    rest = NamedProduct(Tuple(unique(fields)), kept)
    return _with_masses(SymPushforward(Lambda(x, body), rest), omitted)
end

# `(:a, :b)` if the body is `(x.a, x.b)`, with or without names
_fields(_, _) = nothing
_fields(t::TupleTerm, x) = _all_fields(t.elems, x)
_fields(t::NamedTupleTerm, x) = _all_fields(t.vals, x)
_all_fields(ts, x) = all(t -> t isa GetField && t.obj == x, ts) ? Tuple(t.field for t in ts) : nothing

# The factors with these names, and the factors left out
function _select(m::NamedProduct, names)
    positions = Int[findfirst(==(name), m.names) for name in names]
    return m.factors[positions], m.factors[setdiff(eachindex(m.factors), positions)]
end

"`t` with `replacement` in place of `x.field`"
_replace_field_access(t, x::Variable, field::Symbol, replacement) =
    rebuild(a -> _replace_field_access(a, x, field, replacement), t)
_replace_field_access(t::GetField, x::Variable, field::Symbol, replacement) = t.field === field && t.obj == x ?
    replacement : rebuild(a -> _replace_field_access(a, x, field, replacement), t)

###############################################################################
# Marginals. What is left out still counts with its mass.

simplify_node(m::Marginal, theories) = _simplify_marginal(m.measure, m.coords, m, theories)

function _simplify_marginal(m, coords, t, theories)
    :mass_marginal in theories || return t
    marginal = _marginal_of(m, coords, theories)
    return marginal === nothing ? t : marginal
end
function _simplify_marginal(m::IndexedProduct, coords, t, theories)
    :indexed_product in theories || return t
    return something(_marginal_of(m, coords, theories), t)
end

_marginal_of(_, _, _) = nothing
_marginal_of(m::Scale, coords, theories) = simplify_node(Scale(m.factor, simplify_node(Marginal(m.base, coords), theories)), theories)
_marginal_of(m::LogWeight, coords, theories) = is_function(m.logpotential) ? nothing :
    simplify_node(LogWeight(m.logpotential, simplify_node(Marginal(m.base, coords), theories)), theories)
function _marginal_of(m::Product, k::Integer, theories)
    checkbounds(m.factors, k)
    return _with_masses(m.factors[k], m.factors[setdiff(eachindex(m.factors), k)])
end
function _marginal_of(m::NamedProduct, name::Symbol, theories)
    name in m.names || return nothing
    (factor,), omitted = _select(m, (name,))
    return _with_masses(factor, omitted)
end
function _marginal_of(m::NamedProduct, names::Tuple{Vararg{Symbol}}, theories)
    names ⊆ m.names && allunique(names) || return nothing
    kept, omitted = _select(m, names)
    return _with_masses(NamedProduct(names, kept), omitted)
end

function _marginal_of(m::IndexedProduct, coords, theories)
    sets = _index_sets(m)
    m.kernel isa Lambda && length(m.kernel.vars) == length(sets) && allunique(coords) || return nothing
    dims = _product_dims(m.index_set)
    dims === nothing && return nothing
    if all(d -> d isa AbstractArray, sets)
        omitted = (_factor(m, k) for k in 1:length(first(sets)) if !(k in coords))
        return _with_masses(_selected(m, coords), omitted)
    end
    ℓ = total_mass(Logarithmic(), m.kernel.body)
    isdisjoint(m.kernel.vars, freevars(ℓ)) || return nothing
    rest = _repeated(Logarithmic(), ℓ, _element_count(dims) - length(coords))
    return simplify_node(LogWeight(rest, _selected(m, coords)), theories)
end
_selected(m, k::Integer) = _factor(m, k)
_selected(m, ks::Tuple) = Product(Any[_factor(m, k) for k in ks])
function _selected(m, ks::AbstractVector)
    selected = map(d -> Any[_element_at(d, k) for k in ks], _index_sets(m))
    return IndexedProduct(length(selected) == 1 ? only(selected) : selected, m.kernel)
end

function _marginal_of(m::Joint, coordinate, theories)
    m.kernel isa Lambda || return nothing
    return _marginal_of_joint(Val(m.combinator), m, coordinate, theories)
end
_marginal_of_joint(::Val, _, _, _) = nothing
_marginal_of_joint(::Val{:tuple}, m, k::Integer, theories) =
    k == 1 ? _weighted_base(m, theories) : k == 2 ? SymBind(m.base, m.kernel) : nothing
function _marginal_of_joint(::Val{:merge}, m, name::Symbol, theories)
    _names(m) === nothing && return nothing
    if name in _names(m.base)
        weighted = _weighted_base(m, theories)
        return _single_field(weighted, theories, name)
    end
    stages = _two_stages(m)
    stages === nothing && return nothing
    return stages.second_name === name ? SymBind(stages.prior, Lambda(stages.x, stages.likelihood)) : nothing
end
# The base of a joint, weighted by the mass of the second stage
_weighted_base(m::Joint, theories) =
    simplify_node(LogWeight(Lambda(m.kernel.vars, total_mass(Logarithmic(), m.kernel.body)), m.base), theories)

# A field of a measure on records, where there may be a weight that depends on the record
_single_field(m, theories, name) = simplify_node(Marginal(m, name), theories)
function _single_field(m::LogWeight, theories, name)
    m.logpotential isa Lambda && m.base isa NamedProduct && m.base.names === (name,) || return Marginal(m, name)
    x = variable(name)
    ℓ = _replace_field_access(m.logpotential.body, only(m.logpotential.vars), name, x)
    only(m.logpotential.vars) in freevars(ℓ) && return Marginal(m, name)
    return simplify_node(LogWeight(Lambda(x, ℓ), only(m.base.factors)), theories)
end

###############################################################################
# Conditioning

simplify_node(m::Disintegrate, theories) =
    _if(:mass_marginal, theories, () -> _disintegrate(m.measure, m.target, m.reference), m)
function simplify_node(m::Conditioned, theories)
    kernel = :mass_marginal in theories ? _disintegrate(m.measure, m.target, m.reference) : nothing
    return kernel === nothing ? m : beta_reduce(kernel(m.obs))
end

# The function that takes the value of `target` to the measure of the rest, whose mass is the
# density of `target`
_disintegrate(_, _, _) = nothing
_observed_density(μ, y, reference) = reference === :auto ? LogDensity(μ, y) : LogDensityRel(μ, reference, y)
function _disintegrate(m::NamedProduct, target::Symbol, reference)
    k = findfirst(==(target), m.names)
    k === nothing && return nothing
    y = variable(target)
    others = setdiff(eachindex(m.names), k)
    rest = NamedProduct(Tuple(m.names[i] for i in others), m.factors[others])
    return Lambda(y, LogWeight(_observed_density(m.factors[k], y, reference), rest))
end
function _disintegrate(m::Joint, target, reference)
    m.combinator === :merge && _names(m) === nothing && return nothing
    posterior = _exact_posterior(m, target, reference)
    return posterior === nothing ? _bayes(Val(m.combinator), m, target, reference) : posterior
end

"A joint measure of two numbers: `x ~ prior; y ~ likelihood`. The names are `nothing` in a tuple."
struct TwoStages
    x::Variable
    prior::Any
    likelihood::Any
    first_name::Union{Symbol,Nothing}
    second_name::Union{Symbol,Nothing}
end

function _two_stages(m::Joint)
    m.kernel isa Lambda && length(m.kernel.vars) == 1 || return nothing
    v, body = only(m.kernel.vars), m.kernel.body
    m.combinator === :tuple && return TwoStages(v, m.base, body, nothing, nothing)
    m.base isa NamedProduct && body isa NamedProduct && length(m.base.names) == length(body.names) == 1 || return nothing
    first_name, second_name = only(m.base.names), only(body.names)
    x = variable(first_name)
    likelihood = _replace_field_access(only(body.factors), v, first_name, x)
    v in freevars(likelihood) && return nothing
    return TwoStages(x, only(m.base.factors), likelihood, first_name, second_name)
end

function _exact_posterior(m::Joint, target, reference)
    s = _two_stages(m)
    (s === nothing || target != something(s.second_name, 2)) && return nothing
    pair = conjugate(s.prior, s.x, s.likelihood)
    pair === nothing && return nothing
    marginal, posterior = pair
    reference === :auto || reference == root_measure(marginal) || return nothing
    y = variable(something(s.second_name, :y))
    rest = s.first_name === nothing ? posterior(y) : NamedProduct((s.first_name,), Any[posterior(y)])
    return Lambda(y, LogWeight(LogDensity(marginal, y), rest))
end

# The prior, weighted by the likelihood
_bayes(::Val, _, _, _) = nothing
function _bayes(::Val{:tuple}, m, target, reference)
    m.kernel isa Lambda && target == 2 || return nothing
    return _weighted_by(m.kernel.body, :y, m, reference)
end
_bayes(::Val{:merge}, m, target, reference) =
    m.kernel isa Lambda ? _bayes_named(m.kernel.body, m, target, reference) : nothing
_bayes_named(_, _, _, _) = nothing
_bayes_named(body::NamedProduct, m, target::Symbol, reference) = body.names === (target,) ?
    _weighted_by(only(body.factors), target, m, reference) : nothing
_bayes_named(body::NamedProduct, m, target::Tuple{Vararg{Symbol}}, reference) = body.names === target ?
    _weighted_by(body, :obs, m, reference) : nothing
function _weighted_by(likelihood, name, m, reference)
    _unary(m.kernel) || return nothing
    x = only(m.kernel.vars)
    if reference === :auto
        _fixed_reference(likelihood, x) || return nothing
    elseif x in freevars(reference)
        # The supplied reference belongs to the caller's scope.
        fresh = variable(:state)
        likelihood = substitute(likelihood, x => fresh)
        x = fresh
    end
    y = variable(name)
    ℓ = _observed_density(likelihood, y, reference)
    return Lambda(y, LogWeight(Lambda(x, ℓ), m.base))
end

###############################################################################
# Relative densities

simplify_node(q::LogDensityRel, theories) =
    _if(:reference_rel, theories, () -> _simplify_relative(q.target, q.base, q.point, theories), q)

function _simplify_relative(μ, ν, x, theories)
    alphaequiv(μ, ν) && return 0.0
    for (sign, m) in ((+, μ), (-, ν))
        weight = _logweight_at(m, x)
        weight === nothing && continue
        rest = sign === (+) ? LogDensityRel(m.base, ν, x) : LogDensityRel(μ, m.base, x)
        value = simplify_node(rest, theories)
        return sign === (+) ? _sum(weight, value) : _call(-, value, weight)
    end
    terms = _relative_factors(μ, ν, x)
    terms === nothing && return nothing
    return foldl(_sum, Any[simplify_node(t, theories) for t in terms]; init = 0.0)
end

_logweight_at(_, _) = nothing
_logweight_at(m::LogWeight, x) = tosym(_at(m.logpotential, x))
_logweight_at(m::Scale, _) = SymCall(log, Any[m.factor])

_relative_factors(_, _, _) = nothing
_relative_factors(μ::Product, ν::Product, x) = length(μ.factors) == length(ν.factors) ?
    Any[LogDensityRel(a, b, _element(x, k)) for (k, (a, b)) in enumerate(zip(μ.factors, ν.factors))] : nothing
_relative_factors(μ::NamedProduct, ν::NamedProduct, x) = μ.names === ν.names ?
    Any[LogDensityRel(a, b, _field(x, name)) for (name, a, b) in zip(μ.names, μ.factors, ν.factors)] : nothing
function _relative_factors(μ::Joint, ν::Joint, x)
    μ.combinator === ν.combinator && μ.kernel isa Lambda && ν.kernel isa Lambda || return nothing
    a, b = if μ.combinator === :merge
        # Matching output fields need not have the same split between
        # the base and kernel. Only split the density if both agree.
        names = _names(μ)
        names !== nothing && names === _names(ν) || return nothing
        _names(μ.base) === _names(ν.base) || return nothing
        _merged_points(μ, x)
    else
        _element(x, 1), _element(x, 2)
    end
    second(k) = beta_reduce(k(a))
    return Any[LogDensityRel(μ.base, ν.base, a), LogDensityRel(second(μ.kernel), second(ν.kernel), b)]
end
