# Adding measures is linear. Adding their densities is only valid when
# both refer to the same measure. In particular, a point mass and a
# continuous component must keep the runtime's join of their roots.

_components(g, cs) = SymbolicCodegen._terms(g, cs)
function _superpose(parts)
    live = filter(c -> !(c isa ZeroMeasure), parts)
    isempty(live) && return ZeroMeasure()
    length(live) == 1 && return only(live)
    return length(live) == length(parts) ? nothing : Superpose(live)
end

function _mixture_density(parts, y)
    if _common_root(parts) !== nothing
        return foldl(logaddexp, (LogDensity(m, y) for m in parts))
    end
    # The runtime can join distinct references if each component has a
    # density. Supply the marginal as a density on its own root, only
    # inside this query. Drawing from the original bind stays available.
    explicit = map(_density_component, parts)
    isequal(parts, explicit) && return nothing
    return _canonical(LogDensity(Superpose(explicit), y))
end
_density_component(m) = m
function _density_component(m::SymBind)
    r = root_measure(m)
    r === nothing && return m
    x = variable(:point)
    return LogWeight(Lambda(x, _finite_score(m.base, m.kernel, x)), r)
end
function _density_component(m::Union{Scale,Weight,LogWeight,RestrictTerm})
    base = _density_component(m.base)
    return base === m.base ? m : typeof(m)(first(TI.arguments(m)), base)
end

# Keep an entire finite support as one loop. Neither compilation nor
# saturation needs a copy of the kernel for each possible latent state.
_support(_) = nothing
_support(m::Union{Scale,Weight,LogWeight,RestrictTerm}) = _support(m.base)
function _support(m::Dist)
    are_valid(m) || return nothing
    m.ctor === Bernoulli && return (false, true)
    p = parameters(m)
    m.ctor === Binomial && isempty(p) && return 0:1
    m.ctor in (Binomial, BetaBinomial) && haskey(p, :n) && return SymCall(_binomial_domain, (p.n,))
    if m.ctor === Categorical && keys(p) in ((:p,), (:logp,))
        return SymCall(eachindex, (only(p),))
    end
    return nothing
end

function _binomial_domain(n)
    MeasureTheory._isnonneg_int(n) || throw(DomainError(n, "Expected a nonnegative trial count"))
    return 0:Int(n)
end

function root_measure(m::SymBind)
    k = m.kernel
    _unary(k) && _support(m.base) !== nothing || return nothing
    root = root_measure(k.body)
    return root === nothing || only(k.vars) in freevars(root) ? nothing : root
end

function _component_score(m, i, weight)
    lp = LogDensity(m, i)
    # A kernel need only be defined for states with nonzero probability.
    return IfTerm(symeq(lp, -Inf), -Inf, lp + weight)
end

function _finite_score(m, kernel, y)
    root_measure(SymBind(m, kernel)) === nothing && return nothing
    i = variable(:state)
    conditional = substitute(kernel.body, only(kernel.vars) => i)
    return _finite_logsum(m, Lambda(i, LogDensity(conditional, y)))
end

_finite_logsum(m, f) = _finite_loop(LogSumExp, m, f)
function _finite_loop(collect_scores, m, f, contribution = _component_score)
    _unary(f) || return nothing
    domain = _support(m)
    domain === nothing && return nothing
    # Categorical computes its normalizer at construction. Share the law
    # even for an interpreted query and an unoptimized fallback.
    share = _categorical(m)
    law = share ? variable(:law) : m
    i = variable(:state)
    w = substitute(f.body, only(f.vars) => i)
    loop = collect_scores(domain, Lambda(i, contribution(law, i, w)))
    return _canonical(share ? LetTerm([law => m], loop) : loop)
end
_categorical(m) = m isa Dist && m.ctor === Categorical
_categorical(m::Union{Scale,Weight,LogWeight,RestrictTerm}) = _categorical(m.base)
function _finite_mass(m, f)
    ℓ = _finite_logsum(m, f)
    return ℓ === nothing ? nothing : exp(ℓ)
end

_finite_update(_, _) = nothing
function _finite_update(m::Dist, f::Lambda)
    _unary(f) && m.ctor in (Bernoulli, Categorical) || return nothing
    _support(m) === nothing && return nothing
    score(i) = _component_score(m, i, substitute(f.body, only(f.vars) => i))
    posterior = m.ctor === Bernoulli ? _dist(Bernoulli; logitp = score(true) - score(false)) :
                                      _dist(Categorical; logp = _finite_loop(Tabulate, m, f))
    return _canonical(LogWeight(_finite_logsum(m, f), posterior))
end

_can_normalize(ℓ::Reduction) = !(ℓ.monoid isa SymbolicCodegen.LogSumExpMonoid) || _finite_if_known(ℓ)
_can_normalize(ℓ::LetTerm) = _finite_if_known(ℓ)

function _distribute_kernel(m, vs, parts)
    length(vs) == 1 || return nothing
    return _canonical(Superpose([SymBind(m, Lambda(only(vs), p)) for p in parts]))
end

_factor_out(f, c, m, k) = is_function(c) ? nothing : LogWeight(c, f(m, k))
_push_map(m, f) = SymPushforward(f, m)

const MIXTURE_THEORY = @theory cs f k m vs c y begin
    Superpose(cs...) => _superpose(_components(_egraph, cs))
    SymPushforward(f, Superpose(cs...)) =>
        Superpose([SymPushforward(_term(_egraph, f), q) for q in _components(_egraph, cs)])
    SymBind(Superpose(cs...), k) =>
        Superpose([SymBind(q, _term(_egraph, k)) for q in _components(_egraph, cs)])
    SymBind(m, Lambda(vs::Tuple, Superpose(cs...))) =>
        _distribute_kernel(_term(_egraph, m), vs, _components(_egraph, cs))
    SymBind(LogWeight(c, m), k) =>
        _factor_out(SymBind, _term(_egraph, c), _term(_egraph, m), _term(_egraph, k))
    SymPushforward(f, LogWeight(c, m)) =>
        _factor_out(_push_map, _term(_egraph, c), _term(_egraph, m), _term(_egraph, f))
    LogDensity(Superpose(cs...), y) =>
        _offer(:superpose, _mixture_density(_components(_egraph, cs), _term(_egraph, y)))
    LogDensity(SymBind(m, k), y) =>
        _offer(:finite_sum, _finite_score(_prior(_egraph, m), _term(_egraph, k), _term(_egraph, y)))
    LogWeight(f, m) => _offer(:finite_posterior, _finite_update(_prior(_egraph, m), _term(_egraph, f)))
    LogMass(LogWeight(f, m)) => _finite_logsum(_prior(_egraph, m), _term(_egraph, f))
    Mass(LogWeight(f, m)) => _finite_mass(_prior(_egraph, m), _term(_egraph, f))
end
