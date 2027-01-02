# Integration rules return alternative terms for the e-graph. In particular,
# the inner integral of a bind can expose a new moment of the outer measure.

function SymbolicCodegen.runtime(q::Integral)
    best = simplify(q)
    _has_integral(best) && throw(ArgumentError("No symbolic formula is known for $q"))
    return (identity, (best,))
end
_has_integral(::Integral) = true
_has_integral(t) = t isa SymTerm && TI.isexpr(t) && any(_has_integral, TI.arguments(t))

# The order of evaluation matters for zero weights. An integrand only
# needs to be defined almost everywhere with respect to its measure.
function _weighted_value(::Linear, w, value)
    _is(w, 0) && return 0.
    w isa Real && isfinite(w) && return _call(*, _float_weight(w), value)
    scaled = SymCall(_integral_product, (w, value))
    return w isa Real ? scaled : IfTerm(symeq(w, 0), 0., scaled)
end
_integral_product(w, v) = isinf(w) && iszero(v) ? zero(float(v)) : _float_weight(w) * v
function _weighted_value(::Logarithmic, ℓ, value)
    _is(ℓ, -Inf) && return 0.
    _is(ℓ, 0) && return value
    scaled = SymCall(_with_log_scale, (ℓ, value))
    return ℓ isa Real ? scaled : IfTerm(symeq(ℓ, -Inf), 0., scaled)
end

# exp(ℓ) can be out of range while the signed product is ordinary.
function _with_log_scale(ℓ::Real, x::Real)
    l, v = promote(float(ℓ), float(x))
    e = exp(l)
    isfinite(e) && e >= floatmin(typeof(MeasureTheory._primal_val(e))) && return e * v
    # Splitting the exponent preserves the derivative at v = 0, including
    # when that derivative is large enough to offset a tiny weight.
    step = exp(l / 4)
    isinf(step) && iszero(v) && return zero(v)
    return v * step * step * step * step
end

# An infinite factor can multiply a zero integral only if both the
# positive and negative parts vanish. A signed mean of zero is insufficient.
function _one_sign(f, m)
    m isa DiracTerm && return true
    _unary(f) || return false
    if _identity(f) && m isa Dist && m.ctor in (Beta, Gamma, Poisson, Bernoulli, Binomial, Exponential)
        return are_valid(m)
    end
    t = f.body
    return _constant(f) || _square_argument(t) !== nothing || t isa SymCall && t.op in (abs, sqrt, exp)
end
function _signed_weight(w)
    w == Inf && throw(ArgumentError("An infinite weight requires an integrand of known sign"))
    return w
end
function _integrate_weight(scale, f, w, m)
    if !is_function(w)
        if !_one_sign(f, m)
            _is(w, Inf) && return nothing
            w isa Real || (w = SymCall(_signed_weight, (w,)))
        end
        return _weighted_value(scale, w, Integral(f, m))
    end
    i = variable(:x)
    return _canonical(Integral(Lambda(i, _weighted_value(scale, w(i), f(i))), m))
end

_has_scalar_moments(m) = m isa Dist && are_valid(m) &&
    m.ctor in (Normal, Beta, Gamma, Poisson, Bernoulli, Binomial, Uniform, Exponential)

# Each bound is of the form a + b*abs(x), with a and b independent of x.
function _linear_growth(t, x)
    x in freevars(t) || return true
    t isa SymCall && t.op in (abs, +, -) && return all(u -> _linear_growth(u, x), t.args)
    return _affine_mean(t, x) !== nothing
end

# Tonelli applies to one sign. For a signed integrand, conditional
# cancellation can hide an infinite absolute moment of the joint law.
function _can_iterate(f, m, k)
    (m isa DiracTerm || _one_sign(f, k.body)) && return true
    (_support(m) !== nothing || _constant(k)) && return _is_normalizable(m)
    d = k.body
    d isa Dist && are_valid(d) && _unary(f) || return false
    _linear_growth(f.body, only(f.vars)) || return false
    d.ctor in (Beta, Bernoulli) && return _is_normalizable(m)
    # E|μ + σZ| ≤ |μ| + σ for standard Normal Z.
    d.ctor === Normal && _has_scalar_moments(m) || return false
    p, x = parameters(d), only(k.vars)
    σ = _normal_sd(p)
    return σ !== nothing && _linear_growth(get(p, :μ, 0.), x) && _linear_growth(σ, x)
end

function _iterated(f, m, k)
    _unary(k) && _can_iterate(f, m, k) || return nothing
    i = variable(:x)
    conditional = substitute(k.body, only(k.vars) => i)
    return _canonical(Integral(Lambda(i, Integral(f, conditional)), m))
end

function _integrate_finite(m, f)
    _support(m) === nothing && return nothing
    if !_unary(f)
        i = variable(:x)
        f = Lambda(i, f(i))
    end
    return _finite_loop(Sum, m, f, _state_value)
end
_state_value(m, i, value) = _weighted_value(Logarithmic(), LogDensity(m, i), value)

# Only claim moments for families for which both moments exist at all
# valid parameters. In a centered square, center the mean first and
# scale the standard deviation before squaring it.
function _scalar_moment(f, m::Dist)
    _unary(f) && _has_scalar_moments(m) || return nothing
    x, body = only(f.vars), f.body
    # Mass expressions convert weights to floating point.
    body isa SymCall && body.op === float && (body = only(body.args))
    squared = _square_argument(body)
    line = _affine_mean(squared === nothing ? body : squared, x)
    line === nothing && return nothing
    a, b = line
    if m.ctor === Normal
        p = parameters(m)
        μ, σ = get(p, :μ, 0.), _normal_sd(p)
        σ === nothing && return nothing
    else
        μ = SymCall(MeasureTheory.mean, (m,))
        σ = SymCall(MeasureTheory.std, (m,))
    end
    center = _affine_location(a, μ, b)
    squared === nothing && return center
    spread = _call(*, a, σ)
    return _call(+, _call(abs2, _call(float, center)), _call(abs2, _call(float, spread)))
end

# The mass of a joint or its second marginal integrates the mass of
# each conditional law. Take a finite sum directly in log space when
# log weights would disappear on conversion to ordinary weights.
function _kernel_mass(scale, m, k)
    _unary(k) || return nothing
    x = only(k.vars)
    if _support(m) !== nothing
        ℓ = total_mass(Logarithmic(), k.body)
        (ℓ isa LogMass || !(x in freevars(ℓ))) && return nothing
        z = _finite_logsum(m, Lambda(x, ℓ))
        return scale isa Linear ? exp(z) : z
    end
    w = total_mass(Linear(), k.body)
    (w isa Mass || !(x in freevars(w))) && return nothing
    return _weight_mass(scale, m, Lambda(x, w))
end
function _weight_mass(scale, m, f)
    _unary(f) || return nothing
    if scale isa Logarithmic && _support(m) !== nothing
        return _finite_logsum(m, Lambda(f.vars, SymCall(log, (f.body,))))
    end
    q = Integral(f, m)
    return scale isa Linear ? q : log(q)
end

const MASS_INTEGRAL_THEORY = @theory f m k c begin
    Mass(Weight(f, m)) => _weight_mass(Linear(), _term(_egraph, m), _term(_egraph, f))
    LogMass(Weight(f, m)) => _weight_mass(Logarithmic(), _term(_egraph, m), _term(_egraph, f))
    Mass(SymBind(m, k)) => _kernel_mass(Linear(), _term(_egraph, m), _term(_egraph, k))
    LogMass(SymBind(m, k)) => _kernel_mass(Logarithmic(), _term(_egraph, m), _term(_egraph, k))
    Mass(Joint(m, k, c)) => _kernel_mass(Linear(), _term(_egraph, m), _term(_egraph, k))
    LogMass(Joint(m, k, c)) => _kernel_mass(Logarithmic(), _term(_egraph, m), _term(_egraph, k))
end
_square_argument(_) = nothing
function _square_argument(t::SymCall)
    t.op === abs2 && return only(t.args)
    length(t.args) == 2 || return nothing
    a, b = t.args
    t.op === (^) && _is(b, 2) && return a
    t.op === (*) && isequal(a, b) && return a
    return nothing
end

function _integrate(f, m)
    m isa ZeroMeasure && return 0.
    if _unary(f) && _constant(f)
        value = f.body
        _is(value, 0) && return 0.
        return _apply_mass(w -> _weighted_value(Linear(), w, value),
                           ℓ -> _weighted_value(Logarithmic(), ℓ, value), m)
    end
    if m isa Dist
        moment = _scalar_moment(f, m)
        moment === nothing || return moment
    end
    return _integrate_finite(m, f)
end

const INTEGRAL_THEORY = @theory f m g k c x cs begin
    Integral(f, DiracTerm(x)) --> Apply(f, x)
    Integral(f, SymPushforward(g, m)) =>
        Integral(_compose(_term(_egraph, f), _term(_egraph, g)), _term(_egraph, m))
    Integral(f, SymBind(m, k)) => _iterated(_term(_egraph, f), _term(_egraph, m), _term(_egraph, k))
    Integral(f, Superpose(cs...)) =>
        _total([Integral(_term(_egraph, f), part) for part in _components(_egraph, cs)])
    Integral(f, Scale(c, m)) =>
        _integrate_weight(Linear(), _term(_egraph, f), _term(_egraph, c), _term(_egraph, m))
    Integral(f, Weight(c, m)) =>
        _integrate_weight(Linear(), _term(_egraph, f), _term(_egraph, c), _term(_egraph, m))
    Integral(f, LogWeight(c, m)) =>
        _integrate_weight(Logarithmic(), _term(_egraph, f), _term(_egraph, c), _term(_egraph, m))
    Integral(f, m) => _integrate(_term(_egraph, f), _prior(_egraph, m))
end
