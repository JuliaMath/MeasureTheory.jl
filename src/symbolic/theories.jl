# Modular equational theories (`Metatheory` v3 `ale/3.0`) and binder-aware
# equivalence injectors for `MeasureTheory.Symbolic`.

using Metatheory
using LogExpFunctions: logistic

# Algebra & link canonicalization rules for `EGraph{SymTerm}`
const ALGEBRA_THEORY = @theory x y a b begin
    x + 0 --> x
    0 + x --> x
    x - 0 --> x
    x + 0.0 --> x
    0.0 + x --> x
    x - 0.0 --> x
    x * 1 --> x
    1 * x --> x
    x / 1 --> x
    x * 0 --> 0
    0 * x --> 0
    -(-x) --> x
    exp(log(x)) --> x
    exp(0) --> 1
    exp(0.0) --> 1.0
    log(1) --> 0
    log(1.0) --> 0.0

    # Logistic link forms
    inv(1 + exp(-x)) == logistic(x)
    1 / (1 + exp(-x)) == logistic(x)
    exp(x) / (1 + exp(x)) == logistic(x)
end

const CONE_WEIGHT_THEORY = @theory μ f g a b begin
    Scale(1, μ) --> μ
    Scale(1.0, μ) --> μ
    Scale(0, μ) --> ZeroMeasure()
    Scale(0.0, μ) --> ZeroMeasure()
    Scale(a, Scale(b, μ)) == Scale(a * b, μ)

    LogWeight(0, μ) --> μ
    LogWeight(0.0, μ) --> μ
    LogWeight(a::Number, LogWeight(b::Number, μ)) == LogWeight(a + b, μ)
end

const PUSHFORWARD_PRODUCT_THEORY = @theory μ ν f x c begin
    SymPushforward(f, DiracTerm(x)) --> DiracTerm(Apply(f, x))
    Normalize(Normalize(μ)) --> Normalize(μ)
    Normalize(LogWeight(c::Number, μ)) --> Normalize(μ)
    Normalize(Product(μ, ν)) == Product(Normalize(μ), Normalize(ν))
end

const MASS_MARGINAL_THEORY = @theory μ ν f n c x dom begin
    Mass(ZeroMeasure()) --> 0
    LogMass(ZeroMeasure()) --> -Inf
    Mass(DiracTerm(x)) --> 1
    LogMass(DiracTerm(x)) --> 0.0
    Mass(LebesgueTerm(MeasureBase.ℝ)) --> Inf
    LogMass(LebesgueTerm(MeasureBase.ℝ)) --> Inf
    Mass(LebesgueTerm(MeasureBase.RealValues())) --> Inf
    LogMass(LebesgueTerm(MeasureBase.RealValues())) --> Inf
    Mass(CountingTerm(MeasureBase.ℤ)) --> Inf
    LogMass(CountingTerm(MeasureBase.ℤ)) --> Inf
    Mass(CountingTerm(MeasureBase.IntegerValues())) --> Inf
    LogMass(CountingTerm(MeasureBase.IntegerValues())) --> Inf

    Mass(SymPushforward(f, μ)) --> Mass(μ)
    LogMass(SymPushforward(f, μ)) --> LogMass(μ)
    Mass(HalfTerm(μ)) == Mass(μ)
    LogMass(HalfTerm(μ)) == LogMass(μ)
    Mass(Product(μ, ν)) == Mass(μ) * Mass(ν)
    LogMass(Product(μ, ν)) == LogMass(μ) + LogMass(ν)
    Mass(Power(μ, n)) == Mass(μ)^n
    LogMass(Power(μ, n)) == n * LogMass(μ)
    Mass(Scale(c, μ)) == c * Mass(μ)
    LogMass(Scale(c, μ)) == log(c) + LogMass(μ)
    Mass(LogWeight(c::Number, μ)) == exp(c) * Mass(μ)
    LogMass(LogWeight(c::Number, μ)) == c + LogMass(μ)

    # Mass-preserving tuple product marginals
    Marginal(Product(μ, ν), 1) --> Scale(Mass(ν), μ)
    Marginal(Product(μ, ν), 2) --> Scale(Mass(μ), ν)
end

const REFERENCE_REL_THEORY = @theory μ ν μ1 μ2 ν1 ν2 f c x x1 x2 begin
    LogDensityRel(LogWeight(c::Number, μ), μ, x) --> c
    LogDensityRel(LogWeight(f, μ), μ, x) --> Apply(f, x)
    LogDensityRel(Scale(c, μ), μ, x) --> log(c)
    LogDensity(LogWeight(c::Number, μ), x) == c + LogDensity(μ, x)
    LogDensity(LogWeight(f, μ), x) == Apply(f, x) + LogDensity(μ, x)
    LogDensityRel(Product(μ1, μ2), Product(ν1, ν2), TupleTerm(x1, x2)) ==
        LogDensityRel(μ1, ν1, x1) + LogDensityRel(μ2, ν2, x2)
end

const STATISTICAL_LINK_THEORY = @theory η μ s τ n begin
    Bernoulli(kw(:p, logistic(η))) == Bernoulli(kw(:logitp, η))
    Binomial(kw(:n, n), kw(:p, logistic(η))) ==
        Binomial(kw(:logitp, η), kw(:n, n))
    Normal(kw(:μ, μ), kw(:σ, exp(s))) ==
        Normal(kw(:logσ, s), kw(:μ, μ))
    Normal(kw(:σ, exp(s))) ==
        Normal(kw(:logσ, s))
    Normal(kw(:μ, μ), kw(:σ, inv(sqrt(τ)))) ==
        Normal(kw(:μ, μ), kw(:τ, τ))
    Normal(kw(:μ, μ), kw(:σ, 1 / sqrt(τ))) ==
        Normal(kw(:μ, μ), kw(:τ, τ))
    Poisson(kw(:λ, exp(η))) ==
        Poisson(kw(:logλ, η))
    Exponential(kw(:λ, exp(η))) ==
        Exponential(kw(:logλ, η))
    Exponential(kw(:β, exp(η))) ==
        Exponential(kw(:logβ, η))
end

const DEFAULT_THEORY_NAMES = (
    :algebra,
    :cone_weight,
    :pushforward_product,
    :mass_marginal,
    :indexed_product,
    :reference_rel,
    :statistical,
)

function assemble_egraph_theory(names = DEFAULT_THEORY_NAMES)::Vector{RewriteRule}
    rules = RewriteRule[]
    :algebra in names && append!(rules, ALGEBRA_THEORY)
    :cone_weight in names && append!(rules, CONE_WEIGHT_THEORY)
    :pushforward_product in names && append!(rules, PUSHFORWARD_PRODUCT_THEORY)
    :mass_marginal in names && append!(rules, MASS_MARGINAL_THEORY)
    :reference_rel in names && append!(rules, REFERENCE_REL_THEORY)
    :statistical in names && append!(rules, STATISTICAL_LINK_THEORY)
    return rules
end

###############################################################################
# Guarded binder-aware transformations & exact measure equivalences

_index_set_length(r::AbstractRange) = length(r)
_index_set_length(r::AbstractArray) = length(r)
function _index_set_length(c::SymCall)
    if c.op === Colon() && length(c.args) == 2 && c.args[1] == 1
        return c.args[2]
    elseif c.op === Base.eachindex && length(c.args) == 1
        return SymCall(Base.length, Any[c.args[1]])
    end
    return SymCall(Base.length, Any[c])
end
_index_set_length(x) = SymCall(Base.length, Any[x])

# Fold concrete numeric arithmetic so `1 * 1 => 1`, `Inf * 1 => Inf`, `0.0 + 0.0 => 0.0`, etc.
function _fold_constants(t)
    if t isa SymCall
        args = Any[_fold_constants(a) for a in t.args]
        if all(a -> a isa Number, args) &&
           t.op in ((+), (-), (*), (/), (^), exp, log, sqrt, inv, abs, abs2)
            val = t.op(args...)
            return val
        elseif t.op === (+) && length(args) == 2
            (args[1] isa Number && iszero(args[1])) && return args[2]
            (args[2] isa Number && iszero(args[2])) && return args[1]
        elseif t.op === (*) && length(args) == 2
            if (args[1] isa Number && args[1] == 1)
                return args[2]
            elseif (args[2] isa Number && args[2] == 1)
                return args[1]
            elseif (args[1] isa Number && iszero(args[1]) && !(args[2] isa Number && isinf(args[2])))
                return zero(args[1])
            elseif (args[2] isa Number && iszero(args[2]) && !(args[1] isa Number && isinf(args[1])))
                return zero(args[2])
            end
        end
        return SymCall(t.op, args)
    elseif t isa Lambda
        return Lambda(t.vars, _fold_constants(t.body))
    elseif t isa SymTerm && TI.isexpr(t)
        op = TI.operation(t)
        return _build_symterm(op, Any[_fold_constants(a) for a in TI.arguments(t)])
    end
    return t
end

# Extract `(μ_expr, σ_var_expr)` from a `Dist(Normal, ...)` in `(μ, σ)` / `(μ, σ²)` / `()` form
function _extract_normal_mean_var(d)::Union{Tuple{Any,Any},Nothing}
    d isa Dist && d.ctor === MeasureTheory.Normal && _valid_dist_domain(d) || return nothing
    kws = _dist_kw_dict(d)
    μ_ex = get(kws, :μ, 0.0)
    var_ex = if haskey(kws, :σ²)
        kws[:σ²]
    elseif haskey(kws, :σ)
        s = kws[:σ]
        s isa Number ? s^2 : s^2
    elseif haskey(kws, :logσ)
        exp(2 * kws[:logσ])
    elseif haskey(kws, :τ)
        inv(kws[:τ])
    else
        1.0
    end
    return (μ_ex, var_ex)
end

# Extract Beta `(α, β)` and Binomial `(n, p)` when valid
function _extract_beta_params(d)::Union{Tuple{Any,Any},Nothing}
    d isa Dist && d.ctor === MeasureTheory.Beta && _valid_dist_domain(d) || return nothing
    kws = _dist_kw_dict(d)
    (haskey(kws, :α) && haskey(kws, :β)) || return nothing
    return (kws[:α], kws[:β])
end

function _extract_binomial_params(d)::Union{Tuple{Any,Any},Nothing}
    d isa Dist && d.ctor === MeasureTheory.Binomial && _valid_dist_domain(d) || return nothing
    kws = _dist_kw_dict(d)
    (haskey(kws, :n) && haskey(kws, :p)) || return nothing
    return (kws[:n], kws[:p])
end

# Recognize coordinate projection maps `@λ x -> x[i]` or `@λ tr -> tr.field`
function _match_projection_lambda(fn)::Union{Int,Symbol,Nothing}
    fn isa Lambda && length(fn.vars) == 1 || return nothing
    v = fn.vars[1]
    b = fn.body
    if b === v
        return 0 # identity map
    elseif b isa GetField && b.obj === v
        return b.field
    elseif b isa GetIndex && b.arr === v && length(b.indices) == 1 && b.indices[1] isa Integer
        return Int(b.indices[1])
    end
    return nothing
end

# Unwrap single-site `NamedProduct((x = μ,))` -> `(:x, μ)`
function _unwrap_single_named(m)::Union{Tuple{Symbol,Any},Nothing}
    if m isa NamedProduct && length(m.names) == 1
        return (m.names[1], m.factors[1])
    end
    return nothing
end

# Match a 2-stage tuple OR `:merge` named joint `(x ~ prior; y ~ lik(x))` ->
# `(x_var, prior_dist, y_dist, x_name_or_nothing, y_name_or_nothing)`
function _match_two_stage_joint(j::Joint)
    j.kernel isa Lambda && length(j.kernel.vars) == 1 || return nothing
    kv = j.kernel.vars[1]
    if j.combinator === :tuple
        return (kv, j.base, j.kernel.body, nothing, nothing)
    elseif j.combinator === :merge
        s1 = _unwrap_single_named(j.base)
        s2 = _unwrap_single_named(j.kernel.body)
        (s1 === nothing || s2 === nothing) && return nothing
        x_name, prior_d = s1
        y_name, raw_lik = s2
        # Inside a `:merge` joint, `j.kernel` receives `tr` (a 1-field NamedTuple `(x = ...,)`)
        # so references `GetField(kv, x_name)` refer directly to a fresh scalar variable `x_scalar`!
        x_scalar = variable(x_name)
        lik_d = _replace_field_access(raw_lik, kv, x_name, x_scalar)
        # Ensure `kv` isn't used in any other unreplaced way
        kv in freevars(lik_d) && return nothing
        return (x_scalar, prior_d, lik_d, x_name, y_name)
    end
    return nothing
end

function _replace_field_access(t, obj_var::Variable, fname::Symbol, replacement::Variable)
    if t isa GetField && t.obj === obj_var && t.field === fname
        return replacement
    elseif t isa Lambda
        obj_var in t.vars && return t
        return Lambda(t.vars, _replace_field_access(t.body, obj_var, fname, replacement))
    elseif t isa SymTerm && TI.isexpr(t)
        op = TI.operation(t)
        return _build_symterm(op, Any[_replace_field_access(a, obj_var, fname, replacement) for a in TI.arguments(t)])
    end
    return t
end

# Guarded disintegration of a 2-stage `Joint` along secondary coordinate (`2` or `y_name`):
# returns `Lambda(obs_var, unnormalized_posterior)`!
function _disintegrate_joint_secondary(j::Joint, target, ref)::Union{Lambda,Nothing}
    m = _match_two_stage_joint(j)
    if m !== nothing
        x_var, prior_d, lik_d, x_name, y_name = m
        matches_target = (j.combinator === :tuple && target == 2) ||
                         (j.combinator === :merge && target === y_name)
        matches_target || return nothing

        # Case 1: Beta-Binomial exact evidence-preserving disintegration (Slice D)
        bp = _extract_beta_params(prior_d)
        bnp = _extract_binomial_params(lik_d)
        if bp !== nothing && bnp !== nothing && bnp[2] === x_var
            a, b = bp
            n_trials = bnp[1]
            if !(x_var in freevars(n_trials)) &&
               (ref === :auto || ref isa CountingTerm)
                k_var = variable(y_name === nothing ? :k : y_name)
                bb_dist = tosym(MeasureTheory.BetaBinomial(n_trials, a, b))
                post_beta = tosym(MeasureTheory.Beta(a + k_var, b + n_trials - k_var))
                post_meas = x_name === nothing ? post_beta : NamedProduct((x_name,), Any[post_beta])
                ev = LogDensity(bb_dist, k_var)
                return Lambda(k_var, LogWeight(ev, post_meas))
            end
        end

        # Case 2: 1D Linear-Gaussian exact evidence-preserving disintegration (Slice E)
        np1 = _extract_normal_mean_var(prior_d)
        np2 = _extract_normal_mean_var(lik_d)
        if np1 !== nothing && np2 !== nothing
            m0, s2 = np1
            μ_y, t2 = np2
            if μ_y === x_var && !(x_var in freevars(t2)) &&
               (ref === :auto || ref isa LebesgueTerm)
                y_var = variable(y_name === nothing ? :y : y_name)
                tot_var = _fold_constants(s2 + t2)
                marg_norm = Dist(MeasureTheory.Normal, KwArg[kw(:μ, m0), kw(:σ, sqrt(tot_var))], Any[])
                μ_post = _fold_constants((m0 * t2 + y_var * s2) / tot_var)
                σ_post = sqrt(_fold_constants((s2 * t2) / tot_var))
                post_norm = Dist(MeasureTheory.Normal, KwArg[kw(:μ, μ_post), kw(:σ, σ_post)], Any[])
                post_meas = x_name === nothing ? post_norm : NamedProduct((x_name,), Any[post_norm])
                ev = LogDensity(marg_norm, y_var)
                return Lambda(y_var, LogWeight(ev, post_meas))
            end
        end

        if j.combinator === :tuple
            y_var = variable(:y)
            return Lambda(y_var, LogWeight(Lambda(x_var, LogDensity(lik_d, y_var)), prior_d))
        end
    end

    # General `:merge` Bayes' rule fallback for multi-site priors `prior_nt ⋉ (tr -> (; y = lik(tr)))`
    if j.combinator === :merge && j.kernel isa Lambda && length(j.kernel.vars) == 1
        tr_var = j.kernel.vars[1]
        s2_orig = _unwrap_single_named(j.kernel.body)
        if s2_orig !== nothing && s2_orig[1] === target
            y_var = variable(target)
            return Lambda(y_var, LogWeight(Lambda(tr_var, LogDensity(s2_orig[2], y_var)), j.base))
        end
        # Multi-observation secondary block `(; y1 = d1(tr), y2 = d2(tr))` conditioned on all of them
        if j.kernel.body isa NamedProduct && target === j.kernel.body.names
            np_obs = j.kernel.body::NamedProduct
            obs_nt_var = variable(:obs)
            terms = Any[LogDensity(np_obs.factors[i], GetField(obs_nt_var, np_obs.names[i])) for i in eachindex(np_obs.names)]
            ll_sum = foldl((a, b) -> a + b, terms)
            return Lambda(obs_nt_var, LogWeight(Lambda(tr_var, ll_sum), j.base))
        end
    end
    return nothing
end
