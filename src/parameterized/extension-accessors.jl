# The extensions for Distributions and TransformVariables still use these names

_categorical_norm_probs(d) = (category_probs(d), true, nothing, nothing)
_multinomial_norm_probs(d) = category_probs(d)
_dirichlet_alpha(d) = concentration(d)
_dirmult_alpha(d) = concentration(d)
_dirichlet_len(d) = _simplex_size(d)
_invgamma_shape_scale(d) = (shapeof(d), scalevalue(scaleof(d)))
_rayleigh_sigma(d) = scalevalue(scaleof(d))
_lognormal_params(d) = _mean_std_logscale(normalof(d))
_logitnormal_params(d) = _mean_std_logscale(normalof(d))
_mean_std_logscale(z) = (mean(z), std(z), logscale(scaleof(z)))
_wishart_dim(d) = _matrix_size(d)
_invwishart_dim(d) = _matrix_size(d)
_wishart_scale_matrix(d) = scatter_matrix(d)
_invwishart_scale_matrix(d) = scatter_matrix(d)

# `distproxy` finds these through their `proxy`
MeasureBase.proxy(d::Union{Normal{(:μ, :σ²)},Normal{(:μ, :τ)}}) = Normal(d.μ, scalevalue(scaleof(d)))
