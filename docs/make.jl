using Documenter
using MeasureTheory

DocMeta.setdocmeta!(MeasureBase, :DocTestSetup, :(using MeasureBase); recursive = true)
DocMeta.setdocmeta!(MeasureTheory, :DocTestSetup, :(using MeasureTheory); recursive = true)

pages = [
    "Home" => "index.md",
    "Manual" => [
        "Standardized Metavariables" => "metavariables.md",
        "Parameterized Distributions" => "distributions.md",
        "Combinators & Decorators" => "combinators.md",
        "Sequential & Projective Processes" => "processes.md",
        "Bayesian Nonparametrics" => "nonparametrics.md",
    ],
    "Tutorials & Theory" => [
        "Example: A Rain Gauge" => "rain-gauge.md",
        "Faster Log-Densities" => "staging.md",
        "Affine Transformations" => "affine.md",
        "Variate & Parameter Transforms" => "vartransform.md",
        "Adding a New Measure" => "adding.md",
    ],
    "API Reference" => [
        "MeasureTheory" => "api_measuretheory.md",
        "Symbolic" => "api_symbolic.md",
        "MeasureBase" => "api_measurebase.md",
        "Index" => "api_index.md",
    ],
]

makedocs(;
    modules = [MeasureBase, MeasureTheory],
    authors = "Chad Scherrer <chad.scherrer@gmail.com> and contributors",
    sitename = "MeasureTheory.jl",
    doctest = false,
    warnonly = [:missing_docs],
    format = Documenter.HTML(;
        prettyurls = get(ENV, "CI", "false") == "true",
        canonical = "https://JuliaMath.github.io/MeasureTheory.jl/stable/",
        assets = String[],
        size_threshold = 512 * 1024,
        size_threshold_warn = 512 * 1024,
    ),
    pages = pages,
)

deploydocs(; repo = "github.com/JuliaMath/MeasureTheory.jl", devbranch = "main")
