using Documenter
using MeasureTheory

DocMeta.setdocmeta!(MeasureBase, :DocTestSetup, :(using MeasureBase); recursive = true)
DocMeta.setdocmeta!(MeasureTheory, :DocTestSetup, :(using MeasureTheory); recursive = true)

pages = [
    "Home" => "index.md",
    "Tutorials" => [
        "Standardized metavariables" => "metavariables.md",
        "Adding a new measure" => "adding.md",
        "AffinePushfwd transformations" => "affine.md",
        "Variate transformations" => "vartransform.md",
    ],
    "API Reference" => [
        "MeasureBase" => "api_measurebase.md",
        "MeasureTheory" => "api_measuretheory.md",
        "Index" => "api_index.md",
    ],
]

makedocs(;
    modules = [MeasureBase, MeasureTheory],
    authors = "Chad Scherrer <chad.scherrer@gmail.com> and contributors",
    sitename = "MeasureTheory.jl",
    doctest = false,
    warnonly = [:missing_docs, :cross_references],
    format = Documenter.HTML(;
        prettyurls = get(ENV, "CI", "false") == "true",
        canonical = "https://JuliaMath.github.io/MeasureTheory.jl/stable/",
        assets = String[],
        size_threshold = 512 * 1024,
    ),
    pages = pages,
)

deploydocs(; repo = "github.com/JuliaMath/MeasureTheory.jl", devbranch = "main")
