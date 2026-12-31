using Documenter: DocMeta, doctest
using MeasureTheory

# Run the examples in the docstrings, the manual and the README, and compare their output
function run_doctests()
    DocMeta.setdocmeta!(MeasureTheory, :DocTestSetup, :(using MeasureTheory); recursive = true)
    # Allow for differences in the last few digits
    doctestfilters = [r"(?<=\d\.\d{8})\d+"]
    doctest(MeasureTheory; doctestfilters)

    # GitHub highlights `julia-repl` blocks, and Documenter only tests `jldoctest` blocks
    readme = read(joinpath(pkgdir(MeasureTheory), "README.md"), String)
    mktempdir() do dir
        write(joinpath(dir, "index.md"), replace(readme, "```julia-repl" => "```jldoctest readme"))
        doctest(dir, Module[]; doctestfilters, testset = "README")
    end
end

run_doctests()
