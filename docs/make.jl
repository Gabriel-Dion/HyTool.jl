# Build with:  julia --project=docs docs/make.jl
# (the first time: julia --project=docs -e 'using Pkg; Pkg.instantiate()')
using Documenter
using HyTool

# Figures produced by dev/compare_models.jl / dev/matlab/compare_models.m, copied next to the pages
# that show them so the docs build does not need MATLAB or CairoMakie.
const FIGSRC = joinpath(@__DIR__, "..", "dev", "comparison")
const FIGDST = joinpath(@__DIR__, "src", "assets")
for f in ("models_matlab.png", "models_julia.png", "models_overlay.png")
    src = joinpath(FIGSRC, "figures", f)
    isfile(src) && cp(src, joinpath(FIGDST, f); force=true)
end

makedocs(;
    sitename="HyTool.jl",
    modules=[HyTool],
    authors="Gabriel Dion",
    remotes=nothing,   # not a git repository yet; set repo/remotes once it is hosted
    format=Documenter.HTML(; prettyurls=get(ENV, "CI", "false") == "true"),
    pages=[
        "Home" => "index.md",
        "Workflow" => "workflow.md",
        "Models" => "models.md",
        "Differences from hytool" => "hytool.md",
        "Validation against hytool" => "validation.md",
        "API reference" => "api.md",
        "References" => "references.md",
    ],
    checkdocs=:exports,
    warnonly=[:missing_docs],
)
