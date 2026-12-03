# Build with:  julia --project=docs docs/make.jl
# (the first time: julia --project=docs -e 'using Pkg; Pkg.instantiate()')
using Documenter
using HyTool

makedocs(;
    sitename="HyTool.jl",
    modules=[HyTool],
    authors="Gabriel Dion",
    repo=Remotes.GitHub("Gabriel-Dion", "HyTool.jl"),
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

# Publish to GitHub Pages; only acts on GitHub Actions (skipped when building locally)
deploydocs(; repo="github.com/Gabriel-Dion/HyTool.jl.git", devurl="latest")
