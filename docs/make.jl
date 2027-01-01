using CrystalStructures
using Documenter

DocMeta.setdocmeta!(CrystalStructures, :DocTestSetup, :(using CrystalStructures); recursive=true)

# The page that runs in the browser is built by `web/build.jl` (Julia 1.14) into `src/browser`. CI builds it first; a local build of the documentation can do without.
const HAS_PAGE = isfile(joinpath(@__DIR__, "src", "browser", "build", "crystals.wasm"))
HAS_PAGE || get(ENV, "CI", "false") == "false" || error("the page for the browser was not built (see docs/web/README.md)")

makedocs(;
    modules=[CrystalStructures],
    authors="C. Brenhin Keller and contributors",
    sitename="CrystalStructures.jl",
    format=Documenter.HTML(;
        canonical="https://JuliaGeology.github.io/CrystalStructures.jl",
        edit_link="main",
        assets=String[],
    ),
    pages=[
        "Home" => "index.md",
        (HAS_PAGE ? ["In the browser" => "web.md"] : [])...,
        "Internals" => "internals.md",
    ],
)

deploydocs(;
    repo="github.com/JuliaGeology/CrystalStructures.jl",
    devbranch="main",
)
