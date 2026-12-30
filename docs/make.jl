using CrystalStructures
using Documenter

DocMeta.setdocmeta!(CrystalStructures, :DocTestSetup, :(using CrystalStructures); recursive=true)

makedocs(;
    modules=[CrystalStructures],
    authors="C. Brenhin Keller <cbkeller@dartmouth.edu> and contributors",
    sitename="CrystalStructures.jl",
    format=Documenter.HTML(;
        canonical="https://brenhinkeller.github.io/CrystalStructures.jl",
        edit_link="main",
        assets=String[],
    ),
    pages=[
        "Home" => "index.md",
    ],
)

deploydocs(;
    repo="github.com/brenhinkeller/CrystalStructures.jl",
    devbranch="main",
)
