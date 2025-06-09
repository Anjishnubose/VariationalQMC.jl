using VariationalQMC
using Documenter

DocMeta.setdocmeta!(VariationalQMC, :DocTestSetup, :(using VariationalQMC); recursive=true)

makedocs(;
    modules=[VariationalQMC],
    authors="Anjishnu Bose",
    sitename="VariationalQMC.jl",
    format=Documenter.HTML(;
        canonical="https://Anjishnubose.github.io/VariationalQMC.jl",
        edit_link="master",
        assets=String[],
    ),
    pages=[
        "Home" => "index.md",
    ],
)

deploydocs(;
    repo="github.com/Anjishnubose/VariationalQMC.jl",
    devbranch="master",
)
