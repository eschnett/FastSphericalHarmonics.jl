# Generate documentation with this command (requires Julia 1.11 or later):
# julia --project=docs -e 'using Pkg; Pkg.instantiate()'
# julia --project=docs docs/make.jl

using Documenter
using FastSphericalHarmonics

makedocs(; sitename="FastSphericalHarmonics",
         format=Documenter.HTML(;
                                canonical="https://eschnett.github.io/FastSphericalHarmonics.jl/stable/"),
         modules=[FastSphericalHarmonics])

deploydocs(; repo="github.com/eschnett/FastSphericalHarmonics.jl.git",
           devbranch="main", push_preview=true)
