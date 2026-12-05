# Build the Documenter site from the plain-markdown pages in docs/.
#
# The pages stay readable on GitHub as they are: this script copies them into a
# staging directory (docs/staging, git-ignored), turns README.md into the site's
# index, points each page's "Edit on GitHub" link back at its original file,
# rewrites links that leave docs/ into GitHub URLs, and adds a generated page
# with every exported docstring.
#
#   julia --project=docs -e 'using Pkg; Pkg.instantiate()'
#   julia --project=docs docs/make.jl            # build into docs/build
#
# Deployment to GitHub Pages happens only on CI (deploydocs is a no-op locally).

using Documenter: Documenter, DocMeta, deploydocs, makedocs
using BasicPlanarGraphs: BasicPlanarGraphs

const REPO_URL = "https://github.com/sarielhp/BasicPlanarGraphs.jl"
const DOCS_DIR = @__DIR__
const STAGING = joinpath(DOCS_DIR, "staging")

# Site order follows the table in docs/README.md.
const PAGES = [
    "Home" => "index.md",
    "Embedding" => "embedding.md",
    "Planarity and embedding" => "planarity.md",
    "Grid drawing" => "drawing.md",
    "Separator" => "separator.md",
    "Cycle separator" => "cycle_separator.md",
    "r-division" => "r_division.md",
    "Hierarchy and simplification" => "hierarchy.md",
    "Coloring" => "coloring.md",
    "Separator partition" => "partition.md",
    "Planar maximally filtered graph" => "pmfg.md",
    "Generators and triangulation" => "generators.md",
    "Graph files" => "io.md",
    "API reference" => "api.md",
    "Docstrings" => "docstrings.md",
    "Development" => "development.md",
    "Written by an AI" => "ai.md",
    "Credits and sources" => "credits.md",
]

const DOCSTRINGS_PAGE = """
# Docstrings

Every exported or public name, rendered from its docstring.

```@autodocs
Modules = [BasicPlanarGraphs]
Private = false
```

## Public, not exported

```@docs
BasicPlanarGraphs.coordinates
BasicPlanarGraphs.width
BasicPlanarGraphs.height
```
"""

"""
    stage_page(name) -> String

Text of `docs/name` prepared for Documenter: an `EditURL` back to the original
file and repository-relative links (`../x`) turned into GitHub URLs.
"""
function stage_page(name::AbstractString)
    text = read(joinpath(DOCS_DIR, name), String)
    outside = SubstitutionString("]($REPO_URL/blob/main/\\1)")
    text = replace(text, r"\]\(\.\./([^)]*)\)" => outside)
    meta = "```@meta\nEditURL = \"../$name\"\n```\n\n"
    return meta * text
end

function stage_pages()
    rm(STAGING; force = true, recursive = true)
    mkpath(STAGING)
    for file in readdir(DOCS_DIR)
        endswith(file, ".md") || continue
        target = file == "README.md" ? "index.md" : file
        write(joinpath(STAGING, target), stage_page(file))
    end
    write(joinpath(STAGING, "docstrings.md"), DOCSTRINGS_PAGE)
    return nothing
end

stage_pages()
DocMeta.setdocmeta!(
    BasicPlanarGraphs,
    :DocTestSetup,
    :(using BasicPlanarGraphs);
    recursive = true,
)

makedocs(;
    sitename = "BasicPlanarGraphs.jl",
    modules = [BasicPlanarGraphs],
    repo = Documenter.Remotes.GitHub("sarielhp", "BasicPlanarGraphs.jl"),
    root = DOCS_DIR,
    source = "staging",
    build = "build",
    format = Documenter.HTML(;
        canonical = "https://sarielhp.github.io/BasicPlanarGraphs.jl",
        prettyurls = get(ENV, "CI", nothing) == "true",
    ),
    pages = PAGES,
    checkdocs = :exports,
)

deploydocs(; repo = "github.com/sarielhp/BasicPlanarGraphs.jl.git", devbranch = "main")
