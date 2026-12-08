# BasicPlanarGraphs.jl — planar graph algorithms in Julia

[![CI](https://github.com/sarielhp/BasicPlanarGraphs.jl/actions/workflows/ci.yml/badge.svg)](https://github.com/sarielhp/BasicPlanarGraphs.jl/actions/workflows/ci.yml)
[![codecov](https://codecov.io/gh/sarielhp/BasicPlanarGraphs.jl/graph/badge.svg)](https://codecov.io/gh/sarielhp/BasicPlanarGraphs.jl)
[![Docs](https://img.shields.io/badge/docs-dev-blue.svg)](https://sarielhp.github.io/BasicPlanarGraphs.jl/dev/)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

A Julia library for planar graphs with a combinatorial embedding, built on
[Graphs.jl](https://github.com/JuliaGraphs/Graphs.jl).

## Features

1. **Embedded planar graphs**: `PlanarGraph`, rotation systems, faces, duals and
   embedding-preserving edits ([Embedding](docs/embedding.md)).
2. **Linear-time planarity testing and embedding** with the Left-Right test:
   `is_planar_linear` is `O(n + m)` and iterative — fine on a million-vertex
   road network — whereas `Graphs.is_planar` is quadratic and recursive,
   overflowing the stack on large paths ([Planarity](docs/planarity.md)).
3. **Non-planarity certificates**: a minimal `K5` or `K3,3` subdivision
   ([Planarity](docs/planarity.md)).
4. **Lipton–Tarjan planar separator**, weighted or not, in `O(n)` time with at most
   `2√(2n)` separator vertices ([Separator](docs/separator.md)).
5. **Cycle separator** of Har-Peled and Nayyeri: a simple cycle of `O(√n)` vertices
   in a triangulation ([Cycle separator](docs/cycle_separator.md)).
6. **Separator partitions, r-divisions and separator hierarchies**
   ([Partition](docs/partition.md), [r-division](docs/r_division.md),
   [Hierarchy](docs/hierarchy.md)).
7. **Planar maximally filtered graph** (PMFG) of a correlation matrix: exact, and
   orders of magnitude faster on real data than `Graphs.jl` (~860× faster at
   `n = 500` on gene expression correlations) or one linear planarity test per
   pair ([PMFG](docs/pmfg.md)).
8. **Straight-line grid drawings** on an `O(n) × O(n)` grid, with SVG output
   ([Grid drawing](docs/drawing.md)).
9. **Five-coloring** of planar graphs ([Coloring](docs/coloring.md)).
10. **Triangulation, generators and a text file format** for graphs and embeddings
    ([Generators](docs/generators.md), [Graph files](docs/io.md)).

Except for planarity testing and PMFG, none of these features are available in
`Graphs.jl`.

## Installation

Requires Julia 1.10 or later.

```julia
using Pkg
Pkg.add("BasicPlanarGraphs")
```

Until the General registry has the package, install it from the repository with
`Pkg.add(url = "https://github.com/sarielhp/BasicPlanarGraphs.jl")`.

```julia
using Graphs, BasicPlanarGraphs

g = random_triangulation(1000)
A, B, C = separator(g)         # no edge between A and B, both at most 2n/3
```

## More

- [Documentation](docs/README.md), also as a
  [website](https://sarielhp.github.io/BasicPlanarGraphs.jl/dev/), with the
  [API reference](docs/api.md).
- [This code was written by an AI](docs/ai.md): the tests are the guarantee, not
  the prose.
- [Credits and sources](docs/credits.md) for the algorithms and reference
  implementations.
- [Development](docs/development.md): the quality gate, the tests, the examples
  on real data, CI. Release history: [CHANGELOG.md](CHANGELOG.md).

MIT licensed, see [LICENSE](LICENSE).
