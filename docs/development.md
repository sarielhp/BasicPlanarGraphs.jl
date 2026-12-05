# Development

## Build, gate, and tests

The project follows the Julia standards in `~/prog/standards/julia` and the
review-cycle contract in `~/prog/standards/workflow`; the settings live in
`tools/review_cycle.json`.

```bash
tools/build            # instantiate the environment and load the package
tools/gate             # audit, static analysis, examples, benchmark smoke, tests (with Aqua), build (~60 s)
tools/gate --full      # .. plus a standalone Aqua run
tools/gate --no-build  # .. without the build step
```

`tools/gate` runs, in order:

| Step | Command | What it checks |
|---|---|---|
| audit | `julia-audit --strict --include-tests src test examples benchmark` | nesting ≤ 4, cognitive complexity ≤ 15, method tiers (80 / 120 lines), file size, argument count, idiom and trap rules |
| static analysis | `julia-static-analysis src test examples benchmark` | every file parses, JuliaFormatter would change nothing, JET type inference, ExplicitImports |
| examples | `examples/test_planarity.jl --graph … --sizes 10,all` | the planarity example runs end to end on a 13-vertex wheel written by the gate: read, planarity test, embedding, output, separator, verification |
| pmfg example | `examples/pmfg_genes.jl --synthetic 60` | the PMFG example runs offline on 60 synthetic variables and matches one planarity test per pair |
| benchmark | `benchmark/run.jl --quick --reps=1` | the benchmark suites still run (no timing is asserted) |
| tests | `Pkg.test()` | the suite below, including `Aqua.test_all` |
| build | `tools/build` | the package still loads |

Or run the suite directly:

```bash
julia --project=. -e 'using Pkg; Pkg.test()'
```

Malformed input is rejected with `ArgumentError`, never by silently returning a
wrong object; if you add a path that cannot honour its contract, throw.

## Test suite

`test/runtests.jl` only includes the other files; each runs standalone and seeds
its generators.

| File | Covers |
|---|---|
| `embedding_test.jl` | construction and validation, cyclic-order equality, faces and `nfaces`, bridges and cut vertices, `dual`, Euler's formula, `Int32` element types |
| `triangulate_test.jl` | chord insertion, maximal-planarity counts, bridges and cut vertices, faces whose vertices are adjacent elsewhere, properties on sparse random graphs, rejection of non-planar inputs |
| `generators_test.jl` | vertex and edge counts, degrees, face counts, determinism under a seed |
| `separator_test.jl` | validity, balance and size on structured, random, sparse and disconnected graphs, `balance` handling, weighted separators, determinism |
| `separator_partition_test.jl` | the seven guarantees on structured, random, sparse, disconnected and isolated-vertex graphs, threshold extremes, weights, determinism and immutability, the induced-graph option |
| `separator_hierarchy_test.jl` | vertex ownership, balance, separation, preorder intervals, `O(1)` routing via `child_containing`, raw-rotation input, validation errors |
| `simplify_embedding_test.jl` | loop removal, minimum-key parallel-edge selection, dense vs sparse equivalence near `typemax(Int)`, malformed-input errors, `separator_hierarchy` integration |
| `cycle_separator_test.jl` | `cycle_separator` and `cycle_sides` on triangulations, tubes, bridges, cut vertices, large faces, winding-number rejection, linear scaling |
| `planarity_test.jl` | `is_planar` and `planar_embedding` against `Graphs.is_planar` on random graphs and the classical obstructions, Euler's formula on the result, recomputation of broken rotations, edge and vertex preservation, linear scaling |
| `drawing_test.jl` | integer coordinates inside the bounding box, distinct positions, no vertex on an edge, no crossing edges, the `2n-4 × (n-2)` bounds, components, trivial graphs, rejection of non-planar input |
| `coloring_test.jl` | proper 5-colorings checked edge by edge on the icosahedron, triangulations, thinned and disconnected graphs, tiny and `Int32` graphs, `K6`/`K8` rejected, running time |
| `edits_test.jl` | `delete_edge!`, `contract_edge!` (against plain edge-list contraction) and `add_edge_in_face!` (every pair of corners of small graphs), and the `Graphs.jl` algorithms on a `PlanarGraph` |
| `r_division_test.jl` | the guarantees of `r_division` on structured, random, sparse, hub and disconnected graphs, the boundary phase forced on a fully shared piece, running time |
| `blocks_test.jl` | `planar_blocks` against `Graphs.biconnected_components` and `articulation`, restricted rotations in cyclic order, isolated vertices, a path of a million vertices |
| `kuratowski_test.jl` | `kuratowski_subgraph` on planar graphs, `K5`, `K3,3`, named non-planar graphs, long subdivisions, random non-planar graphs and a grid with crossing diagonals: subgraph, branch structure, non-planarity and minimality |
| `positions_test.jl` | `embedding_from_positions`: counter-clockwise orientation, round trips through `grid_drawing`, integer/float/rational/big coordinates, rejected drawings |
| `svg_test.jl` | `write_svg`: element counts, coordinates and the y flip, file output, attribute escaping, errors |
| `graph_io_test.jl` | round trips for embedded and bare graphs, the file format, isolated vertices and empty graphs, every rejected input |
| `scaling_test.jl` | quadrupling `n` does not blow up the running time (generous factor for loaded machines) |

`examples/` is part of the checked code: the audit and the format check cover it,
and `tools/gate` runs `examples/test_planarity.jl` on a 13-vertex wheel that the
gate writes itself, so a broken example fails the gate without any network access.
`benchmark/` is audited and format-checked the same way, and the gate runs it once
with `--quick --reps=1` so that it cannot rot unnoticed; its timings are
machine-dependent, so none is asserted.

Two properties make the separator tests meaningful rather than circular:

- **Independent validation.** `check_separator` re-derives the partition check
  with `Graphs.jl` primitives only (`sort(vcat(A, B, C))`, edge endpoints by
  side), so it shares no code with the algorithm.
- **An optimal oracle.** `minimum_balanced_separator` enumerates every vertex
  subset for `n <= 16` and returns the smallest balanced separator, so the test
  can assert that the algorithm is never better than optimal — the direction that
  catches an invalid `C`.

The scaling test takes the fastest of five garbage-collected runs. It compares
`separator` on a `60 x 60` and a `120 x 120` grid and on random triangulations of
2000 and 8000 vertices (a factor of 30 for 4× the size), `cycle_separator` and
`triangulate` on ladders of 5000 and 80 000 columns, and `grid_drawing` and
`planar_embedding` on 20 000 and 320 000 isolated vertices (a factor of 80 for
16× the size, which a quadratic algorithm exceeds by far).

## The PMFG example

`examples/pmfg_genes.jl` downloads the GEO gene expression series GSE2034 (about
14 MB) into the cache, builds the PMFG of the correlations of the most variable
genes, and compares it with one planarity test per pair up to `--check` genes. See
[Planar maximally filtered graph](pmfg.md).

```bash
julia --project=. examples/pmfg_genes.jl                       # 300, 1000, 2000 genes
julia --project=. examples/pmfg_genes.jl --sizes 4000 --check 0
julia --project=. examples/pmfg_genes.jl --synthetic 60        # offline
```

## The planarity example

`examples/test_planarity.jl` is the end-to-end demo on real data: it downloads a
SNAP road network (TIGER/Line Pennsylvania, ~1.09M vertices), cleans the directed
listing into a pure undirected graph, then for 1000, 10,000, 100,000 induced
vertices and the whole graph tests planarity, computes and writes an embedding,
runs the separator and verifies it, printing the time and memory of every stage.
Generated files are cached under `/tmp/<user>/BasicPlanarGraphs/`.

```bash
julia --project=. examples/test_planarity.jl                 # the four sizes
julia --project=. examples/test_planarity.jl --sizes 1000,10000
julia --project=. examples/test_planarity.jl --dataset roadNet-TX
julia --project=. examples/test_planarity.jl --graph my.graph.txt   # offline
```

It never runs in CI (network download, several GiB at the full size); the gate
only runs the small `--graph` smoke test.

On an otherwise idle machine (58 GB RAM) the four sizes give:

| vertices | n | m | planar | check | embed | write | separator | \|C\| | balance |
|---|---|---|---|---|---|---|---|---|---|
| first 1000 | 1000 | 1276 | true | 0.00 s | 0.04 s | 0.00 s | 0.00 s | 0 | 50.6 % |
| first 10000 | 10000 | 14209 | true | 0.04 s | 0.05 s | 0.01 s | 0.11 s | 197 | 56.3 % |
| first 100000 | 100000 | 143993 | true | 0.53 s | 0.59 s | 0.13 s | 2.20 s | 2726 | 57.6 % |
| all | 1088092 | 1541898 | true | 8.42 s | 8.47 s | 1.16 s | 20.22 s | 2292 | 49.9 % |

Every separator is verified by the program itself (the three parts partition
`1:n`, no edge joins `A` and `B`, and each side is within `2/3 n`), and every
written embedding satisfies Euler's formula on every component. Peak resident
memory for the whole run is about 4 GiB.

## Benchmarks

`benchmark/run.jl` compares the public entry points that the documentation calls
linear on the same graph, and reports `separator`'s scaling separately. It is a
diagnostic, not a gate: the timings are wall-clock and machine-dependent, so
`tools/gate` and CI never run it. Methodology, the reference numbers and the
interpretation live in [`benchmark/README.md`](../benchmark/README.md).

```bash
julia --project=. benchmark/run.jl --quick          # smoke test
julia --project=. benchmark/run.jl                  # full survey
julia --project=. benchmark/run.jl --suite=phases   # internals of separator
```

## Documentation site

The pages in `docs/` are plain markdown and read as-is on GitHub. `docs/make.jl`
also builds them into a Documenter site: it copies them into `docs/staging/`
(git-ignored), makes `README.md` the index, and adds a page with every exported
docstring. The build fails on a broken cross-reference or an exported name without
a docstring.

```bash
julia --project=docs -e 'using Pkg; Pkg.instantiate()'   # once
julia --project=docs docs/make.jl                        # HTML in docs/build/
```

`.github/workflows/docs.yml` runs the same build on CI and deploys to GitHub Pages
(`gh-pages` branch) from `main` and from `v*` tags.

## Releases

A release is a Git tag plus a GitHub Release object whose notes are the
matching `CHANGELOG.md` section. Cut it with `tools/bump` (Ruby):

```bash
tools/bump --dry-run     # print the plan, change nothing
tools/bump               # third-digit bump (default), gate, commit, tag, push, Release
tools/bump --minor       # second digit, 0.1.0 -> 0.2.0
tools/bump --major       # 1.0.0, an explicit decision
```

The default increments the third digit (`0.1.0 -> 0.1.1`). `--minor` increments
the second digit (`0.1.0 -> 0.2.0`); `--major` (1.0.0) is an explicit decision.
The script refuses a dirty tree, a branch other than `main`, an existing tag, and an
empty `[Unreleased]` section; a failed gate rolls the edits back. It moves the
`[Unreleased]` entries under `## [X.Y.Z] - YYYY-MM-DD`, updates the comparison
links, runs `tools/gate`, commits `release: vX.Y.Z`, creates the annotated tag,
pushes both, and creates the GitHub Release with the same notes. `--no-push`
stops after the local commit and tag; `--no-github-release` leaves the Release
for later.

The package is not registered in the General registry and there is no plan to
register it for the foreseeable future; installation stays
`Pkg.add(url = "https://github.com/sarielhp/BasicPlanarGraphs.jl")`. CI never
creates a tag, a GitHub release, or a registry entry.

## CI

`.github/workflows/ci.yml` runs `Pkg.test()` through
`julia-actions/julia-runtest` on Linux (x64) for Julia 1.10 and the latest
release, with coverage from the latest-release job. `docs.yml` builds and
deploys the documentation site; `CompatHelper.yml` runs weekly and opens a pull
request when a dependency outgrows the `[compat]` bounds.

CI is fire-and-forget: pushing does not wait for the run.

```bash
tools/push             # push and print the run URL
tools/check_ci         # later: verdict for HEAD (0 green, 1 failed, 2 pending/unknown run, 3 unknown)
tools/check_ci --jobs  # .. with a per-job breakdown
```

## Style

- JuliaFormatter's default style (`.JuliaFormatter.toml`); formatting-only
  changes go in their own commit.
- Explicit imports (`using Graphs: ...`), typed struct fields, concrete
  containers, `!` on mutating functions.
- Library code throws; only scripts exit.
- Numerical behaviour is pinned by tests: a refactor that changes a result is a
  separate, deliberate change, not a cleanup.
