# Planar maximally filtered graph

```julia
pmfg(weights; similarity = true) -> PlanarGraph{Int}
```

The planar maximally filtered graph (PMFG) of Tumminello, Aste, Di Matteo and
Mantegna (PNAS 102, 2005) is a sparse skeleton of a dense similarity matrix, such as
the correlations of stock returns or of gene expression profiles. It is the planar
counterpart of the minimum spanning tree: Kruskal's rule "keep the pair if the graph
stays acyclic" becomes "keep the pair if the graph stays planar".

## Input and output

- `weights` is a symmetric `n × n` real matrix; entry `(i, j)` is the strength of the
  pair `{i, j}`. The diagonal is ignored; every off-diagonal entry must be finite,
  and the symmetry exact (`w[i, j] == w[j, i]`, so round a matrix computed in two
  halves first). Indices are 1-based.
- `similarity = true` (the default) takes larger weights first, as for correlations;
  `similarity = false` takes smaller ones first, as for distances.
- The result is a `PlanarGraph{Int}` on the vertices `1:n` with a planar embedding.
  For `n >= 3` it has `3n - 6` edges, so it is a triangulation, and it contains the
  maximum (for distances, minimum) spanning tree. For `n <= 2` it is that tree.

Weights are compared in their own type with `<` and `==`: integers above `2^53` or
rationals that would round to the same `Float64` stay distinct, and `-0.0` equals
`0.0`. Equal weights are taken in the order of the pairs `(i, j)`, `i < j`, sorted
by `j` and then by `i`. The result is deterministic.

```julia
using Graphs, BasicPlanarGraphs, Statistics

x = randn(50, 300)              # 50 variables, 300 samples
g = pmfg(cor(x; dims = 2))      # PlanarGraph: 50 vertices, 144 edges
is_planar_embedding(g)          # true
```

## The definition, and what is computed

The PMFG takes the pairs from the strongest to the weakest and keeps each one whose
addition leaves the graph planar, until it has `3n - 6` edges. Done literally, as in
`Graphs.planar_maximally_filtered_graph`, that is one planarity test per pair:
`O(n)` per test, `O(n^3)` in all (or worse, with a quadratic test). `pmfg` returns the
same graph, which the tests check pair by pair against that definition, but on
real data decides almost every pair without a test:

1. **The spanning tree first.** Every pair that joins two components keeps the graph
   planar, so the greedy order accepts exactly Kruskal's edges.
2. **Insertion into a face.** The current graph is kept with an embedding. When the
   two ends of a pair share a face, the edge goes into that face; the graph is
   clearly still planar.
3. **Rejection by certificate.** A *rigid core* is a 3-connected subgraph: a `K4`,
   grown by every vertex with at least three neighbours in it, and merged with any
   other core it shares three vertices with (the union of two 3-connected graphs
   sharing three vertices is 3-connected). By Whitney's theorem its embedding is
   unique, so it is the restriction of the current one. Each component of the graph
   minus the core (a *bridge*) lies inside one face of the core and touches it at its
   attachments. Adding the pair `uv` merges the attachments of `u` and of `v` (a
   vertex of the core is its own attachment), so if no face of the core holds them
   all, the graph plus `uv` is not planar. This is the admissible-face test of the
   Demoucron–Malgrange–Pertuiset planarity algorithm. Cores and bridges are kept up
   to date incrementally: an edge inside a core splits one of its faces, an edge
   between bridges unites them (union-find), and only a core that gains vertices is
   rebuilt.
4. **A full test.** A pair that no core rejects and that fits no face of the current
   embedding gets a planarity test of the whole graph; when it passes, the graph is
   re-embedded.

Steps 2 and 3 never make a decision the definition would not, so the result is
exactly the greedy PMFG.

## Cost

There is no worst-case bound better than the definition's `O(n^3)`: the certificates
of step 3 are sufficient conditions, and a pair they miss costs a full test. In any
case the pairs are sorted, `O(n^2 log n)`, and most of them are read before the graph
is complete, so `O(n^2)` time and memory is the floor.

The saving depends on the data. Correlations of real measurements are clustered,
rigid cores form early and certify nearly every rejection (the table below). On
structureless inputs few cores form: at `n = 400` independent uniform weights still
need 56,509 full tests out of 76,407 pairs read, and distances along a cycle or a
grid are similar, so `pmfg` takes about as long as one test per pair (8–9 s), while
factor-model correlations of the same size need 376 tests (0.17 s against 2.0 s).

Measured on the gene expression data of the example below (the `n` most variable
probes of GEO series GSE2034, Pearson correlation), with the same graph from all three:

| `n` | Graphs.jl | one test per pair, this package's test | `pmfg` | full tests in `pmfg` |
|---|---|---|---|---|
| 100 | 0.49 s | 0.04 s | 0.02 s | |
| 300 | 29.7 s | 1.40 s | 0.09 s | 29 + 263 re-embeddings |
| 500 | 206 s | 7.2 s | 0.24 s | |
| 1,000 | | 77 s | 1.1 s | 216 + 930 re-embeddings |
| 4,000 | | | 20 s | 1,290 + 3,926 re-embeddings |

At 1,000 variables the definition takes 345,840 planarity tests; `pmfg` takes 1,146.
Graphs.jl's test is quadratic, so its PMFG grows about as `n^4`.

## Example on real data

`examples/pmfg_genes.jl` downloads a gene expression series from NCBI GEO, takes the
most variable genes, and computes the PMFG of their correlation matrix, checking it
against one planarity test per pair for small sizes:

```bash
julia --project=. examples/pmfg_genes.jl                 # 300, 1000 and 2000 genes
julia --project=. examples/pmfg_genes.jl --sizes 500,4000
julia --project=. examples/pmfg_genes.jl --help
```

## References

- M. Tumminello, T. Aste, T. Di Matteo, R. N. Mantegna, *A tool for filtering
  information in complex systems*, PNAS 102 (2005) 10421–10426.
- G. Demoucron, Y. Malgrange, R. Pertuiset, *Graphes planaires: reconnaissance et
  construction de représentations planaires topologiques*, Revue Française de
  Recherche Opérationnelle 8 (1964) 33–47.
- H. Whitney, *Congruent graphs and the connectivity of graphs*, American Journal of
  Mathematics 54 (1932) 150–168.
