# API reference

Every name exported by `BasicPlanarGraphs`, with its signature, what it returns,
and the errors it raises. Internal helpers (`DartGraph` and friends) are not
exported; they are described in [Embedding](embedding.md#the-dart-core).

```julia
using Graphs, BasicPlanarGraphs
```

## Types

### `PlanarGraph{T<:Integer}`

Undirected simple planar graph plus a combinatorial embedding.

| Constructor | Result |
|---|---|
| `PlanarGraph(graph::SimpleGraph{T}, rotation)` | graph plus embedding; the rotation is checked against the edges |
| `PlanarGraph(rotation)` | embedding plus the graph induced by it |
| `planar_graph(args...)` | alias for `PlanarGraph(args...)` |

`rotation[v]` lists the neighbours of `v` counter-clockwise. The element type is
inferred from the rotation (`Int` when it is empty).

Errors (`ArgumentError`): rotation length differs from `nv`; a rotation is not a
permutation of the neighbours of its vertex; a neighbour is out of range; a vertex
lists itself; a rotation entry is not an integer.

Equality is equality of graph and cyclic order (up to shift and reversal at each
vertex); `hash` agrees with it (it looks at the graph only, which equal embeddings share).

## Embedding queries

### `nv(g)`, `ne(g)`, `vertices(g)`, `edges(g)`, `neighbors(g, v)`, `degree(g, v)`, `has_edge(g, u, v)`

`Graphs.jl` interface, forwarded to the wrapped graph. A `PlanarGraph{T}` is an
`AbstractGraph{T}` (undirected; `has_vertex`, `inneighbors`, `outneighbors`,
`edgetype` and `is_directed` are forwarded too), so `connected_components`,
`bfs_parents`, `dijkstra_shortest_paths`, `adjacency_matrix` and the other read-only
`Graphs.jl` algorithms accept it. Functions that build a graph of the same type
(`induced_subgraph`, `complement`) are not supported: pass `g.graph` to them.
`Graphs.rem_edge!` works and keeps the embedding.

### `delete_edge!(g, u, v)`, `contract_edge!(g, u, v)`, `add_edge_in_face!(g, u, v; after_u, after_v)`

Edits that keep the embedding, in place, returning `g`; vertex numbers never change
(a contracted vertex stays, isolated). `ArgumentError` for a missing edge, an unknown
vertex, or two corners of one component that are not on one face. See
[Embedding](embedding.md#edits).

### `neighbor_order(g, v) -> Vector{T}`

Neighbours of `v` in counter-clockwise order. This is the stored vector; mutating
it corrupts the embedding. Use `rotation(g)` for a copy.

### `rotation(g) -> Vector{Vector{T}}`

A fresh copy of the whole rotation system.

### `faces(g) -> Vector{Vector{T}}`

Boundary walks of the faces, one vector of vertex numbers per face. Vertices on
bridges or cut points repeat within a walk. An isolated vertex contributes no
walk, so a one-vertex graph returns an empty vector.

### `nfaces(g) -> Int`

`length(faces(g))`, without materialising the walks.

### `is_planar_embedding(g) -> Bool`

`true` when every connected component satisfies `n_c - m_c + f_c = 2` (a
component with no edges counts one face). This is exactly the planarity test for
a rotation system.

### `dual(g) -> PlanarGraph`

One vertex per face of `g`, one edge per primal edge; the dual is 3-regular when
`g` is a triangulation. Throws `ArgumentError` when the dual would not be a simple
graph (a bridge gives a self-loop; a vertex of degree two or a 2-edge cut gives
parallel edges), for a disconnected or non-planar input, and when the number of
faces does not fit the vertex type.

## Planarity and embedding

### `is_planar_linear(g) -> Bool`

Whether `g` is planar, decided in `O(nv + ne)` time by this package's own
iterative Left-Right test. The two DFS passes use an explicit stack, so the depth
of the DFS forest does not become the depth of the Julia call stack, and the
graph is scanned a constant number of times. This is the function to use on
large graphs — road networks, meshes, anything with long paths.

Accepts a `SimpleGraph` and a `PlanarGraph`; for a `PlanarGraph` a valid stored
rotation already proves planarity, and an invalid one is recomputed from the
graph. See [Planarity and embedding](planarity.md).

### `is_planar(g) -> Bool`

`Graphs.is_planar`, imported and re-exported under the same name, so a program
that loads both packages sees one function. It decides the same criterion, but it
recurses once per DFS edge and sorts nesting depths in `O(nv · ne)`, so it
overflows the Julia stack from a few ten thousand vertices on a path (between 16 000
and 32 000 on Julia 1.13) and is quadratic well before that (4 000, 8 000 and 16 000
vertices took 55, 319 and 2 185 ms); the resulting `StackOverflowError` leaves the session
untrustworthy. For a `PlanarGraph` it asks about the graph and ignores the
stored rotation. Prefer `is_planar_linear` unless interchange with `Graphs.jl`
is the point.

### `planar_embedding(g) -> Union{PlanarGraph, Nothing}`

A planar embedding of `g` as a `PlanarGraph`, or `nothing` when `g` is not
planar. `O(nv + ne)` time. The rotation system satisfies Euler's formula on every
connected component, so the result is accepted by `separator`, `triangulate` and
`grid_drawing`. Vertex labels are preserved and the answer is deterministic.

For a `PlanarGraph` whose stored rotation is already a planar embedding the
argument itself is returned; otherwise the embedding is recomputed from the
underlying graph, which repairs a rotation system that came from a file.

### `kuratowski_subgraph(g) -> Union{KuratowskiSubgraph, Nothing}`

`nothing` for a planar `g`; otherwise a minimal subdivision of `K5` or `K3,3`
contained in `g`, which proves non-planarity. Accepts a `SimpleGraph` or a
`PlanarGraph` (stored rotation ignored). One linear test when planar; otherwise
repeated tests, worst case quadratic. See
[Planarity and embedding](planarity.md#certificates-of-non-planarity).

### `KuratowskiSubgraph{T}`

Fields `kind` (`:K5` or `:K33`), `edges` (`Vector{Graphs.SimpleEdge{T}}`, sorted,
input numbering) and `branch_vertices` (the five vertices of degree 4 or six of
degree 3, increasing).

### `embedding_from_positions(g, positions; check = true) -> PlanarGraph`

The embedding of `g` given by a straight-line drawing: neighbours sorted
counter-clockwise (y up) around each vertex. `positions` is a vector of `(x, y)`
real pairs or a `GridDrawing`; `g` a `SimpleGraph` or `PlanarGraph`. Exact for
integer and rational coordinates. `ArgumentError` for a wrong length, a
non-finite coordinate, adjacent vertices at one point, two edges in the same
direction, or (with `check`) a rotation that fails Euler's formula.
`O(n + m log Δ)`.

## Blocks

### `planar_blocks(g) -> BlockDecomposition`

The biconnected components of a `PlanarGraph` (or a planar `SimpleGraph`, which
is embedded first; `ArgumentError` otherwise), each keeping the restricted
embedding. Iterative, `O(n + m log Δ)`. See [Embedding](embedding.md#biconnected-blocks).

### `BlockDecomposition{T}`

Fields `blocks` (`Vector{PlanarGraph{T}}`, vertices `1:k`), `vertex_maps`
(`vertex_maps[b][i]` is the input vertex of block vertex `i`), `cut_vertices`
(increasing) and `isolated` (degree-0 vertices).

## Triangulation

### `triangulate(g) -> typeof(g)`

Adds chords inside faces until every face is a triangle, preserving vertices and
embedding. Raises `ArgumentError` when a face is not a simple cycle and cannot be
split, when the rotation system is not planar, or when a component is a single
edge (no chord makes its face a triangle). Every connected component with at
least three vertices becomes maximal planar (`3n_c - 6` edges), so a connected
input of at least three vertices gives `3n - 6` edges; isolated vertices stay
isolated and the components are triangulated separately.

## Separator

### `separator(g; balance = 2/3, weights = nothing) -> (A, B, C)`

Vertex separator `C` with sides `A` and `B`:

- `A`, `B`, `C` partition `1:nv(g)` and are sorted;
- no edge joins `A` to `B`;
- `max(|A|, |B|) <= balance*nv(g)`;
- `|C| <= 2*sqrt(2 nv(g))`.

Both bounds hold for every input, and the running time is `O(nv(g))` in the worst
case. `balance` must be in `[2/3, 1)`; otherwise `ArgumentError`, as for a
rotation system that is not a planar embedding. Deterministic for a given graph.
`weights` (one nonnegative integer per vertex) balances by weight instead of count:
`A`, `B` and every component of `g - C` weigh at most `balance` of the total, and
`|C| <= 2*sqrt(2 nv(g))` still counts vertices. See [Separator](separator.md).

## Separator partition

### `separator_partition(g, r; subgraphs = false, weights = nothing) -> SeparatorPartition`

Separator `S` and parts of at most `r` vertices with no edge between two parts;
`|S| <= 16 nv(g)/sqrt(r)`, at most `2 nv(g)/r + 1` parts, `O(n (1 + log(n/r)))`
time. Fields `separator`, `parts`, `part_of`, and with `subgraphs = true`
`local_index` and `graphs`. `r < 1` or a non-planar rotation system is an
`ArgumentError`. With `weights` (nonnegative integers) parts are bounded by weight, vertices
heavier than `r` go into `S`, the time is `O(n (1 + log(W/r)))` with `W <= n r`
the total weight of the other vertices, and the separator bound is not claimed. See [Separator partition](partition.md).

## Coloring

### `five_coloring(g) -> Vector{Int}`

Proper coloring with the colors `1:5` of a planar `SimpleGraph` or `PlanarGraph`
(edges only), disconnected graphs included. `ArgumentError` when the method gets
stuck, which proves non-planarity. `is_proper_coloring(g, colors)` checks any
coloring. See [Coloring](coloring.md).

## r-division

### `r_division(g, r) -> RDivision`

Regions of at most `r` vertices (`r >= 100`), each with at most `12 sqrt(r)` boundary
vertices shared with other regions; `O(n/r)` regions and `O(n/sqrt(r))` boundary
vertices (measured). Fields `regions`, `boundary`, `region_of`, `boundary_vertices`.
See [r-division](r_division.md).

## Separator hierarchy

### `separator_hierarchy(g; validate = false) -> SeparatorHierarchy`
### `separator_hierarchy(rotations; validate = false) -> SeparatorHierarchy`

Recursive vertex-disjoint balanced-separator tree in preorder over `PlanarGraph`
`g` or raw counter-clockwise `rotations` (`O(n * (1 + log(n + 1)))` time, `O(n)`
space). Returns `SeparatorHierarchy(root, owner, nodes)` where each
`HierarchyNode` holds `owned`, `children`, `last`, and `size`. With
`validate = true`, Euler's formula is checked on every component and violations
throw `ArgumentError`; index errors, self-loops, and parallel edges always throw
`ArgumentError`. See [Hierarchy and simplification](hierarchy.md).

### `child_containing(h::SeparatorHierarchy, t::Integer, label::Integer) -> Int`

Child node of `t` whose subtree contains `label`, or `0` when `label == t`, in
`O(1)` time without allocation. Throws `ArgumentError` when `label` is outside
the subtree of `t`, and `BoundsError` for an invalid `t`.

## Simplification

### `IncidenceEdge(u, v, at_u, at_v)`

Undirected multigraph edge between `u` and `v` with distinct positive `Int`
incidence IDs `at_u` in `rotations[u]` and `at_v` in `rotations[v]`.

### `simplify_embedding(rotations, edges; universe_size) -> SimplifiedEmbedding`
### `simplify_embedding_sparse(rotations, edges) -> SimplifiedEmbedding`

Remove self-loops and keep the edge with minimum `min(at_u, at_v)` per
unordered vertex pair, filtering `rotations` without reordering. Returns
`SimplifiedEmbedding(neighbors, incidences)` (`neighbors` feeds
[`separator_hierarchy`](hierarchy.md)). Dense version uses counting sorts in
`O(n + m + U)` time and space; sparse version sorts the edge IDs and rotation
entries once, as (ID, slot) pairs, in `O(n + m log(m + 2))` time and `O(n + m)` space
for valid input. Malformed inputs throw
`ArgumentError`. See [Hierarchy and simplification](hierarchy.md).

## Cycle separator

### `cycle_separator(g) -> Vector{Int}`

A balanced cycle separator of a connected `PlanarGraph` with at least three
vertices: a closed walk of `g` (consecutive vertices, including the last and the
first, are adjacent) whose two sides each hold at most `2/3` of the vertices. The
vector is oriented so that the left — the `inside` reported by `cycle_sides` — is
the smaller side. `O(nv)` time. On a triangulation the walk is a simple cycle with
`O(sqrt(nv))` vertices (Har-Peled–Nayyeri); on other graphs it may repeat vertices
and edges and its length is not bounded. `ArgumentError` for a disconnected
graph, a graph with fewer than three vertices, or a rotation system that is not a
planar embedding. Deterministic. See [Cycle separator](cycle_separator.md).

### `cycle_sides(g, cycle) -> (inside, outside)`

The two sides of the closed walk `cycle` in the connected `PlanarGraph` `g`.
Rotations are counter-clockwise, so the vertices to the left of the traversal are
`inside` and those to the right are `outside`; reversing `cycle` swaps them.
Walk vertices are in neither result, and both vectors are sorted. The walk may
repeat vertices and edges. `ArgumentError` when `cycle` is not a closed walk of
`g` (too short, vertex out of range, two consecutive vertices not adjacent), when
it crosses itself, or when `g` is disconnected.

## Filtered graphs

### `pmfg(weights; similarity = true) -> PlanarGraph{Int}`

Planar maximally filtered graph of the symmetric matrix `weights`: the pairs `{i, j}`
from the strongest to the weakest (larger first with `similarity = true`, smaller
first otherwise; ties by `j`, then `i`), each kept when the graph stays planar,
until there are `3n - 6` edges. Returns a triangulation with a planar embedding for
`n >= 3`, the spanning tree for `n <= 2`; it contains the maximum (minimum) spanning
tree. The same graph as one planarity test per pair, with very few tests (rigid-core
certificates and insertion into faces). `ArgumentError` for a non-square or
asymmetric matrix or a non-finite entry. Deterministic. See
[Planar maximally filtered graph](pmfg.md).

## Drawing

### `grid_drawing(g) -> GridDrawing`

Straight-line crossing-free drawing of a planar graph on the integer grid, with
integer coordinates, a width of at most `2n - 4` and a height of at most `n - 2`
for a connected graph with `n >= 3`; disconnected graphs are packed component by
component. `O(nv + ne)` time. A `SimpleGraph` gets a computed embedding, a
`PlanarGraph` its stored one, recomputed when it is not an embedding; a
`ArgumentError` is thrown when the graph is not planar. Deterministic. See
[Grid drawing](drawing.md).

### `GridDrawing`

The result of `grid_drawing`: the coordinates and the bounding box.

| Query | Returns |
|---|---|
| `d[v]` | `(x, y)` of vertex `v`, a `Tuple{Int,Int}` |
| `coordinates(d)` | `Vector{Tuple{Int,Int}}` in vertex order |
| `width(d)`, `height(d)` | `Int`, the dimensions of the bounding box |
| `length(d)` | `Int`, the number of vertices |

`d[v]` and `coordinates(d)` throw the usual `BoundsError` for a vertex outside
`1:nv`. The fields `d.x`, `d.y`, `d.width` and `d.height` hold the same data; the
queries are the supported interface.

`coordinates`, `width` and `height` are **public but not exported** (declared
`public` on Julia 1.11 and later): call them qualified, `BasicPlanarGraphs.width(d)`,
or bring them in with `using BasicPlanarGraphs: coordinates, width, height`.

### `coordinates(d::GridDrawing) -> Vector{Tuple{Int,Int}}`

The positions of all vertices, indexed by vertex label.

### `width(d)`, `height(d) -> Int`

Dimensions of the bounding box: every coordinate satisfies
`0 <= x <= width(d)` and `0 <= y <= height(d)`.

### `write_svg(file_or_io, g, positions = coordinates(grid_drawing(g)); kwargs...)`

A straight-line drawing of `g` as SVG: edges as segments, vertices as discs,
y flipped to SVG's downward axis. Keywords `scale = 20`, `margin = 10`,
`radius = 3`, `labels = false`, `stroke = "black"`, `fill = "black"`.
`ArgumentError` for a wrong number of positions, non-finite coordinates or
out-of-range keywords. Returns `nothing`. See [Grid drawing](drawing.md#rendering).

## Generators

### `planar_path(n) -> PlanarGraph`

Path on `n >= 1` vertices. `ArgumentError` for `n < 1`.

### `planar_cycle(n) -> PlanarGraph`

Cycle on `n >= 3` vertices, counter-clockwise. `ArgumentError` for `n < 3`.

### `planar_grid(rows, cols; diagonals = false) -> PlanarGraph`

`rows x cols` grid, vertices numbered `(r-1)*cols + c`. With `diagonals = true`
every cell gets its top-left to bottom-right diagonal, so all inner faces are
triangles. `ArgumentError` unless both dimensions are positive.

### `planar_wheel(rim) -> PlanarGraph`

Wheel: hub `1`, rim `2:rim+1`. `ArgumentError` for `rim < 3`.

### `random_triangulation(n; rng = Random.default_rng()) -> PlanarGraph`

Random maximal planar graph on `n >= 3` vertices, built by inserting each new
vertex into a uniformly chosen face (a stacked triangulation).
`ArgumentError` for `n < 3`. Pass `rng` for reproducibility.

## Graph files

The format is described in [Graph files](io.md).

### `write_planar_graph(io, g)`, `write_planar_graph(path, g)`

Write a `PlanarGraph` as a sectioned text file: `vertices`, `edges`, and the
rotation system, ended by `end`. Returns the `IO` when given one. The file reads
back with `read_planar_graph` into an equal graph.

### `write_graph(io, g)`, `write_graph(path, g)`

The same format for a `SimpleGraph`, without a rotation section.

### `read_planar_graph(io) -> PlanarGraph`, `read_planar_graph(path) -> PlanarGraph`

Read a graph and its embedding. The rotation goes through the `PlanarGraph`
constructor, and when the file has both sections they must describe the same
graph; otherwise `ArgumentError`. `ArgumentError` also when the file has no
`rotation` section. Planarity is not checked: an embedding that violates Euler's
formula is read as stored.

### `read_graph(io) -> SimpleGraph`, `read_graph(path) -> SimpleGraph`

The graph of a file, without its embedding. The edges are those of the `edges`
section, or, when the file has only a rotation section, the edges that rotation
induces.

Both readers take an optional second argument naming the source for error
messages (default `<io>`) and the keyword `max_vertices` (default 10 000 000);
errors are `ArgumentError` with the form `source:line: message`.

The vertex lists that `separator`, `cycle_separator`, `separator_partition`,
`r_division`, and `separator_hierarchy` return are `Vector{Int}` whatever the
vertex type of the graph.

## Summary table

| Name | Kind | Returns |
|---|---|---|
| `PlanarGraph`, `planar_graph` | type / constructor | `PlanarGraph{T}` |
| `nv`, `ne`, `vertices`, `edges`, `neighbors`, `degree`, `has_edge` | `Graphs.jl` interface | graph data |
| `neighbor_order` | query | `Vector{T}` |
| `rotation` | query | `Vector{Vector{T}}` |
| `faces` | query | `Vector{Vector{T}}` |
| `nfaces` | query | `Int` |
| `is_planar_embedding` | query | `Bool` |
| `is_planar_linear` | decision | `Bool` |
| `is_planar` | decision (`Graphs.jl`) | `Bool` |
| `planar_embedding` | algorithm | `PlanarGraph` or `nothing` |
| `kuratowski_subgraph`, `KuratowskiSubgraph` | certificate / result | `KuratowskiSubgraph` or `nothing` |
| `embedding_from_positions` | constructor from coordinates | `PlanarGraph` |
| `planar_blocks`, `BlockDecomposition` | algorithm / result | `BlockDecomposition` |
| `grid_drawing`, `GridDrawing` | drawing | `GridDrawing` |
| `write_svg` | drawing output | `nothing` |
| `coordinates`, `width`, `height` | drawing query (public, not exported) | positions and bounding box |
| `dual` | operation | `PlanarGraph` |
| `triangulate` | operation | `PlanarGraph` |
| `delete_edge!`, `contract_edge!`, `add_edge_in_face!` | edit | `PlanarGraph` (same object) |
| `r_division`, `RDivision` | algorithm / result | `RDivision` |
| `separator` | algorithm | `Tuple{Vector,Vector,Vector}` |
| `separator_partition`, `SeparatorPartition` | algorithm / result | `SeparatorPartition` |
| `separator_hierarchy`, `SeparatorHierarchy`, `HierarchyNode` | algorithm / result | `SeparatorHierarchy` |
| `child_containing` | query | `Int` |
| `IncidenceEdge`, `SimplifiedEmbedding` | simplification types | edge / result |
| `simplify_embedding`, `simplify_embedding_sparse` | algorithm | `SimplifiedEmbedding` |
| `five_coloring` | algorithm | `Vector{Int}` |
| `is_proper_coloring` | query | `Bool` |
| `cycle_separator` | algorithm | `Vector` |
| `cycle_sides` | query | `Tuple{Vector,Vector}` |
| `planar_path`, `planar_cycle`, `planar_grid`, `planar_wheel`, `random_triangulation` | generators | `PlanarGraph` |
| `write_planar_graph`, `write_graph` | file output | the `IO` for an `IO` argument; unspecified for a path |
| `read_planar_graph`, `read_graph` | file input | `PlanarGraph` / `SimpleGraph` |
