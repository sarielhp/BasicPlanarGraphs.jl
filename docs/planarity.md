# Planarity and embedding

Two questions, one algorithm. *Is this graph planar?* and *what is a rotation
system for it?* are both answered in linear time by the Left-Right planarity
test: [`is_planar_linear`](api.md) for the decision, [`planar_embedding`](api.md)
for the rotation system.

```julia
using Graphs, BasicPlanarGraphs

is_planar_linear(complete_graph(4))        # true
is_planar_linear(complete_graph(5))        # false
is_planar_linear(smallgraph(:petersen))    # false

g = planar_embedding(smallgraph(:dodecahedral))
nfaces(g)                           # 12
is_planar_embedding(g)              # true
```

| Call | Returns | Time |
|---|---|---|
| `is_planar_linear(g)` | `Bool` | `O(nv + ne)`, iterative |
| `is_planar(g)` | `Bool` (`Graphs.is_planar`) | quadratic, recursive |
| `planar_embedding(g::SimpleGraph)` | `PlanarGraph` or `nothing` | `O(nv + ne)`, iterative |
| `planar_embedding(g::PlanarGraph)` | `g` or a fresh `PlanarGraph`, or `nothing` | `O(nv + ne)` |

## The criterion

Both functions implement the
[Left-Right planarity criterion](https://en.wikipedia.org/wiki/Left-right_planarity_test)
of Brandes (2009). A DFS orients the edges; the lowpoints of the oriented edges
give each edge a nesting depth; a second DFS maintains a stack of conflict
intervals and decides, for every return edge, whether it is routed on the left or
on the right of the DFS tree. The graph is planar exactly when that partition can
always be built — and that same partition, read around every vertex, is a
rotation system, which is why the embedding costs no more than the decision.

## Two entry points, and why

`is_planar_linear` is this package's own implementation. Both DFS passes run on
an explicit stack, so a long path does not become a long Julia call stack, and
the graph is scanned a constant number of times, so `O(n + m)` is a real bound on
real instances.

`is_planar` is `Graphs.is_planar`, imported and re-exported so that a program
loading both packages sees a single function and code written against `Graphs.jl`
keeps working. It decides the same criterion, but its two DFS passes are
recursive and its nesting-depth sort rescans a dictionary once per vertex, which
makes it quadratic and — from roughly 10^5 vertices on a path — fatal:

```julia
is_planar_linear(path_graph(100_000))   # true, 0.3 s
is_planar(path_graph(100_000))          # StackOverflowError
```

The overflow is not a catchable error: Julia warns that the program state may be
corrupted, and it is. Use `is_planar_linear` at that size; keep `is_planar` for
interchange. The two agree on every graph small enough for both (the tests check
random graphs, the generators, and the classical obstructions).

Both answer about the graph, not about a stored rotation. For a `PlanarGraph`
`planar_embedding` returns a stored rotation that is already planar as it is and
recomputes a broken one, so a broken embedding still yields the correct verdict:

```julia
k4 = PlanarGraph([[2, 3, 4], [1, 3, 4], [1, 2, 4], [1, 2, 3]])
is_planar_linear(k4)     # true: the graph is K4
is_planar_embedding(k4)  # false: that rotation gives only two faces
```

## Computing an embedding

`planar_embedding` runs the same test and turns the left/right partition into the
rotation system stored by a [`PlanarGraph`](embedding.md). The left and right
sides of each return edge, read in DFS order around every vertex, give the
counter-clockwise order of the neighbours.

- The result is a `PlanarGraph` whose rotation system satisfies Euler's formula
  on every connected component, verified by `is_planar_embedding`. It is
  therefore accepted by [`separator`](separator.md), [`triangulate`](api.md) and
  [`grid_drawing`](drawing.md).
- A non-planar graph gives `nothing`; nothing is thrown, so `nothing` can be
  tested directly.
- Vertices keep their numbers, and the result has the vertex type of the input
  (`PlanarGraph{Int32}` in, `PlanarGraph{Int32}` out).
- Disconnected graphs are handled one component at a time.
- The answer is deterministic: the same graph always gives the same rotation
  system, because the DFS visits neighbours in the order the graph stores them.

For a `PlanarGraph` the call is a check first: when the stored rotation is
already a planar embedding the argument is returned unchanged (not copied);
otherwise the embedding is recomputed from the graph, which is the way to repair
a rotation system that came from a file or from a previous experiment.

```julia
g = planar_grid(3, 3)
g === planar_embedding(g)        # true, nothing to do

k4 = PlanarGraph([[2, 3, 4], [1, 3, 4], [1, 2, 4], [1, 2, 3]])
h = planar_embedding(k4)
h === k4                         # false: the rotation was rebuilt
is_planar_embedding(h)           # true
```

## Cost

`is_planar_linear` runs only the orientation and testing passes (Phases 1–2)
and stops as soon as the conflict stack reports a contradiction, skipping
embedding construction and rotation validation. `planar_embedding` runs the
same passes and then materialises the counter-clockwise rotations in a third
pass.

Both are `O(nv + ne)` time and space with no dictionaries or sets: the input
is packed into a flat CSR adjacency view with edge IDs `1:ne`, per-edge state
lives in flat vectors, conflict pairs are `isbitstype` structs in one stack
vector, and the half-edge lists are `2·ne`-element arrays. Every stage is a
linear pass over vertices and edges, which is why the example program in
`examples/test_planarity.jl` handles a million-vertex road network cleanly.

The construction follows the reference implementation in
[NetworkX](https://networkx.org/documentation/stable/reference/algorithms/planarity.html).

## Certificates of non-planarity

`is_planar_linear` answers yes or no. When the answer is no,
`kuratowski_subgraph(g)` returns the proof: a subdivision of `K5` or `K3,3`
inside `g` (Kuratowski's theorem says one always exists).

```julia
k = kuratowski_subgraph(smallgraph(:petersen))
k.kind                 # :K33
k.edges                # the subdivision, edges of the input
k.branch_vertices      # the six vertices of K3,3, in input numbering
kuratowski_subgraph(planar_grid(4, 4)) === nothing   # planar: no certificate
```

The certificate is *minimal*: deleting any one of its edges leaves a planar
graph. It is not necessarily the smallest Kuratowski subgraph of `g`.

It is found by repeated planarity tests, not by the linear-time extraction of
Boyer and Myrvold:

1. the shortest non-planar prefix of the edge list (galloping, then bisection);
   its last edge is in every certificate inside the prefix;
2. the biconnected block of the prefix through that edge, with every chain
   through degree-2 vertices replaced by a single edge (neither step changes
   planarity, and a long subdivided path costs nothing);
3. deletion of runs of edges whose length halves from pass to pass, keeping a
   deletion when the rest stays non-planar and reducing again (block, chains)
   after each pass; the last pass, one edge at a time, leaves a minimal set.

| Input | Certificate | Time |
|---|---|---|
| random triangulation, `n = 10^5`, plus one edge | about 15 edges | about 2 s |
| `K5` with every edge a path of `10^4` edges | 10^5 edges | about 1 s |
| `150 × 150` grid plus both corner diagonals | about 6 000 edges | about 10 s |
| `300 × 300` grid plus both corner diagonals | about 25 000 edges | about 2 min |

The planar case costs one linear test. The worst case is quadratic: a large
graph whose certificate is long and runs through vertices of degree at least
three, as in the grids above.

## Embeddings from coordinates

Data that comes with coordinates (road networks, meshes, the output of a
drawing) already carries its embedding. `embedding_from_positions(g, positions)`
reads it off: the rotation of `v` is its neighbours sorted counter-clockwise by
the direction of their edge, with y growing upwards.

```julia
g = planar_grid(3, 4).graph
pos = [(c, -r) for r in 1:3 for c in 1:4]     # rows grow downwards
embedding_from_positions(g, pos) == planar_grid(3, 4)   # true
```

Integer and rational coordinates are compared exactly (integers are widened, so
the cross products cannot overflow); floating-point ones in floating point. Two
adjacent vertices at the same point, and two edges leaving a vertex in the same
direction, are rejected with an `ArgumentError`. The time is
`O(n + m log Δ)`, `Δ` the maximum degree.

By default the result must satisfy Euler's formula (`check = true`). That is
what a crossing-free drawing gives, but it is a combinatorial test, not a
geometric one: `K4` drawn as a square with both diagonals is rejected, while a
4-cycle drawn as a bowtie is accepted, because every rotation of a cycle is
planar.

`grid_drawing` currently draws the mirror image of its input embedding, so reading
its coordinates back with `embedding_from_positions` gives every rotation
reversed: the same embedding up to reflection (`==` holds), but clockwise where the
input was counter-clockwise.

## What is not checked

The embedding is *combinatorial*: it fixes the cyclic order of the neighbours at
every vertex, and therefore the faces, but it says nothing about geometry. For
coordinates see [Grid drawing](drawing.md), which turns an embedding into a
straight-line drawing on an integer grid.
