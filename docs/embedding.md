# Embedding: the rotation system

A `PlanarGraph` is an undirected simple graph plus a combinatorial embedding.
Nothing is drawn: the embedding is the counter-clockwise cyclic order of the
neighbours around every vertex, called a **rotation system**. Two rotation
systems describe the same embedding when they differ only by a cyclic shift or a
reversal at each vertex.

## The type

```julia
struct PlanarGraph{T<:Integer}
    graph::SimpleGraph{T}
    rotation::Vector{Vector{T}}   # rotation[v] = neighbours of v, counter-clockwise
end
```

`T` is the vertex type. It is inferred from the rotation, so `PlanarGraph{Int32}`
works, and the `Graphs.jl` interface is forwarded to the wrapped graph.

## Constructors

```julia
PlanarGraph(graph, rotation)   # graph::SimpleGraph, rotation of matching size
PlanarGraph(rotation)          # build the graph from the rotation
planar_graph(args...)          # alias for PlanarGraph(args...)
```

`PlanarGraph(rotation)` derives the edges from the rotation, so the two agree by
construction. It validates as it builds:

| Input | Error |
|---|---|
| a neighbour `w` with `w < 1` or `w > n` | `ArgumentError("neighbour $w of vertex $v is out of range")` |
| `v` listing itself | `ArgumentError("vertex $v lists itself as a neighbour")` |
| a non-integer entry | `ArgumentError("rotation entries must be integers, ...")` |
| the same neighbour twice | `ArgumentError("rotation of vertex $v has 2 entries, expected 1")`: the graph keeps one edge, so the length check fires first |

`PlanarGraph(graph, rotation)` performs the mirror check against an existing
graph: the rotation must have one entry per vertex, and `rotation[v]` must be a
permutation of `neighbors(graph, v)`. A rotation that is missing an edge,
mentions a non-neighbour, or repeats an entry is rejected with an
`ArgumentError` naming the vertex. The constructor therefore *always* yields a
consistent graph-plus-embedding pair; it does **not** check planarity, which is
what [`is_planar_embedding`](#eulers-formula-and-planarity) is for.

```julia
t = PlanarGraph([[2, 3], [3, 1], [1, 2]])   # counter-clockwise triangle
nv(t), ne(t), nfaces(t)                     # (3, 3, 2)
faces(t)                                    # [[1, 2, 3], [1, 3, 2]]
```

## Equality and hashing

`==` requires the same underlying graph and the same cyclic order at every
vertex, up to a starting point and direction. So the same triangle written with
the rotations reversed is equal, while the same graph with a different embedding
is not. `hash` is consistent with this, so `PlanarGraph`s can be dictionary keys.

## Queries

| Function | Result |
|---|---|
| `neighbor_order(g, v)` | the stored neighbour vector of `v`, counter-clockwise. It is the internal vector: do not mutate it. |
| `rotation(g)` | a fresh copy of the whole rotation system. |
| `faces(g)` | boundary walks, one `Vector{T}` per face. |
| `nfaces(g)` | `length(faces(g))`. |
| `is_planar_embedding(g)` | Euler's formula on every component. |
| `dual(g)` | the dual embedding. |
| `triangulate(g)` | maximal planar supergraph; see [Generators and triangulation](generators.md#triangulation). |

Because `PlanarGraph` forwards `nv`, `ne`, `vertices`, `edges`, `neighbors`,
`degree` and `has_edge` to its graph, and is an `AbstractGraph`, everything that
reads a `SimpleGraph` works here: `Graphs.jl` algorithms such as
`connected_components` and `bfs_parents` accept a `PlanarGraph` directly. Functions
that construct a graph of the same type (`induced_subgraph`, `complement`) do not;
pass `g.graph` to those.

## Edits

Three functions change a `PlanarGraph` in place and keep the embedding, so the result
is again a planar embedding. Vertex numbers never change.

| Function | Effect |
|---|---|
| `delete_edge!(g, u, v)` | removes `uv`; the other edges keep their cyclic order. `Graphs.rem_edge!` does the same and returns a `Bool`. |
| `contract_edge!(g, u, v)` | merges `v` into `u`: the neighbours of `v` take the place of `v` in the rotation of `u`; a common neighbour would get two parallel edges, one is dropped. `v` stays as an isolated vertex. |
| `add_edge_in_face!(g, u, v; after_u, after_v)` | adds `uv` into the corner after the neighbour `after_u` at `u` and after `after_v` at `v`; both corners must lie on one face, which is checked by walking it; when `u` and `v` are in different components any corners do and the edge joins them. |

A deletion costs `O(deg(u) + deg(v))`. A contraction costs `O(deg(u) + deg(v))` in
expectation (a hash set holds the common neighbours) plus a scan of the rotation of
each neighbour of `v`. An insertion walks the face: its expected cost is the length
of the face plus the degrees of the distinct vertices on it, since the rotation of a
vertex is indexed once, the first time the walk reaches it.
The tests compare against plain edge-list contraction, and try every pair of corners
of small graphs, accepting exactly those that keep Euler's formula.

## Faces

A face is traced by walking darts: for a dart `d`, the next dart of the face on
its left is `prev_rot[twin[d]]` in the dart core (§ below), which in the public
type is the same rule expressed through the stored rotations.

`faces(g)` returns the vertices along each walk, starting at an arbitrary vertex.
Properties worth knowing:

- The number of walks is the number of faces of the embedding.
- A vertex on a **bridge** or the articulation point of a **cut** appears more
  than once in a walk, because the walk traverses it twice.
- An **isolated vertex** has no darts and therefore contributes no walk: a
  one-vertex graph has `nfaces == 0` and `faces(g) == []`.
- For a connected graph, `ne - nv + nfaces == 2`; this is the invariant that
  `is_planar_embedding` checks component by component.

```julia
c = planar_cycle(4)
faces(c)          # [[1, 4, 3, 2], [1, 2, 3, 4]]  (inner and outer walk)
nfaces(c)         # 2
```

## Euler's formula and planarity

`is_planar_embedding(g)` returns `true` when every connected component satisfies

```
n_c - m_c + f_c = 2
```

with `f_c` counted per component; a component with no edges is a lone vertex and
counts as one face. A rotation system satisfying this on every component is a
planar embedding, so the check is exact rather than heuristic.

The constructor does not call it. That separation is deliberate: it is what makes
it possible to build a rotation system that describes a non-planar graph and test
that it is rejected, and what lets `dual` and `triangulate` report a bad input
instead of silently producing nonsense.

## Duality

`dual(g)` has one vertex per face walk of `g` and one edge per primal edge: each
dart and its twin lie on the two faces that share the edge, so the dual of a
triangulation is 3-regular. The rotation of the dual is built from the primal
face orbits, so the dual is itself a `PlanarGraph` and the operation can be
iterated.

The dual must be a simple graph, because `PlanarGraph` is. A bridge has the same
face on both sides, so its dual edge would be a self-loop, and two faces that
share more than one edge (around a vertex of degree two, or at a 2-edge cut) give
parallel edges; `dual(planar_path(3))`, `dual(planar_cycle(5))` and
`dual(planar_grid(3, 3))` therefore throw an `ArgumentError` that names the
reason. So does a disconnected graph, a rotation that is not a planar embedding,
and a face count that does not fit the vertex type. A triangulation with at
least four vertices always works.

```julia
d = dual(triangulate(planar_grid(2, 2)))
nv(d), ne(d), all(==(3), degree.(Ref(d), 1:nv(d)))    # (4, 6, true)
```

## The dart core

`src/embedded.jl` holds `DartGraph`, an embedded **multigraph** used by the
algorithms. A *dart* is an oriented edge; every edge contributes a dart `d` and
its twin, pointing the other way. Darts are numbered `1:2m`.

```julia
mutable struct DartGraph
    n::Int
    deg::Vector{Int}       # degree of each vertex
    first::Vector{Int}     # one dart leaving each vertex
    tail::Vector{Int}      # tail[d]
    head::Vector{Int}      # head[d]
    twin::Vector{Int}      # twin[d]
    next_rot::Vector{Int}  # cyclic doubly linked neighbour list, counter-clockwise
    prev_rot::Vector{Int}
end
```

The rotation is the pair of linked lists: around a vertex `v`, following
`next_rot` from `first[v]` visits every dart leaving `v` in counter-clockwise
order and comes back. The face on the left of a dart is then traced by

```
face_successor(d) = prev_rot[twin[d]]
```

and `face_orbits` collects those cycles, returning the orbits and a
`face_of` array that maps each dart to its face number.

The core is deliberately more permissive than the public type: it allows
parallel edges, and `add_dart!` inserts a dart into a rotation without requiring
the twin, so structures can be built incrementally (`_match_pending_twins!`
pairs them up afterwards and rejects parallel edges and self-loops).

Supporting operations, all linear in the size of the graph:

| Function | Purpose |
|---|---|
| `add_dart!(g, u, v, anchor=0)` | insert `u -> v` after `anchor` in the rotation of `u` |
| `add_edge!(g, u, v, anchor_u=0, anchor_v=0)` | add both darts of `{u, v}`, linked as twins |
| `darts_of(g, v)`, `rotation_lists(g)` | in-order darts, and rotations as vertex lists |
| `face_orbits(g)` | face walks and `face_of` |
| `euler_holds(g)` | Euler's formula per component |
| `count_components(g)`, `component_labels(g)` | connectivity |
| `components_without(g, removed)` | components after deleting a vertex mask |
| `bfs_tree(g, roots; keep)` | `parent`, `parent_dart`, `depth`, BFS `order` |
| `level_structure(g, roots; keep)` | just what the separator needs from a BFS |
| `restrict(g, keep)`, `induced(g, keep)` | induced subgraphs, keeping or renumbering vertices |
| `copy(g)` | deep copy |

`restrict`, `induced`, and `_component_graph` pair twin darts directly from the
input graph's `twin` array without re-sorting. `PlanarGraph(g::DartGraph)` and
`DartGraph(g::PlanarGraph)` convert between the public type and the core; the
conversion is linear and validates what the public type guarantees (no parallel
edges).

## Biconnected blocks

`planar_blocks(g)` splits a `PlanarGraph` into its biconnected components and
keeps the embedding: each block is a `PlanarGraph` on its own vertices `1:k`,
whose rotation is the rotation of `g` restricted to the block's edges, in the
same cyclic order. A restriction of a planar embedding is planar, so the blocks
of an embedded graph are embedded graphs.

```julia
g = planar_graph([[2, 3], [3, 1], [1, 2, 4], [3]])   # a triangle with a pendant edge
d = planar_blocks(g)                                  # BlockDecomposition(2 blocks, 1 cut vertices)
d.blocks[2], d.vertex_maps[2]                         # the triangle and its vertices [1, 2, 3]
d.cut_vertices                                        # [3]
d.isolated                                            # vertices of degree 0, in no block
```

Every edge is in exactly one block (a bridge is a block with one edge). The DFS
runs on an explicit stack, so a path of a million vertices is fine, which
`Graphs.biconnected_components` (recursive) is not. A `SimpleGraph` is embedded
first with `planar_embedding` and must be planar. Time `O(n + m log Δ)`.

## Complexity

Every embedding query is linear in `n + m`:

| Operation | Time | Space |
|---|---|---|
| construction and validation | `O(n + m)` | `O(n + m)` |
| `faces`, `nfaces` | `O(n + m)` | `O(n + m)` |
| `is_planar_embedding` | `O(n + m)` | `O(n + m)` |
| `dual` | `O(n + m)` | `O(n + m)` |
| `triangulate` | `O(n + m)` expected | `O(n + m)` |
| `planar_blocks` | `O(n + m log Δ)` | `O(n + m)` |

`triangulate` clips repeated vertices, cuts each simple face with a ladder (and
a slanted ladder where rungs are blocked), and checks existing edges in a
hash set (`O(1)` expected per lookup); see
[Generators and triangulation](generators.md#triangulation).

`PlanarGraph(rotation)` builds the adjacency lists by appending `v` to the list of
each of its neighbours for `v = 1, 2, …`, which leaves every list sorted without a
sort or an insertion into the middle of a list. Validation marks the neighbours of
each vertex with a stamp and consumes the rotation entries. Construction is
therefore linear for every rotation, in label order or not.
