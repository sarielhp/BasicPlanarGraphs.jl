# Separator hierarchy and multigraph simplification

```julia
separator_hierarchy(g; validate = false) -> SeparatorHierarchy
child_containing(h, t, label) -> Int

simplify_embedding(rotations, edges; universe_size) -> SimplifiedEmbedding
simplify_embedding_sparse(rotations, edges) -> SimplifiedEmbedding
```

A recursive balanced-separator tree with `O(1)` subtree routing, paired with an
incidence-preserving simplification pass for embedded multigraphs whose
`neighbors` field feeds `separator_hierarchy` directly.

## Separator hierarchy

`separator_hierarchy` accepts either a [`PlanarGraph`](embedding.md) or raw
`rotations::AbstractVector{<:AbstractVector{<:Integer}}` (counter-clockwise
neighbour order at each vertex `1:n`, arbitrary starting entry). Every node
`t` owns a balanced Lipton–Tarjan separator `S_t = h.nodes[t].owned` of its
induced subproblem, and its children own the two separated sides.

### Result

- `h.root`: `1` (or `0` for the empty graph);
- `h.owner[v]`: the node id `t` such that `v ∈ h.nodes[t].owned`;
- `h.nodes`: `Vector{HierarchyNode}` in depth-first preorder, where each
  `HierarchyNode` has:
  - `owned`: a `SubArray` view of `S_t` inside one packed vertex buffer;
  - `children`: `0`, `1`, or `2` child node ids in traversal order;
  - `last`: largest node id in `t`'s subtree (`t:last` is the subtree interval);
  - `size`: vertex count `q_t` of the subproblem at `t`.

### Guarantees

1. `S_t` partitions `1:n`, with `h.owner[v] == t` iff `v ∈ S_t`.
2. `h.nodes[root].size == n` (`root == 0` and `nodes` empty when `n == 0`).
3. For a node `t` with children `a, b`, `S_t` and the subtrees of `a` and `b`
   partition `t`'s subproblem, with no edge between different child subproblems.
4. Every child satisfies `3 * q_c <= 2 * q_t`, and `|S_t| <= 2 * sqrt(2 * q_t)`.
5. There are at most `2n - 1` nodes, depth `O(log(n + 1))`, and root-to-leaf
   separator total `∑ |S_t| <= 2 * sqrt(2n) / (1 - sqrt(2/3))`.
6. Time `O(n * (1 + log(n + 1)))` and space `O(n)`; deterministic, inputs are
   not modified.

The input embedding is a precondition; pass `validate = true` to check Euler's
formula on every component in `O(n)` additional time (an invalid embedding
throws `ArgumentError`). Index errors, self-loops, and parallel edges always
throw `ArgumentError`.

### Routing

`child_containing(h, t, label)` returns the child of `t` whose subtree contains
node `label`, or `0` when `label == t`, in worst-case `O(1)` time without
allocation (checking `c <= label <= h.nodes[c].last`). Pass `h.owner[v]` to
route an original vertex `v`. Throws `ArgumentError` if `label` is outside
`t:h.nodes[t].last`, and `BoundsError` if `t` is invalid.

```julia
h = separator_hierarchy(planar_grid(10, 10))
c = child_containing(h, h.root, h.owner[57])
```

## Simplifying embedded multigraphs

Before calling `separator_hierarchy` on a multigraph with self-loops and
parallel edges, `simplify_embedding` (or `simplify_embedding_sparse`) reduces it
to a simple embedded graph while preserving original incidence IDs and cyclic
order:

- Edges are given as `IncidenceEdge(u, v, at_u, at_v)`, where `at_u` and
  `at_v` are distinct positive `Int` incidence IDs appearing in `rotations[u]`
  and `rotations[v]`.
- Self-loops (`u == v`) are dropped; for each unordered vertex pair `{u, v}`,
  only the edge with smallest `min(at_u, at_v)` is kept, so the output is
  independent of edge order and orientation.
- Surviving incidences keep their relative cyclic order and starting entry in
  every rotation list; vertex numbers and incidence IDs are unchanged.

The returned `SimplifiedEmbedding` holds `neighbors` and `incidences` (both
`Vector{Vector{Int}}` of matching lengths at each vertex); `neighbors` can be
passed straight to `separator_hierarchy(res.neighbors)`.

| Variant | Complexity | When to use |
|---|---|---|
| `simplify_embedding(rotations, edges; universe_size)` | `O(n + m + U)` time & space (counting sorts) | compact incidence IDs `1:U` (`U` defaults to the largest ID) |
| `simplify_embedding_sparse(rotations, edges)` | `O(n + m log(m + 2))` time, `O(n + m)` space | large or scattered positive `Int` IDs |

Both throw `ArgumentError` on out-of-range vertices, non-positive or duplicated
incidence IDs, missing incidences, or mismatched rotation lists.

```julia
edges = [IncidenceEdge(1, 2, 7, 4), IncidenceEdge(1, 2, 2, 9), IncidenceEdge(1, 1, 5, 8)]
rot = [[7, 5, 2, 8], [4, 9]]
s = simplify_embedding(rot, edges)
s.neighbors     # [[2], [1]]
s.incidences    # [[2], [9]]
h = separator_hierarchy(s.neighbors)
```
