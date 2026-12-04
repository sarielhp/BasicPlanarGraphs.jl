# Biconnected components (blocks) that keep the embedding.
#
# Hopcroft–Tarjan on an explicit stack over the flat CSR view of `planarity.jl`,
# so a path of a million vertices does not become a million Julia frames
# (`Graphs.biconnected_components` recurses and overflows there). Each edge gets
# a block number; a second pass over the rotation system distributes the
# rotations to the blocks, so the whole decomposition is `O(n + m log Δ)`.

"""
    BlockDecomposition{T}

The biconnected components of a [`PlanarGraph`](@ref), as returned by
[`planar_blocks`](@ref).

- `blocks::Vector{PlanarGraph{T}}`: one embedded graph per block, its vertices
  numbered `1:k`, its rotation the rotation of the input restricted to the block's
  edges (in the same cyclic order).
- `vertex_maps::Vector{Vector{T}}`: `vertex_maps[b][i]` is the input vertex that is
  vertex `i` of block `b`.
- `cut_vertices::Vector{T}`: the articulation points, in increasing order.
- `isolated::Vector{T}`: the vertices of degree zero, which belong to no block.

Every edge lies in exactly one block; a bridge is a block with one edge.
"""
struct BlockDecomposition{T<:Integer}
    blocks::Vector{PlanarGraph{T}}
    vertex_maps::Vector{Vector{T}}
    cut_vertices::Vector{T}
    isolated::Vector{T}
end

function Base.show(io::IO, d::BlockDecomposition)
    print(io, "BlockDecomposition(", length(d.blocks), " blocks, ")
    print(io, length(d.cut_vertices), " cut vertices)")
    return nothing
end

"""
    planar_blocks(g::PlanarGraph) -> BlockDecomposition
    planar_blocks(g::SimpleGraph) -> BlockDecomposition

The biconnected components of `g`, each as a [`PlanarGraph`](@ref) carrying the
embedding of `g` restricted to its edges, with the map back to the vertices of `g`,
the cut vertices, and the isolated vertices; see [`BlockDecomposition`](@ref).

Restricting a planar embedding to a subgraph keeps it planar, so when
`is_planar_embedding(g)` holds, every block's embedding is planar too. A
`SimpleGraph` is embedded first with [`planar_embedding`](@ref); an `ArgumentError`
is thrown when it is not planar.

Runs in `O(n + m log Δ)` time (`Δ` the maximum degree) with an iterative DFS, so
it works on graphs with a million vertices on a path, where
`Graphs.biconnected_components` overflows the stack.

```julia
g = planar_graph([[2, 3], [3, 1], [1, 2, 4], [3]])   # a triangle with a pendant edge
d = planar_blocks(g)
length(d.blocks), d.cut_vertices                      # (2, [3])
```
"""
function planar_blocks(g::PlanarGraph{T}) where {T}
    flat = _flat_graph(g.graph)
    edge_block, nblocks, is_cut = _block_labels(flat)
    maps, lo_local, hi_local = _block_vertex_maps(flat, edge_block, nblocks, T)
    rotations = [[T[] for _ in m] for m in maps]
    for v = 1:flat.n
        for w in g.rotation[v]
            e = _edge_id(flat, v, Int(w))
            b = edge_block[e]
            lv, lw = v < w ? (lo_local[e], hi_local[e]) : (hi_local[e], lo_local[e])
            push!(rotations[b][lv], T(lw))
        end
    end
    blocks = [PlanarGraph(r) for r in rotations]
    cuts = T[v for v = 1:flat.n if is_cut[v]]
    isolated = T[v for v = 1:flat.n if flat.off[v] == flat.off[v+1]]
    return BlockDecomposition{T}(blocks, maps, cuts, isolated)
end

function planar_blocks(g::SimpleGraph)
    embedded = planar_embedding(g)
    embedded === nothing && throw(ArgumentError("the graph is not planar"))
    return planar_blocks(embedded)
end

# Edge ID of `{v, w}` by binary search in `v`'s sorted CSR row.
function _edge_id(flat::_FlatGraph, v::Int, w::Int)
    lo, hi = flat.off[v], flat.off[v+1] - 1
    i = searchsortedfirst(view(flat.head, lo:hi), w) + lo - 1
    (i <= hi && flat.head[i] == w) || throw(ArgumentError("$v-$w is not an edge"))
    return flat.eid[i]
end

# DFS state for the block search: discovery times, lowpoints, the tree edge into
# each vertex, the scan position in each CSR row, and the stack of edges whose
# block is not yet closed.
mutable struct _BlockState
    disc::Vector{Int}
    low::Vector{Int}
    parent_edge::Vector{Int}
    cursor::Vector{Int}
    edge_stack::Vector{Int}
    edge_block::Vector{Int}
    is_cut::BitVector
    nblocks::Int
    time::Int
end

function _block_labels(flat::_FlatGraph)
    n = flat.n
    st = _BlockState(
        zeros(Int, n),
        zeros(Int, n),
        zeros(Int, n),
        copy(flat.off[1:n]),
        Int[],
        zeros(Int, flat.m),
        falses(n),
        0,
        0,
    )
    for r = 1:n
        st.disc[r] == 0 && _block_dfs!(st, flat, r)
    end
    return st.edge_block, st.nblocks, st.is_cut
end

function _block_dfs!(st::_BlockState, flat::_FlatGraph, root::Int)
    st.time += 1
    st.disc[root] = st.low[root] = st.time
    stack = [root]
    root_children = 0
    while !isempty(stack)
        v = stack[end]
        if st.cursor[v] < flat.off[v+1]
            child = _block_advance!(st, flat, v)
            child == 0 && continue
            v == root && (root_children += 1)
            push!(stack, child)
        else
            pop!(stack)
            isempty(stack) || _block_retreat!(st, stack[end], v, root)
        end
    end
    root_children >= 2 && (st.is_cut[root] = true)
    return nothing
end

# Look at the next CSR entry of `v`: a tree edge returns the new child, a back
# edge updates `low[v]`; both are stacked. Returns 0 when no child was entered.
function _block_advance!(st::_BlockState, flat::_FlatGraph, v::Int)
    i = st.cursor[v]
    st.cursor[v] = i + 1
    w, e = flat.head[i], flat.eid[i]
    e == st.parent_edge[v] && return 0
    if st.disc[w] == 0
        push!(st.edge_stack, e)
        st.time += 1
        st.disc[w] = st.low[w] = st.time
        st.parent_edge[w] = e
        return w
    end
    st.disc[w] < st.disc[v] || return 0
    push!(st.edge_stack, e)
    st.low[v] = min(st.low[v], st.disc[w])
    return 0
end

# `v` is finished and `p` is its DFS parent: propagate the lowpoint, and close a
# block when nothing below `v` reaches above `p`.
function _block_retreat!(st::_BlockState, p::Int, v::Int, root::Int)
    st.low[p] = min(st.low[p], st.low[v])
    st.low[v] >= st.disc[p] || return nothing
    p == root || (st.is_cut[p] = true)
    st.nblocks += 1
    while true
        e = pop!(st.edge_stack)
        st.edge_block[e] = st.nblocks
        e == st.parent_edge[v] && break
    end
    return nothing
end

# Vertex lists of the blocks, and for each edge the local numbers of its smaller
# (`lo_local`) and larger (`hi_local`) endpoint in its block. A vertex is appended
# to a block the first time one of its edges in that block is seen; `stamp[b] == v`
# means `v` was the last vertex appended to block `b`.
function _block_vertex_maps(flat::_FlatGraph, edge_block, nblocks, ::Type{T}) where {T}
    maps = [T[] for _ = 1:nblocks]
    stamp = zeros(Int, nblocks)
    lo_local = zeros(Int, flat.m)
    hi_local = zeros(Int, flat.m)
    for v = 1:flat.n, i = flat.off[v]:(flat.off[v+1]-1)
        e = flat.eid[i]
        b = edge_block[e]
        if stamp[b] != v
            stamp[b] = v
            push!(maps[b], T(v))
        end
        local_v = length(maps[b])
        v < flat.head[i] ? (lo_local[e] = local_v) : (hi_local[e] = local_v)
    end
    return maps, lo_local, hi_local
end
