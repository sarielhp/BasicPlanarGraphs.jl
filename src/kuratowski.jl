# A Kuratowski subgraph certifying non-planarity, by repeated planarity tests.
#
# An edge-minimal non-planar subgraph is a subdivision of K5 or K3,3 (Kuratowski),
# so it suffices to shrink the edge set while it stays non-planar:
#
# 1. The shortest non-planar prefix E[1:k] of the edge list (galloping, then
#    bisection). E[1:k-1] is planar, so k <= 3n - 5, and E[k] is in every
#    non-planar subset of the prefix: it is the "required" edge.
# 2. Reduce: keep the block containing the required edge (the other blocks are
#    subgraphs of a planar graph, and a graph is planar when all its blocks are),
#    then smooth it, replacing every maximal chain through degree-2 vertices by one
#    edge that remembers its path. Neither step changes planarity.
# 3. Delete in chunks: try to drop each run of `c` consecutive edges, keeping the
#    drop when the rest stays non-planar; reduce again; halve `c`. A full pass with
#    `c = 1` leaves a minimal set, since every edge it keeps was necessary for a
#    superset of the final set.
#
# Large chunks remove the bulk of a big graph in a few tests, and the reductions
# collapse what is left, so the final single-edge pass runs on a small graph. The
# worst case is still quadratic, when many large chunks each break non-planarity.

"""
    KuratowskiSubgraph{T}

A certificate of non-planarity returned by [`kuratowski_subgraph`](@ref).

- `kind::Symbol`: `:K5` or `:K33`.
- `edges::Vector{Graphs.SimpleEdge{T}}`: the edges of a subdivision of `K5` or
  `K3,3` in the input graph, in the input's vertex numbers, sorted.
- `branch_vertices::Vector{T}`: the vertices of the subdivision that are vertices of
  `K5` (five, of degree 4) or `K3,3` (six, of degree 3), in increasing order; the
  others have degree 2 and lie on the subdivided paths.
"""
struct KuratowskiSubgraph{T<:Integer}
    kind::Symbol
    edges::Vector{Graphs.SimpleEdge{T}}
    branch_vertices::Vector{T}
end

function Base.show(io::IO, k::KuratowskiSubgraph)
    print(io, "KuratowskiSubgraph(:", k.kind, ", ", length(k.edges), " edges)")
    return nothing
end

"""
    kuratowski_subgraph(g) -> Union{KuratowskiSubgraph, Nothing}

`nothing` when `g` is planar; otherwise a subdivision of `K5` or `K3,3` contained in
`g`, which proves that `g` is not planar (Kuratowski's theorem); see
[`KuratowskiSubgraph`](@ref). `g` is a `SimpleGraph` or a `PlanarGraph` (whose
stored rotation is ignored).

The planar case costs one [`is_planar_linear`](@ref) call, `O(n + m)`. A
non-planar graph is shrunk by repeated planarity tests: to the shortest non-planar
prefix of its edge list, to the biconnected block of that prefix through its last
edge, and then by deleting runs of edges of halving length while the graph stays
non-planar, smoothing away degree-2 chains between passes. This is not the
linear-time extraction of Boyer–Myrvold: the worst case is quadratic. Measured:
`K5` with every edge subdivided into a path of 10^4 edges about a second; a random
triangulation of 10^5 vertices plus one edge about 2 seconds; a `150 × 150` grid
with both corner-to-corner diagonals added about 10 seconds, and `300 × 300` about
two minutes (every edge of the grid is a candidate and the certificate is long).

The certificate is minimal (removing any of its edges leaves a planar graph) but
not necessarily the smallest Kuratowski subgraph of `g`.

```julia
k = kuratowski_subgraph(complete_graph(5))
k.kind, length(k.edges)          # (:K5, 10)
kuratowski_subgraph(planar_grid(3, 3)) === nothing
```
"""
function kuratowski_subgraph(g::SimpleGraph{T}) where {T}
    is_planar_linear(g) && return nothing
    all_edges = [(Int(src(e)), Int(dst(e))) for e in edges(g)]
    tester = _EdgeSetTester(Int(nv(g)))
    k = _first_nonplanar_prefix(tester, all_edges)
    set = _ChainSet(all_edges[1:k], [[e] for e in all_edges[1:k]], k)
    set = _chunk_delete(tester, _reduce(set))
    return _classify_kuratowski(reduce(vcat, set.paths), T)
end

kuratowski_subgraph(g::PlanarGraph) = kuratowski_subgraph(g.graph)

# Planarity of an edge set, with its vertices renumbered `1:k` in order of first
# appearance, so a test costs time linear in the number of edges. `stamp` and
# `label` are reused across tests; `generation` invalidates old labels.
mutable struct _EdgeSetTester
    stamp::Vector{Int}
    label::Vector{Int}
    generation::Int
end

_EdgeSetTester(n::Int) = _EdgeSetTester(zeros(Int, n), zeros(Int, n), 0)

function _label!(t::_EdgeSetTester, v::Int, count::Base.RefValue{Int})
    if t.stamp[v] != t.generation
        t.stamp[v] = t.generation
        count[] += 1
        t.label[v] = count[]
    end
    return t.label[v]
end

function _planar_edges!(t::_EdgeSetTester, edge_iter)
    t.generation += 1
    count = Ref(0)
    relabelled = Tuple{Int,Int}[]
    for (u, v) in edge_iter
        push!(relabelled, (_label!(t, u, count), _label!(t, v, count)))
    end
    graph = SimpleGraph(count[])
    for (u, v) in relabelled
        Graphs.add_edge!(graph, u, v)
    end
    return is_planar_linear(graph)
end

# Smallest `j` with `edges[1:j]` non-planar; all of `edges` must be non-planar.
function _first_nonplanar_prefix(t::_EdgeSetTester, edges::Vector{Tuple{Int,Int}})
    m = length(edges)
    lo, hi = 0, 1                     # invariant: prefix `lo` is planar
    while hi < m && _planar_edges!(t, view(edges, 1:hi))
        lo, hi = hi, min(2hi, m)
    end
    while hi - lo > 1                 # prefix `hi` is non-planar
        mid = (lo + hi) ÷ 2
        _planar_edges!(t, view(edges, 1:mid)) ? (lo = mid) : (hi = mid)
    end
    return hi
end

# A non-planar set of chains: chain `i` joins `ends[i]` (no two chains share both
# ends) through the input edges `paths[i]`, and chain `required` is in every
# non-planar subset still under consideration.
struct _ChainSet
    ends::Vector{Tuple{Int,Int}}
    paths::Vector{Vector{Tuple{Int,Int}}}
    required::Int
end

# Restrict to the block through the required chain, then smooth (see the header).
function _reduce(set::_ChainSet)
    ends = set.ends
    flat = _flat_graph(_edges_graph(ends))
    edge_block, _, _ = _block_labels(flat)
    keep = edge_block[_edge_id(flat, ends[set.required]...)]
    chain_of = zeros(Int, flat.m)
    for (i, (u, v)) in enumerate(ends)
        e = _edge_id(flat, u, v)
        edge_block[e] == keep && (chain_of[e] = i)
    end
    return _smooth(set, flat, chain_of)
end

# Merge chains through vertices of degree 2 (counting only chains with
# `chain_of[e] != 0`); parallels after merging keep their first copy.
function _smooth(set::_ChainSet, flat::_FlatGraph, chain_of::Vector{Int})
    deg = zeros(Int, flat.n)
    for v = 1:flat.n, i = flat.off[v]:(flat.off[v+1]-1)
        chain_of[flat.eid[i]] == 0 || (deg[v] += 1)
    end
    seen = falses(flat.m)
    ends = Tuple{Int,Int}[]
    paths = Vector{Vector{Tuple{Int,Int}}}()
    index_of = Dict{Tuple{Int,Int},Int}()
    required = 0
    for b = 1:flat.n, i = flat.off[b]:(flat.off[b+1]-1)
        e = flat.eid[i]
        (deg[b] >= 3 && chain_of[e] != 0 && !seen[e]) || continue
        last, chains = _walk_chain(flat, chain_of, deg, b, i)
        foreach(c -> seen[c] = true, chains)
        key = (min(b, last), max(b, last))
        last == b && continue
        k = get!(index_of, key) do
            push!(ends, key)
            push!(paths, reduce(vcat, (set.paths[chain_of[c]] for c in chains)))
            length(paths)
        end
        any(c -> chain_of[c] == set.required, chains) && (required = k)
    end
    required == 0 && error("internal error: the required chain was smoothed away")
    return _ChainSet(ends, paths, required)
end

# Follow degree-2 vertices from branch vertex `b` through CSR slot `i`; returns
# the branch vertex at the end and the flat edge IDs of the chains passed.
function _walk_chain(flat::_FlatGraph, chain_of, deg, b::Int, i::Int)
    w, e = flat.head[i], flat.eid[i]
    chains = [e]
    while deg[w] == 2
        j = _other_live_slot(flat, chain_of, w, e)
        w, e = flat.head[j], flat.eid[j]
        push!(chains, e)
    end
    return w, chains
end

function _other_live_slot(flat::_FlatGraph, chain_of, w::Int, e::Int)
    for j = flat.off[w]:(flat.off[w+1]-1)
        f = flat.eid[j]
        (f != e && chain_of[f] != 0) && return j
    end
    error("internal error: degree-2 vertex without a second edge")
end

function _edges_graph(edge_list::Vector{Tuple{Int,Int}})
    graph = SimpleGraph(maximum(max(u, v) for (u, v) in edge_list))
    for (u, v) in edge_list
        Graphs.add_edge!(graph, u, v)
    end
    return graph
end

# Chunk deletion with halving chunk size, reducing after every pass that removed
# something; ends after a full pass with chunk size 1.
function _chunk_delete(t::_EdgeSetTester, set::_ChainSet)
    chunk = max(1, length(set.paths) ÷ 2)
    while true
        alive = _deletion_pass(t, set, chunk)
        removed = !all(alive)
        removed && (set = _reduce(_keep(set, alive)))
        chunk == 1 && return set
        chunk = max(1, min(chunk ÷ 2, length(set.paths) ÷ 2))
    end
end

function _deletion_pass(t::_EdgeSetTester, set::_ChainSet, chunk::Int)
    m = length(set.paths)
    alive = trues(m)
    ends = set.ends
    for start = 1:chunk:m
        run = start:min(start+chunk-1, m)
        candidates = [i for i in run if alive[i] && i != set.required]
        isempty(candidates) && continue
        alive[candidates] .= false
        rest = (ends[i] for i = 1:m if alive[i])
        _planar_edges!(t, rest) && (alive[candidates] .= true)
    end
    return alive
end

function _keep(set::_ChainSet, alive::BitVector)
    index = cumsum(alive)
    return _ChainSet(set.ends[alive], set.paths[alive], index[set.required])
end

function _classify_kuratowski(certificate::Vector{Tuple{Int,Int}}, ::Type{T}) where {T}
    deg = Dict{Int,Int}()
    for (u, v) in certificate
        deg[u] = get(deg, u, 0) + 1
        deg[v] = get(deg, v, 0) + 1
    end
    branch = sort!(T[v for (v, d) in deg if d >= 3])
    kind = length(branch) == 5 ? :K5 : :K33
    expected = kind == :K5 ? 4 : 3
    (length(branch) in (5, 6) && all(v -> deg[v] == expected, branch)) ||
        error("internal error: minimal non-planar subgraph is not a Kuratowski subdivision")
    edge_list =
        sort!([Graphs.SimpleEdge{T}(min(u, v), max(u, v)) for (u, v) in certificate])
    return KuratowskiSubgraph{T}(kind, edge_list, branch)
end
