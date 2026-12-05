# Incidence-preserving simplification of a multigraph with a rotation system.
#
# Loops are dropped and, for every unordered vertex pair, the edge whose smaller
# incidence ID is least is kept. The supplied rotations are filtered, never reordered.

"""
    IncidenceEdge(u, v, at_u, at_v)

An undirected edge between vertices `u` and `v` (a loop if equal). `at_u` and `at_v` are
its two distinct incidence IDs, the entries naming it in `rotations[u]` and
`rotations[v]`. `IncidenceEdge(v, u, at_v, at_u)` describes the same edge.
"""
struct IncidenceEdge
    u::Int
    v::Int
    at_u::Int
    at_v::Int
end

"""
    SimplifiedEmbedding

Result of [`simplify_embedding`](@ref): for every vertex `v`, `neighbors[v]` and
`incidences[v]` have equal length, and entry `j` of each describes one surviving
incidence (its original ID) and the neighbor it leads to. `neighbors` can be passed to
[`separator_hierarchy`](@ref). The arrays are fresh; treat them as read-only.
"""
struct SimplifiedEmbedding
    neighbors::Vector{Vector{Int}}
    incidences::Vector{Vector{Int}}
end

# Fill owner/opposite (size U) from the edges; reject malformed edge records.
function _index_incidences(n::Int, edges, U::Int)
    owner = zeros(Int, U)
    opposite = zeros(Int, U)
    for e in edges
        (1 <= e.u <= n && 1 <= e.v <= n) ||
            throw(ArgumentError("edge endpoint outside 1:$n"))
        a, b = e.at_u, e.at_v
        (1 <= a <= U && 1 <= b <= U) ||
            throw(ArgumentError("incidence ID outside 1:$U (IDs must be positive)"))
        a != b || throw(ArgumentError("an edge uses the same incidence ID twice"))
        (owner[a] == 0 && owner[b] == 0) ||
            throw(ArgumentError("an incidence ID is used by several edges"))
        owner[a] = e.u
        owner[b] = e.v
        opposite[a] = b
        opposite[b] = a
    end
    return owner, opposite
end

# Every rotation entry must be an unseen incidence of its own vertex, and all must appear.
function _check_rotations(rotations, owner::Vector{Int}, m::Int)
    seen = falses(length(owner))
    count = 0
    for (v, rotation) in enumerate(rotations), id in rotation
        (1 <= id <= length(owner) && owner[id] == v) ||
            throw(ArgumentError("rotation entry $id is foreign or at the wrong vertex"))
        seen[id] && throw(ArgumentError("rotation entry $id is repeated"))
        seen[id] = true
        count += 1
    end
    count == 2 * m ||
        throw(ArgumentError("an edge incidence is missing from the rotations"))
    return nothing
end

# Stable counting sort of `items` by `key[item]` in 1:n (O(n + length(items))).
function _stable_by(items::Vector{Int}, key::Vector{Int}, n::Int)
    start = zeros(Int, n + 1)
    for i in items
        start[key[i]+1] += 1
    end
    start[1] = 1
    for k = 1:n
        start[k+1] += start[k]
    end
    sorted = Vector{Int}(undef, length(items))
    for i in items
        sorted[start[key[i]]] = i
        start[key[i]] += 1
    end
    return sorted
end

# Mark the two incidences of the minimum-key edge of every nonloop endpoint pair.
function _select_edges(edges, n::Int, U::Int)
    lo = Vector{Int}(undef, length(edges))
    hi = similar(lo)
    nonloop = Int[]
    for (i, e) in enumerate(edges)
        lo[i], hi[i] = minmax(e.u, e.v)
        e.u != e.v && push!(nonloop, i)
    end
    order = _stable_by(_stable_by(nonloop, hi, n), lo, n)
    keep = falses(U)
    best = 0
    for (k, i) in enumerate(order)
        if k == 1 || lo[i] != lo[order[k-1]] || hi[i] != hi[order[k-1]]
            best != 0 && _mark!(keep, edges[best])
            best = i
        elseif _key(edges[i]) < _key(edges[best])
            best = i
        end
    end
    best != 0 && _mark!(keep, edges[best])
    return keep
end

_key(e::IncidenceEdge) = min(e.at_u, e.at_v)

function _mark!(keep::BitVector, e::IncidenceEdge)
    keep[e.at_u] = true
    keep[e.at_v] = true
    return keep
end

function _filter_rotations(rotations, owner::Vector{Int}, opposite::Vector{Int}, keep)
    incidences = [Int[id for id in rotation if keep[id]] for rotation in rotations]
    neighbors = [Int[owner[opposite[id]] for id in list] for list in incidences]
    return SimplifiedEmbedding(neighbors, incidences)
end

function _simplify_dense(rotations, edges, U::Int)
    n = length(rotations)
    owner, opposite = _index_incidences(n, edges, U)
    _check_rotations(rotations, owner, length(edges))
    keep = _select_edges(edges, n, U)
    return _filter_rotations(rotations, owner, opposite, keep)
end

"""
    simplify_embedding(rotations, edges; universe_size = largest ID) -> SimplifiedEmbedding

Remove loops and keep one edge per unordered vertex pair of the multigraph on vertices
`1:length(rotations)` with edges `edges::AbstractVector{IncidenceEdge}`;
`rotations[v]` lists the incidence IDs at `v` in cyclic order. The kept edge of a pair
is the one with least `min(at_u, at_v)`, so the result does not depend on edge order or
orientation. Each rotation is filtered, keeping the relative order and starting entry of
the survivors; IDs and vertices are never renumbered. Inputs are not mutated.

Incidence IDs must lie in `1:universe_size`; the default is the largest supplied ID (zero
without edges), and arrays of that size are allocated, so use
[`simplify_embedding_sparse`](@ref) for large, scattered IDs. Deterministic time and
space `O(n + m + U)` (plus `O(R)` for malformed rotation lists of total length `R`), by
counting sorts. Throws `ArgumentError` on malformed input.
"""
function simplify_embedding(
    rotations::AbstractVector{<:AbstractVector{Int}},
    edges::AbstractVector{IncidenceEdge};
    universe_size::Int = maximum((max(e.at_u, e.at_v) for e in edges); init = 0),
)
    universe_size >= 0 || throw(ArgumentError("negative incidence universe"))
    return _simplify_dense(rotations, edges, universe_size)
end

"""
    simplify_embedding_sparse(rotations, edges) -> SimplifiedEmbedding

Same result as [`simplify_embedding`](@ref) for arbitrary positive `Int` incidence IDs.
Storage never depends on the magnitude of an ID: the edge IDs and the rotation entries
are sorted together once as (ID, slot) pairs, replaced by the ranks of the edge IDs, and
translated back. Deterministic `O(n + N log(N + 2))` time and `O(n + N)` space, `N` the
number of edge IDs and rotation entries (`4m` for valid input). Throws `ArgumentError`
on malformed input.
"""
function simplify_embedding_sparse(
    rotations::AbstractVector{<:AbstractVector{Int}},
    edges::AbstractVector{IncidenceEdge},
)
    m2 = 2 * length(edges)
    keys = Vector{Int}(undef, m2 + sum(length, rotations; init = 0))
    for (i, e) in enumerate(edges)
        keys[2i-1], keys[2i] = e.at_u, e.at_v
    end
    all(>(0), view(keys, 1:m2)) || throw(ArgumentError("incidence IDs must be positive"))
    k = m2
    for rotation in rotations, id in rotation
        keys[k+=1] = id
    end
    rank, ids = _rank_ids(keys, m2)
    compact = [IncidenceEdge(e.u, e.v, rank[2i-1], rank[2i]) for (i, e) in enumerate(edges)]
    order = Vector{Vector{Int}}(undef, length(rotations))
    k = m2
    for (v, rotation) in enumerate(rotations)
        order[v] = rank[(k+1):(k+length(rotation))]
        k += length(rotation)
    end
    result = _simplify_dense(order, compact, length(ids))
    original = [Int[ids[r] for r in list] for list in result.incidences]
    return SimplifiedEmbedding(result.neighbors, original)
end

# Ranks of `keys` among the edge IDs `keys[1:m2]`, by one sort of (ID, slot) pairs, and
# the sorted edge IDs. Errors match a per-entry lookup: repeated edge IDs first, then the
# first rotation entry (in rotation order) that names no edge.
function _rank_ids(keys::Vector{Int}, m2::Int)
    pairs = sort!([(id, slot) for (slot, id) in enumerate(keys)]; alg = MergeSort)
    rank = zeros(Int, length(keys))
    ids = Int[]
    sizehint!(ids, m2)
    orphan = false
    lo = 1
    while lo <= length(pairs)
        hi = lo
        while hi < length(pairs) && pairs[hi+1][1] == pairs[lo][1]
            hi += 1
        end
        owners = count(j -> pairs[j][2] <= m2, lo:hi)
        owners <= 1 || throw(ArgumentError("an incidence ID is used by several edges"))
        if owners == 1
            push!(ids, pairs[lo][1])
            for j = lo:hi
                rank[pairs[j][2]] = length(ids)
            end
        else
            orphan = true
        end
        lo = hi + 1
    end
    if orphan
        slot = findfirst(==(0), rank)
        throw(ArgumentError("rotation entry $(keys[slot]) belongs to no edge"))
    end
    return rank, ids
end
