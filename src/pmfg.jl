# Planar maximally filtered graph (Tumminello, Aste, Di Matteo and Mantegna, 2005).
#
# The PMFG takes the pairs of a weighted complete graph in order of weight and keeps
# a pair as an edge when the graph stays planar, until it has 3n - 6 edges. Testing
# planarity once per pair costs O(n) a test and O(n^3) in all. This implementation
# returns the same graph and runs a full test for very few pairs:
#
# - The minimum spanning tree comes first: the greedy order accepts every pair that
#   joins two components, and those are exactly Kruskal's edges.
# - An embedding of the current graph is kept. A pair whose ends share a face of it
#   is inserted into that face without a test: the graph plus the edge is planar.
# - Rejection by certificate. A rigid core is a 3-connected subgraph, grown from a
#   K4 by vertices with at least three neighbours in it; cores sharing three
#   vertices merge (the union is again 3-connected). Its embedding is unique
#   (Whitney): the restriction of the current one. Each component of G - A (a
#   bridge) lies inside one face of the core A and touches A at its attachments, so
#   G + uv can be planar only if one face of A holds the attachments of u and of v
#   together, a vertex of A being its own attachment. This is the admissible-face
#   test of the Demoucron-Malgrange-Pertuiset planarity algorithm.
# - A pair that no core rejects and that fits no face of the current embedding gets
#   a full planarity test, and the graph is re-embedded when it passes.
#
# The certificates only ever reject pairs the full test would reject, so the result
# is the greedy PMFG; the tests compare it with one planarity test per pair.

"""
    pmfg(weights; similarity = true) -> PlanarGraph{Int}

Planar maximally filtered graph of the weighted complete graph on `n` vertices given
by the symmetric matrix `weights` (Tumminello, Aste, Di Matteo and Mantegna, PNAS
2005): the pairs `{i, j}` are taken from the strongest to the weakest, and each one
becomes an edge when the graph stays planar, until there are `3n - 6` edges. With
`similarity = true` (correlations, say) larger weights are stronger; with
`similarity = false` (distances) smaller ones are. Equal weights are taken in the
order of the pairs `(i, j)`, `i < j`, sorted by `j` and then by `i`; weights are
compared in their own type with `<` and `==` (so `-0.0` and `0.0` are equal, and no
two integers become equal by rounding). The diagonal is ignored; the off-diagonal
entries must be finite and the matrix exactly symmetric, with 1-based indices.

The result is the same graph as one planarity test per pair gives, returned with a
planar embedding: a triangulation for `n >= 3`, containing the maximum (or, for
distances, minimum) spanning tree. `n <= 2` gives that tree.

Most pairs are decided without a planarity test: pairs whose ends share a face of
the current embedding are inserted directly, and pairs are rejected by the
admissible-face test of rigid (3-connected) subgraphs, whose embeddings are unique.
How much this saves depends on the data. On correlation matrices of real (clustered)
data nearly every rejection is certified: gene expression correlations take about a
second for 1,000 variables and 20 s for 4,000, where one test per pair takes minutes
to hours. On structureless data (independent uniform weights, or distances along a
cycle or a grid) few rigid subgraphs form and the time is close to one test per pair; the
sort of the `n(n-1)/2` pairs and their scan are `O(n^2 log n)` and `O(n^2)` in any
case, and memory is `O(n^2)`. No worst-case bound better than the `O(n^3)` of one
test per pair is claimed: the certificates are sufficient conditions.

```julia
c = [1.0 0.9 0.2 0.4; 0.9 1.0 0.5 0.1; 0.2 0.5 1.0 0.7; 0.4 0.1 0.7 1.0]
g = pmfg(c)              # K4: four vertices allow 3n - 6 = 6 edges
ne(g) == 6
```
"""
function pmfg(weights::AbstractMatrix{<:Real}; similarity::Bool = true)
    n = _check_weights(weights)
    pairs = _pair_order(weights, n, similarity)
    tree = _spanning_tree(n, pairs)
    n <= 2 && return PlanarGraph([collect(neighbors(tree, v)) for v = 1:n])
    st = _PmfgState(tree)
    for (_, code) in pairs
        u, v = _pair_of(code, n)
        _consider!(st, u, v)
        ne(st.g) == 3n - 6 && break
    end
    return PlanarGraph(st.g, rotation_lists(st.emb.dg))
end

function _check_weights(w::AbstractMatrix)
    Base.require_one_based_indexing(w)
    n = size(w, 1)
    size(w, 2) == n || throw(ArgumentError("weights must be a square matrix"))
    for j = 1:n, i = 1:(j-1)
        isfinite(w[i, j]) || throw(ArgumentError("weight ($i, $j) is not finite"))
        w[i, j] == w[j, i] || throw(ArgumentError("weights must be symmetric ($i, $j)"))
    end
    return n
end

# The pairs i < j as (weight, code), strongest first. Weights are compared in their
# own type, so no two distinct weights become equal by conversion, and with `==`, so
# -0.0 and 0.0 tie; `code` encodes (i, j), and as the documented tie-break it makes
# every key distinct, so an in-place unstable sort gives the one order.
function _pair_order(w::AbstractMatrix, n::Int, similarity::Bool)
    pairs = Vector{Tuple{eltype(w),Int}}(undef, n * (n - 1) ÷ 2)
    k = 0
    for j = 2:n, i = 1:(j-1)
        pairs[k+=1] = (w[i, j], (j - 1) * n + i)
    end
    return similarity ? _sort_pairs!(pairs, >) : _sort_pairs!(pairs, <)
end

function _sort_pairs!(pairs, stronger::F) where {F}
    before(a, b) = stronger(a[1], b[1]) || (a[1] == b[1] && a[2] < b[2])
    return sort!(pairs; lt = before, alg = QuickSort)
end

_pair_of(code::Int, n::Int) = ((code - 1) % n + 1, (code - 1) ÷ n + 1)

# Kruskal: the pairs that join two components, in the given order.
function _spanning_tree(n::Int, pairs)
    tree = SimpleGraph(n)
    rep = collect(1:n)
    for (_, code) in pairs
        ne(tree) == n - 1 && break
        u, v = _pair_of(code, n)
        a, b = _find_root!(rep, u), _find_root!(rep, v)
        a == b && continue
        rep[a] = b
        Graphs.add_edge!(tree, u, v)
    end
    return tree
end

function _find_root!(rep::Vector{Int}, x::Int)
    while rep[x] != x
        rep[x] = rep[rep[x]]
        x = rep[x]
    end
    return x
end

# --- an embedding with the face of every dart ------------------------------------

# `face[d]` is the face on the corner after dart `d` in the counter-clockwise
# rotation of its tail: a dart inserted right after `d` goes into that face.
mutable struct _FaceIndex
    dg::DartGraph
    face::Vector{Int}
    nf::Int
    stamp::Vector{Int}
    corner::Vector{Int}
    epoch::Int
end

function _FaceIndex(dg::DartGraph)
    orbits, face = face_orbits(dg)
    room = max(2 * dg.n, length(orbits)) + 4   # a connected plane graph has <= 2n - 4 faces
    return _FaceIndex(dg, face, length(orbits), zeros(Int, room), zeros(Int, room), 0)
end

# Darts `a` at `u` and `b` at `v` whose corners lie on one face, or `(0, 0)`.
function _shared_corner(fi::_FaceIndex, u::Int, v::Int)
    fi.epoch += 1
    for a in incident_darts(fi.dg, u)
        fi.stamp[fi.face[a]] = fi.epoch
        fi.corner[fi.face[a]] = a
    end
    for b in incident_darts(fi.dg, v)
        f = fi.face[b]
        fi.stamp[f] == fi.epoch && return fi.corner[f], b
    end
    return 0, 0
end

# Insert uv into the face of the corners after `a` and `b`; the face splits in two.
function _insert_in_face!(fi::_FaceIndex, u::Int, v::Int, a::Int, b::Int)
    f = fi.face[a]
    d = add_edge!(fi.dg, u, v, a, b)
    resize!(fi.face, ndarts(fi.dg))
    _label_face!(fi, d, f)
    fi.nf += 1
    _label_face!(fi, fi.dg.twin[d], fi.nf)
    return fi
end

function _label_face!(fi::_FaceIndex, d::Int, id::Int)
    x = d
    while true
        fi.face[x] = id
        x = face_successor(fi.dg, x)
        x == d && return fi
    end
end

# --- rigid cores and their bridges ------------------------------------------------

# A 3-connected subgraph with its embedding, the vertices outside it grouped into
# bridges (union-find, `rep`), and the attachments of every bridge root.
mutable struct _Core
    inH::BitVector
    cnt::Dict{Int,Int}          # neighbours in the core of the vertices outside it
    emb::_FaceIndex             # empty until the first rebuild
    rep::Vector{Int}
    att::Dict{Int,Set{Int}}
    alive::Bool
end

mutable struct _Cores
    list::Vector{_Core}
    member::Vector{Vector{Int}}   # the cores of every vertex (dead ones included)
    order::Vector{Int}            # live cores, largest first
    vstamp::Vector{Int}
    fcount::Vector{Int}
    fstamp::Vector{Int}
    epoch::Int
end

_Cores(n::Int) = _Cores(_Core[], [Int[] for _ = 1:n], Int[], zeros(Int, n), Int[], Int[], 0)

mutable struct _PmfgState
    g::SimpleGraph{Int}
    emb::_FaceIndex
    cores::_Cores
end

function _PmfgState(tree::SimpleGraph{Int})
    n = nv(tree)
    dg = DartGraph(PlanarGraph([collect(neighbors(tree, v)) for v = 1:n]))
    return _PmfgState(copy(tree), _FaceIndex(dg), _Cores(n))
end

_live_cores(C::_Cores, x::Int) = (id for id in C.member[x] if C.list[id].alive)

# Decide the pair uv; true when it became an edge.
function _consider!(st::_PmfgState, u::Int, v::Int)
    has_edge(st.g, u, v) && return false
    _cores_reject(st.cores, u, v) && return false
    a, b = _shared_corner(st.emb, u, v)
    if a != 0
        _insert_in_face!(st.emb, u, v, a, b)
        Graphs.add_edge!(st.g, u, v)
    else
        _reembed_with!(st, u, v) || return false
    end
    _update_cores!(st, u, v)
    return true
end

function _reembed_with!(st::_PmfgState, u::Int, v::Int)
    Graphs.add_edge!(st.g, u, v)
    embedded = planar_embedding(st.g)
    if embedded === nothing
        Graphs.rem_edge!(st.g, u, v)
        return false
    end
    st.emb = _FaceIndex(DartGraph(embedded))
    return true
end

# Grow core `id` by the vertices of `start` and then by every vertex with three
# neighbours in it; true when it gained a vertex.
function _grow_core!(C::_Cores, id::Int, g::SimpleGraph, start)
    K = C.list[id]
    queue = collect(Int, start)
    grew = false
    while !isempty(queue)
        x = pop!(queue)
        K.inH[x] && continue
        K.inH[x] = true
        push!(C.member[x], id)
        grew = true
        for w in neighbors(g, x)
            K.cnt[w] = get(K.cnt, w, 0) + 1
            !K.inH[w] && K.cnt[w] >= 3 && push!(queue, w)
        end
    end
    return grew
end

# Absorb every live core that shares three vertices with core `id`.
function _merge_cores!(C::_Cores, id::Int, g::SimpleGraph)
    K = C.list[id]
    while true
        shared = Dict{Int,Int}()
        for x in findall(K.inH), o in _live_cores(C, x)
            o == id || (shared[o] = get(shared, o, 0) + 1)
        end
        other = findfirst(>=(3), shared)
        other === nothing && return C
        C.list[other].alive = false
        _grow_core!(C, id, g, findall(C.list[other].inH .& .!K.inH))
    end
end

# The embedding of core `id` (the restriction of the current one) and its bridges,
# from scratch: needed when the core gains vertices, which can split a bridge.
function _rebuild_core!(st::_PmfgState, id::Int)
    C = st.cores
    K = C.list[id]
    n = nv(st.g)
    rot = rotation_lists(st.emb.dg)
    K.emb = _FaceIndex(
        DartGraph(
            PlanarGraph([
                K.inH[v] ? Int[w for w in rot[v] if K.inH[w]] : Int[] for v = 1:n
            ]),
        ),
    )
    _find_bridges!(K, st.g)
    C.order = sort!(
        [i for i in eachindex(C.list) if C.list[i].alive];
        by = i -> -count(C.list[i].inH),
    )
    return K
end

function _find_bridges!(K::_Core, g::SimpleGraph)
    n = nv(g)
    K.rep = collect(1:n)
    empty!(K.att)
    seen = copy(K.inH)
    for r = 1:n
        seen[r] && continue
        seen[r] = true
        K.att[r] = _flood_bridge!(K, g, r, seen)
    end
    return K
end

function _flood_bridge!(K::_Core, g::SimpleGraph, r::Int, seen::BitVector)
    att = Set{Int}()
    stack = [r]
    while !isempty(stack)
        x = pop!(stack)
        K.rep[x] = r
        for w in neighbors(g, x)
            if K.inH[w]
                push!(att, w)
            elseif !seen[w]
                seen[w] = true
                push!(stack, w)
            end
        end
    end
    return att
end

function _new_core!(st::_PmfgState, quad)
    C = st.cores
    n = nv(st.g)
    push!(
        C.list,
        _Core(
            falses(n),
            Dict{Int,Int}(),
            _FaceIndex(DartGraph(n)),
            Int[],
            Dict{Int,Set{Int}}(),
            true,
        ),
    )
    id = length(C.list)
    _grow_core!(C, id, st.g, quad)
    _merge_cores!(C, id, st.g)
    _rebuild_core!(st, id)
    return id
end

# After the edge uv was added to the graph and its embedding.
function _update_cores!(st::_PmfgState, u::Int, v::Int)
    for id in copy(st.cores.order)          # the live cores; merges may kill some
        st.cores.list[id].alive && _update_core!(st, id, u, v)
    end
    _seed_cores!(st, u, v)
    return st
end

function _update_core!(st::_PmfgState, id::Int, u::Int, v::Int)
    K = st.cores.list[id]
    iu, iv = K.inH[u], K.inH[v]
    if iu && iv
        a, b = _shared_corner(K.emb, u, v)
        a == 0 && error("internal error: a rigid core has no face for an accepted edge")
        _insert_in_face!(K.emb, u, v, a, b)
    elseif iu || iv
        w, x = iu ? (v, u) : (u, v)
        push!(K.att[_find_root!(K.rep, w)], x)
        K.cnt[w] = get(K.cnt, w, 0) + 1
        if K.cnt[w] >= 3 && _grow_core!(st.cores, id, st.g, (w,))
            _merge_cores!(st.cores, id, st.g)
            _rebuild_core!(st, id)
        end
    else
        _unite_bridges!(K, u, v)
    end
    return K
end

function _unite_bridges!(K::_Core, u::Int, v::Int)
    ru, rv = _find_root!(K.rep, u), _find_root!(K.rep, v)
    ru == rv && return K
    small, big = length(K.att[ru]) <= length(K.att[rv]) ? (ru, rv) : (rv, ru)
    union!(K.att[big], K.att[small])
    delete!(K.att, small)
    K.rep[small] = big
    return K
end

# A new core for every K4 through uv that no core already holds three vertices of.
function _seed_cores!(st::_PmfgState, u::Int, v::Int)
    C = st.cores
    common = intersect(neighbors(st.g, u), neighbors(st.g, v))
    for x in common, y in common
        (x < y && has_edge(st.g, x, y)) || continue
        quad = (u, v, x, y)
        any(id -> count(q -> C.list[id].inH[q], quad) >= 3, _live_cores(C, u)) && continue
        _new_core!(st, quad)
    end
    return st
end

# --- the rejection test -----------------------------------------------------------

# Does some core prove that G + uv is not planar?
function _cores_reject(C::_Cores, u::Int, v::Int)
    for id in C.order
        K = C.list[id]
        K.alive && _core_rejects(C, K, u, v) && return true
    end
    return false
end

# No face of the core holds the attachments of u and of v together. The attachment
# set is stamped first (to count its distinct vertices), then the faces of its
# vertices are counted; a face reaching the size of the set admits the edge.
function _core_rejects(C::_Cores, K::_Core, u::Int, v::Int)
    ends = (_attachments(K, u), _attachments(K, v))
    !K.inH[u] && !K.inH[v] && _find_root!(K.rep, u) == _find_root!(K.rep, v) && return false
    _ensure_face_room!(C, K.emb.nf)
    C.epoch += 1
    total = _stamp_vertices!(C, ends)
    C.epoch += 1
    for side in ends, x in side
        C.vstamp[x] == C.epoch - 1 || continue
        C.vstamp[x] = C.epoch
        _count_faces!(C, K.emb, x, total) && return false
    end
    return true
end

_attachments(K::_Core, x::Int) = K.inH[x] ? (x,) : K.att[_find_root!(K.rep, x)]

function _stamp_vertices!(C::_Cores, ends)
    total = 0
    for side in ends, x in side
        C.vstamp[x] == C.epoch && continue
        C.vstamp[x] = C.epoch
        total += 1
    end
    return total
end

# Count the faces at `x`; true when one of them reaches `total` vertices.
function _count_faces!(C::_Cores, fi::_FaceIndex, x::Int, total::Int)
    for d in incident_darts(fi.dg, x)
        f = fi.face[d]
        if C.fstamp[f] != C.epoch
            C.fstamp[f] = C.epoch
            C.fcount[f] = 0
        end
        C.fcount[f] += 1
        C.fcount[f] == total && return true
    end
    return false
end

function _ensure_face_room!(C::_Cores, nf::Int)
    length(C.fcount) >= nf && return C
    resize!(C.fcount, 2nf)
    C.fstamp = zeros(Int, 2nf)
    return C
end
