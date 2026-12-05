# Linear-time planarity testing and embedding.
#
# The algorithm is the Left-Right planarity criterion of Ulrik Brandes, *The
# Left-Right Planarity Test* (2009): a DFS orients the graph, the nesting graph
# of its lowpoints is built, a stack of conflict intervals is refined in a
# second DFS, and the resulting left/right partition of the back edges yields
# the rotation system. Every stage is a pass over vertices and edges, so the
# running time is O(n + m).
#
# The translation follows the reference implementation in NetworkX
# (`networkx/algorithms/planarity.py`, BSD-3-Clause), which is the published
# algorithm with the iterative formulations that avoid deep recursion.
#
# Edges are indexed `1:m` in flat CSR adjacency arrays and flat per-edge
# vectors, so neither dictionaries nor sets are allocated.

# --- flat CSR graph view -------------------------------------------------

struct _FlatGraph
    n::Int
    m::Int
    off::Vector{Int}
    head::Vector{Int}
    eid::Vector{Int}
end

# Build a CSR adjacency view whose neighbor order at every vertex matches
# `neighbors(graph, v)` and assigns each undirected edge a unique ID in `1:m`.
function _flat_graph(graph::SimpleGraph)
    n = Int(nv(graph))
    m = Int(ne(graph))
    off = Vector{Int}(undef, n + 1)
    off[1] = 1
    for v = 1:n
        off[v+1] = off[v] + degree(graph, v)
    end
    pos = copy(off)
    head = Vector{Int}(undef, 2m)
    eid = Vector{Int}(undef, 2m)
    next_id = 0
    for v = 1:n
        for w_raw in neighbors(graph, v)
            w = Int(w_raw)
            w == v && throw(ArgumentError("self-loops are not supported (vertex $v)"))
            v < w || continue
            next_id += 1
            pv = pos[v]
            pos[v] = pv + 1
            head[pv] = w
            eid[pv] = next_id
            pw = pos[w]
            pos[w] = pw + 1
            head[pw] = v
            eid[pw] = next_id
        end
    end
    return _FlatGraph(n, m, off, head, eid)
end

# --- conflict stack ------------------------------------------------------

struct _Span
    low::Int
    high::Int
end

const _EMPTY_SPAN = _Span(0, 0)

struct _StackPair
    left::_Span
    right::_Span
    id::Int
end

mutable struct _ConflictStack
    items::Vector{_StackPair}
    next_id::Int
end

_ConflictStack() = _ConflictStack(_StackPair[], 0)

_stack_top_id(cs::_ConflictStack) = isempty(cs.items) ? 0 : cs.items[end].id

function _push_pair!(cs::_ConflictStack, left::_Span, right::_Span)
    cs.next_id += 1
    push!(cs.items, _StackPair(left, right, cs.next_id))
    return cs.next_id
end

_span_empty(s::_Span) = s.low == 0 && s.high == 0

_conflicting(s::_Span, b::Int, lowpt::Vector{Int}) = s.high != 0 && lowpt[s.high] > lowpt[b]

function _lowest_top(cs::_ConflictStack, lowpt::Vector{Int})
    p = cs.items[end]
    p.left.low == 0 && return lowpt[p.right.low]
    p.right.low == 0 && return lowpt[p.left.low]
    return min(lowpt[p.left.low], lowpt[p.right.low])
end

# --- half-edge doubly linked lists ---------------------------------------

# Half-edges `2e - 1` (`orient_tail[e] -> orient_head[e]`) and `2e` (`reverse`).
# `cw[h]` is the half-edge after `h` clockwise; `ccw[h]` is the one before it.
struct _HalfEdges
    cw::Vector{Int}
    ccw::Vector{Int}
    leftmost::Vector{Int}
    head::Vector{Int}
end

function _HalfEdges(n::Int, m::Int, orient_tail::Vector{Int}, orient_head::Vector{Int})
    head = Vector{Int}(undef, 2m)
    for e = 1:m
        head[2*e-1] = orient_head[e]
        head[2*e] = orient_tail[e]
    end
    return _HalfEdges(zeros(Int, 2m), zeros(Int, 2m), zeros(Int, n), head)
end

function _insert_cw!(he::_HalfEdges, v::Int, h::Int, cw_ref::Int)
    if cw_ref == 0
        he.cw[h] = h
        he.ccw[h] = h
        he.leftmost[v] = h
        return he
    end
    ref_ccw = he.ccw[cw_ref]
    he.cw[h] = cw_ref
    he.ccw[h] = ref_ccw
    he.cw[ref_ccw] = h
    he.ccw[cw_ref] = h
    return he
end

function _insert_ccw!(he::_HalfEdges, v::Int, h::Int, ccw_ref::Int)
    if ccw_ref == 0
        he.cw[h] = h
        he.ccw[h] = h
        he.leftmost[v] = h
        return he
    end
    ref_cw = he.cw[ccw_ref]
    he.cw[h] = ref_cw
    he.ccw[h] = ccw_ref
    he.ccw[ref_cw] = h
    he.cw[ccw_ref] = h
    return he
end

function _add_half_edge_first!(he::_HalfEdges, v::Int, h::Int)
    _insert_cw!(he, v, h, he.leftmost[v])
    he.leftmost[v] = h
    return he
end

function _rotation_of(he::_HalfEdges, v::Int)
    start = he.leftmost[v]
    start == 0 && return Int[]
    order = Int[he.head[start]]
    x = he.cw[start]
    while x != start
        push!(order, he.head[x])
        x = he.cw[x]
    end
    return order
end

# --- algorithm state -----------------------------------------------------

mutable struct _LRState
    g::_FlatGraph
    height::Vector{Int}
    parent_edge::Vector{Int}
    orient_tail::Vector{Int}
    orient_head::Vector{Int}
    out_first::Vector{Int}
    out_last::Vector{Int}
    out_next::Vector{Int}
    oriented::BitVector
    lowpt::Vector{Int}
    lowpt2::Vector{Int}
    nesting_depth::Vector{Int}
    ordered_off::Vector{Int}
    ordered_eids::Vector{Int}
    ref::Vector{Int}
    side::Vector{Int8}
    stack::_ConflictStack
    stack_bottom::Vector{Int}
    lowpt_edge::Vector{Int}
    left_ref::Vector{Int}
    right_ref::Vector{Int}
end

function _LRState(g::_FlatGraph)
    n, m = g.n, g.m
    return _LRState(
        g,
        fill(-1, n),
        zeros(Int, n),
        zeros(Int, m),
        zeros(Int, m),
        zeros(Int, n),
        zeros(Int, n),
        zeros(Int, m),
        falses(m),
        zeros(Int, m),
        zeros(Int, m),
        zeros(Int, m),
        zeros(Int, n + 1),
        Vector{Int}(undef, m),
        zeros(Int, m),
        ones(Int8, m),
        _ConflictStack(),
        zeros(Int, m),
        zeros(Int, m),
        zeros(Int, n),
        zeros(Int, n),
    )
end

# --- phase 1: orientation and lowpoints ----------------------------------

function _update_lowpoints!(st::_LRState, vw::Int, e::Int)
    e == 0 && return nothing
    low, second = st.lowpt[vw], st.lowpt2[vw]
    if low < st.lowpt[e]
        st.lowpt2[e] = min(st.lowpt[e], second)
        st.lowpt[e] = low
    elseif low > st.lowpt[e]
        st.lowpt2[e] = min(st.lowpt2[e], low)
    else
        st.lowpt2[e] = min(st.lowpt2[e], second)
    end
    return nothing
end

const _ORIENTED = 0
const _BACK_EDGE = 1
const _TREE_EDGE = 2

function _dfs_orientation!(st::_LRState, root::Int, cursor::Vector{Int}, skip::BitVector)
    dfs_stack = Int[root]
    while !isempty(dfs_stack)
        v = pop!(dfs_stack)
        _orient_step!(st, v, cursor, skip, dfs_stack)
    end
    return st
end

function _orient_step!(
    st::_LRState,
    v::Int,
    cursor::Vector{Int},
    skip::BitVector,
    dfs_stack::Vector{Int},
)
    e = st.parent_edge[v]
    stop = st.g.off[v+1]
    while cursor[v] < stop
        idx = cursor[v]
        w = st.g.head[idx]
        vw = st.g.eid[idx]
        kind = skip[vw] ? _BACK_EDGE : _orient_edge!(st, v, w, vw)
        if kind == _TREE_EDGE
            push!(dfs_stack, v)
            push!(dfs_stack, w)
            skip[vw] = true
            return nothing
        end
        kind == _BACK_EDGE && _nest_and_lowpoint!(st, v, vw, e)
        cursor[v] += 1
    end
    return nothing
end

function _orient_edge!(st::_LRState, v::Int, w::Int, vw::Int)
    st.oriented[vw] && return _ORIENTED
    st.oriented[vw] = true
    st.orient_tail[vw] = v
    st.orient_head[vw] = w
    prev = st.out_last[v]
    prev == 0 ? (st.out_first[v] = vw) : (st.out_next[prev] = vw)
    st.out_last[v] = vw
    st.lowpt[vw] = st.height[v]
    st.lowpt2[vw] = st.height[v]
    if st.height[w] == -1
        st.parent_edge[w] = vw
        st.height[w] = st.height[v] + 1
        return _TREE_EDGE
    end
    st.lowpt[vw] = st.height[w]
    return _BACK_EDGE
end

function _nest_and_lowpoint!(st::_LRState, v::Int, vw::Int, e::Int)
    chordal = st.lowpt2[vw] < st.height[v] ? 1 : 0
    st.nesting_depth[vw] = 2 * st.lowpt[vw] + chordal
    _update_lowpoints!(st, vw, e)
    return nothing
end

# --- phase 2: the LR test ------------------------------------------------

_chain_ref!(st::_LRState, low::Int, high::Int) = low != 0 && (st.ref[low] = high)

function _add_constraints!(st::_LRState, ei::Int, parent::Int)
    ok, right = _merge_return_edges!(st, _EMPTY_SPAN, ei, parent)
    ok || return false
    ok, left, right = _merge_conflict_edges!(st, _EMPTY_SPAN, right, ei)
    ok || return false
    if !_span_empty(left) || !_span_empty(right)
        _push_pair!(st.stack, left, right)
    end
    return true
end

function _merge_return_edges!(st::_LRState, right::_Span, ei::Int, parent::Int)
    cs = st.stack
    while true
        isempty(cs.items) && return false, right
        q = pop!(cs.items)
        qleft, qright = _span_empty(q.left) ? (q.left, q.right) : (q.right, q.left)
        _span_empty(qleft) || return false, right
        right = _merge_below!(st, right, qright, parent)
        _stack_top_id(cs) == st.stack_bottom[ei] && break
    end
    return true, right
end

function _merge_below!(st::_LRState, right::_Span, qright::_Span, parent::Int)
    if st.lowpt[qright.low] > st.lowpt[parent]
        _span_empty(right) && return qright
        _chain_ref!(st, right.low, qright.high)
        return _Span(qright.low, right.high)
    end
    st.ref[qright.low] = st.lowpt_edge[parent]
    return right
end

function _merge_conflict_edges!(st::_LRState, left::_Span, right::_Span, ei::Int)
    cs = st.stack
    while _conflicts_with_top(st, ei)
        q = pop!(cs.items)
        qleft, qright =
            _conflicting(q.right, ei, st.lowpt) ? (q.right, q.left) : (q.left, q.right)
        _conflicting(qright, ei, st.lowpt) && return false, left, right
        _chain_ref!(st, right.low, qright.high)
        qright.low != 0 && (right = _Span(qright.low, right.high))
        left = _prepend_left!(st, left, qleft)
    end
    return true, left, right
end

function _conflicts_with_top(st::_LRState, ei::Int)
    cs = st.stack
    isempty(cs.items) && return false
    top = cs.items[end]
    return _conflicting(top.left, ei, st.lowpt) || _conflicting(top.right, ei, st.lowpt)
end

function _prepend_left!(st::_LRState, left::_Span, qleft::_Span)
    _span_empty(left) && return qleft
    _chain_ref!(st, left.low, qleft.high)
    return _Span(qleft.low, left.high)
end

function _remove_back_edges!(st::_LRState, e::Int)
    u = st.orient_tail[e]
    cs = st.stack
    while !isempty(cs.items) && _lowest_top(cs, st.lowpt) == st.height[u]
        q = pop!(cs.items)
        q.left.low != 0 && (st.side[q.left.low] = Int8(-1))
    end
    if !isempty(cs.items)
        q = pop!(cs.items)
        qleft = _trim_side!(st, q.left, q.right, u)
        qright = _trim_side!(st, q.right, qleft, u)
        push!(cs.items, _StackPair(qleft, qright, q.id))
    end
    st.lowpt[e] < st.height[u] || return nothing
    isempty(cs.items) && return nothing
    top = cs.items[end]
    hl, hr = top.left.high, top.right.high
    if hl != 0 && (hr == 0 || st.lowpt[hl] > st.lowpt[hr])
        st.ref[e] = hl
    else
        st.ref[e] = hr
    end
    return nothing
end

function _trim_side!(st::_LRState, side::_Span, other::_Span, u::Int)
    low, high = side.low, side.high
    while high != 0 && st.orient_head[high] == u
        high = st.ref[high]
    end
    if high == 0 && low != 0
        _chain_ref!(st, low, other.low)
        st.side[low] = Int8(-1)
        low = 0
    end
    return _Span(low, high)
end

function _dfs_testing!(st::_LRState, root::Int, cursor::Vector{Int}, skip::BitVector)
    dfs_stack = Int[root]
    while !isempty(dfs_stack)
        v = pop!(dfs_stack)
        _test_step!(st, v, cursor, skip, dfs_stack) || return false
    end
    return true
end

function _test_step!(
    st::_LRState,
    v::Int,
    cursor::Vector{Int},
    skip::BitVector,
    dfs_stack::Vector{Int},
)
    e = st.parent_edge[v]
    stop = st.ordered_off[v+1]
    while cursor[v] < stop
        ei = st.ordered_eids[cursor[v]]
        w = st.orient_head[ei]
        if !skip[ei] && _start_testing_edge!(st, w, ei)
            push!(dfs_stack, v)
            push!(dfs_stack, w)
            skip[ei] = true
            return true
        end
        _integrate_edge!(st, v, ei, e) || return false
        cursor[v] += 1
    end
    e != 0 && _remove_back_edges!(st, e)
    return true
end

function _start_testing_edge!(st::_LRState, w::Int, ei::Int)
    st.stack_bottom[ei] = _stack_top_id(st.stack)
    ei == st.parent_edge[w] && return true
    st.lowpt_edge[ei] = ei
    _push_pair!(st.stack, _EMPTY_SPAN, _Span(ei, ei))
    return false
end

function _integrate_edge!(st::_LRState, v::Int, ei::Int, e::Int)
    st.lowpt[ei] < st.height[v] || return true
    if ei == st.ordered_eids[st.ordered_off[v]]
        e != 0 && (st.lowpt_edge[e] = st.lowpt_edge[ei])
        return true
    end
    e == 0 && return true
    return _add_constraints!(st, ei, e)
end

# --- phase 3: sides and the embedding ------------------------------------

function _sign!(ref::Vector{Int}, side::Vector{Int8}, stack::Vector{Int}, e::Int)
    cur = e
    while ref[cur] != 0
        push!(stack, cur)
        cur = ref[cur]
    end
    while !isempty(stack)
        x = pop!(stack)
        side[x] *= side[ref[x]]
        ref[x] = 0
    end
    return Int(side[e])
end

function _initialize_rotation!(he::_HalfEdges, st::_LRState, v::Int)
    previous = 0
    for idx = st.ordered_off[v]:(st.ordered_off[v+1]-1)
        h = 2 * st.ordered_eids[idx] - 1
        _insert_ccw!(he, v, h, previous)
        previous = h
    end
    return he
end

function _dfs_embedding!(st::_LRState, he::_HalfEdges, root::Int, cursor::Vector{Int})
    dfs_stack = Int[root]
    while !isempty(dfs_stack)
        v = pop!(dfs_stack)
        _embed_step!(st, he, v, cursor, dfs_stack)
    end
    return st
end

function _embed_step!(
    st::_LRState,
    he::_HalfEdges,
    v::Int,
    cursor::Vector{Int},
    dfs_stack::Vector{Int},
)
    stop = st.ordered_off[v+1]
    while cursor[v] < stop
        ei = st.ordered_eids[cursor[v]]
        cursor[v] += 1
        w = st.orient_head[ei]
        if ei == st.parent_edge[w]
            _add_half_edge_first!(he, w, 2 * ei)
            st.left_ref[v] = 2 * ei - 1
            st.right_ref[v] = 2 * ei - 1
            push!(dfs_stack, v)
            push!(dfs_stack, w)
            return nothing
        end
        if st.side[ei] == 1
            _insert_ccw!(he, w, 2 * ei, st.right_ref[w])
        else
            _insert_cw!(he, w, 2 * ei, st.left_ref[w])
            st.left_ref[w] = 2 * ei
        end
    end
    return nothing
end

# --- driver --------------------------------------------------------------

# Stable counting sort of integer keys in `lo:hi`; returns the indices in
# sorted order. Ties keep their original order, as `MergeSort` would.
function _stable_order(keys::Vector{Int}, lo::Int, hi::Int)
    counts = zeros(Int, hi - lo + 1)
    for k in keys
        counts[k-lo+1] += 1
    end
    position = 0
    for i in eachindex(counts)
        c = counts[i]
        counts[i] = position
        position += c
    end
    order = Vector{Int}(undef, length(keys))
    for i in eachindex(keys)
        p = counts[keys[i]-lo+1] + 1
        order[p] = i
        counts[keys[i]-lo+1] = p
    end
    return order
end

function _collect_out_edges(st::_LRState)
    n, m = st.g.n, st.g.m
    eids = Vector{Int}(undef, m)
    tails = Vector{Int}(undef, m)
    depths = Vector{Int}(undef, m)
    lo = typemax(Int)
    hi = typemin(Int)
    i = 0
    for v = 1:n
        e = st.out_first[v]
        while e != 0
            i += 1
            d = st.nesting_depth[e]
            eids[i] = e
            tails[i] = v
            depths[i] = d
            lo = min(lo, d)
            hi = max(hi, d)
            e = st.out_next[e]
        end
    end
    return eids, tails, depths, lo, hi
end

function _order_out_adjs_by_depth!(st::_LRState)
    n, m = st.g.n, st.g.m
    if m == 0
        fill!(st.ordered_off, 1)
        return st
    end
    eids, tails, depths, lo, hi = _collect_out_edges(st)
    by_depth = _stable_order(depths, lo, hi)
    eids = eids[by_depth]
    tails = tails[by_depth]
    by_tail = _stable_order(tails, 1, n)
    counts = zeros(Int, n)
    for k in eachindex(by_tail)
        ei = eids[by_tail[k]]
        st.ordered_eids[k] = ei
        counts[tails[by_tail[k]]] += 1
    end
    st.ordered_off[1] = 1
    for v = 1:n
        st.ordered_off[v+1] = st.ordered_off[v] + counts[v]
    end
    return st
end

function _run_lr_test(graph::SimpleGraph)
    n = Int(nv(graph))
    m = Int(ne(graph))
    n > 2 && m > 3 * n - 6 && return nothing, Int[]
    g = _flat_graph(graph)
    st = _LRState(g)
    roots = Int[]
    cursor = copy(g.off)
    skip = falses(m)
    for v = 1:n
        st.height[v] == -1 || continue
        st.height[v] = 0
        push!(roots, v)
        _dfs_orientation!(st, v, cursor, skip)
    end
    _order_out_adjs_by_depth!(st)
    copyto!(cursor, st.ordered_off)
    fill!(skip, false)
    for r in roots
        _dfs_testing!(st, r, cursor, skip) || return nothing, Int[]
    end
    return st, roots
end

function _rotation_system(graph::SimpleGraph)
    st, roots = _run_lr_test(graph)
    st === nothing && return nothing
    n, m = st.g.n, st.g.m
    sign_stack = Int[]
    for e = 1:m
        st.nesting_depth[e] = _sign!(st.ref, st.side, sign_stack, e) * st.nesting_depth[e]
    end
    _order_out_adjs_by_depth!(st)
    he = _HalfEdges(n, m, st.orient_tail, st.orient_head)
    for v = 1:n
        _initialize_rotation!(he, st, v)
    end
    cursor = copy(st.ordered_off)
    for r in roots
        _dfs_embedding!(st, he, r, cursor)
    end
    return [_rotation_of(he, v) for v = 1:n]
end

"""
    is_planar(g::PlanarGraph) -> Bool

Whether the underlying graph of `g` is planar. This is `Graphs.is_planar`, the
Left-Right planarity test; the stored rotation system plays no part, so a
`PlanarGraph` with a broken embedding still reports whether its graph is planar.
Use [`is_planar_embedding`](@ref) for the embedding question, and
[`planar_embedding`](@ref) to compute one.

!!! warning
    `Graphs.is_planar` recurses once per DFS edge and sorts the nesting depths
    by scanning them once per vertex, so its stack depth is the depth of the DFS
    forest and its running time is quadratic. It overflows the Julia stack on
    graphs with long paths — a `path_graph(100_000)`, or a road network — and
    the session is no longer trustworthy after that. Use
    [`is_planar_linear`](@ref) for anything larger than a few thousand vertices.
"""
is_planar(g::PlanarGraph) = is_planar(g.graph)

"""
    is_planar_linear(g) -> Bool

Whether `g` is planar, decided in `O(nv(g) + ne(g))` time by this package's own
iterative Left-Right test; the same criterion as `Graphs.is_planar`, without its
two scalability limits.

The two DFS passes run on an explicit stack, so the depth of the DFS forest does
not become the depth of the Julia call stack, and the graph is scanned a constant
number of times, so the running time is linear. Both matter in practice:
`is_planar` (which is `Graphs.is_planar`) throws a `StackOverflowError` from
about 10^5 vertices on a path, and is quadratic well before that, whereas this
function handles a road network with a million intersections.

Accepts a `SimpleGraph` and a `PlanarGraph`; for the latter a valid stored
rotation already proves planarity, so the answer is `true` without running the
test, and an invalid one is recomputed from the underlying graph.

```julia
julia> is_planar_linear(path_graph(100_000))
true
```

Use [`planar_embedding`](@ref) when the rotation system is wanted as well.
"""
function is_planar_linear(g::SimpleGraph)
    st, _ = _run_lr_test(g)
    return st !== nothing
end

function is_planar_linear(g::PlanarGraph)
    is_planar_embedding(g) && return true
    return is_planar_linear(g.graph)
end

"""
    planar_embedding(g::SimpleGraph) -> Union{PlanarGraph, Nothing}
    planar_embedding(g::PlanarGraph) -> Union{PlanarGraph, Nothing}

Compute a planar embedding of `g`, in `O(n + m)` time, or `nothing` when the
graph is not planar. The result is a [`PlanarGraph`](@ref) whose rotation system
satisfies Euler's formula on every component, so it can be passed to
[`separator`](@ref), [`triangulate`](@ref) and [`grid_drawing`](@ref).

For a `PlanarGraph` whose stored rotation is not planar, the embedding is
recomputed from the underlying graph. The result has the vertex type of `g`, and
the vertices keep their numbers.
"""
function planar_embedding(g::SimpleGraph)
    rotation = _rotation_system(g)
    rotation === nothing && return nothing
    return PlanarGraph(g, rotation)
end

function planar_embedding(g::PlanarGraph)
    is_planar_embedding(g) && return g
    return planar_embedding(g.graph)
end

# Directed graphs and other `Graphs.jl` types have no embedding in this package.
const _UNDIRECTED_ONLY = "an undirected SimpleGraph or a PlanarGraph is required"
planar_embedding(g::AbstractGraph) = throw(ArgumentError(_UNDIRECTED_ONLY))
is_planar_linear(g::AbstractGraph) = throw(ArgumentError(_UNDIRECTED_ONLY))
