# Edits of a PlanarGraph that keep the embedding.
#
# Every function changes `g` in place and returns it. Vertex numbers never change,
# so a contracted vertex is left isolated instead of being renumbered away. The
# rotation lists are plain vectors, so a change costs `O(degree)` per vertex
# touched (and finding the entry of one vertex in the list of another is a scan).

function _require_edge(g::PlanarGraph, u::Integer, v::Integer)
    has_edge(g.graph, u, v) || throw(ArgumentError("$u-$v is not an edge of the graph"))
    return nothing
end

# Remove the first entry `x` of `r`.
function _remove_entry!(r::Vector, x)
    deleteat!(r, findfirst(==(x), r)::Int)
    return r
end

"""
    delete_edge!(g, u, v) -> g

Remove the edge `uv`, keeping the cyclic order of the remaining edges at every
vertex, so the result is again a planar embedding of the smaller graph. Throws an
`ArgumentError` when `uv` is not an edge. `Graphs.rem_edge!(g, u, v)` is the same
operation returning a `Bool`. The cost is `O(deg(u) + deg(v))`.
"""
function delete_edge!(g::PlanarGraph, u::Integer, v::Integer)
    _require_edge(g, u, v)
    _remove_entry!(g.rotation[u], v)
    _remove_entry!(g.rotation[v], u)
    Graphs.rem_edge!(g.graph, u, v)
    return g
end

function Graphs.rem_edge!(g::PlanarGraph, u::Integer, v::Integer)
    has_edge(g.graph, u, v) || return false
    delete_edge!(g, u, v)
    return true
end

"""
    contract_edge!(g, u, v) -> g

Contract the edge `uv` into `u`: the neighbours of `v` become neighbours of `u`, in
the position `v` held in the embedding, and `v` is left isolated (it keeps its
number). A neighbour of both `u` and `v` would get two parallel edges to `u`; one
of them is dropped, so the graph stays simple and the embedding stays planar (the
triangle `uvw` of a triangulation disappears: three edges fewer in all). Throws an
`ArgumentError` when `uv` is not an edge. The expected cost is `O(deg(u) + deg(v))`
plus a scan of the rotation of every neighbour of `v`.

```julia
g = planar_wheel(6)
contract_edge!(g, 1, 2)
is_planar_embedding(g)      # true
```
"""
function contract_edge!(g::PlanarGraph{T}, u::Integer, v::Integer) where {T}
    _require_edge(g, u, v)
    around_u = _after(g.rotation[u], v)
    around_v = _after(g.rotation[v], u)
    shared = Set{T}(w for w in around_v if has_edge(g.graph, u, w))
    for w in around_v
        _hand_over!(g, w, T(u), T(v), w in shared)
    end
    g.rotation[u] = vcat(around_u, T[w for w in around_v if !(w in shared)])
    g.rotation[v] = T[]
    _merge_adjacency!(g.graph, T(u), T(v), shared)
    return g
end

# The adjacency lists after the contraction, in O(deg(u) + deg(v)): the list of
# `u` becomes the sorted merge of its old list and the unshared neighbours of `v`,
# both without the edge `uv`, and `v` is left with none. (Edge by edge, every
# `add_edge!` would insert into the middle of the list of `u`.)
function _merge_adjacency!(graph::SimpleGraph{T}, u::T, v::T, shared) where {T}
    old_u = graph.fadjlist[u]
    from_v = T[w for w in graph.fadjlist[v] if w != u && !(w in shared)]
    merged = Vector{T}(undef, length(old_u) - 1 + length(from_v))
    i, j, k = 1, 1, 0
    while i <= length(old_u) || j <= length(from_v)
        if i <= length(old_u) && old_u[i] == v
            i += 1
        elseif j > length(from_v) || (i <= length(old_u) && old_u[i] < from_v[j])
            merged[k+=1] = old_u[i]
            i += 1
        else
            merged[k+=1] = from_v[j]
            j += 1
        end
    end
    graph.fadjlist[u] = merged
    graph.ne -= 1 + length(shared)
    graph.fadjlist[v] = T[]
    return nothing
end

# The entries of `r` that follow `x` cyclically, without `x`.
function _after(r::Vector, x)
    i = findfirst(==(x), r)::Int
    return vcat(r[(i+1):end], r[1:(i-1)])
end

# Neighbour `w` of `v` now sees `u` in place of `v`; when it saw `u` already, the
# entry of `v` is dropped.
function _hand_over!(g::PlanarGraph{T}, w::T, u::T, v::T, shared::Bool) where {T}
    w == u && return nothing
    r = g.rotation[w]
    shared ? _remove_entry!(r, v) : (r[findfirst(==(v), r)::Int] = u)
    # In the sorted list of `w`, `v` is dropped and (unless shared) `u` added:
    # O(deg(w)), like the scan of its rotation above.
    list = g.graph.fadjlist[w]
    deleteat!(list, searchsortedfirst(list, v))
    shared || insert!(list, searchsortedfirst(list, u), u)
    return nothing
end

"""
    add_edge_in_face!(g, u, v; after_u = nothing, after_v = nothing) -> g

Add the edge `uv` inside a face. At `u` the new edge goes right after the neighbour
`after_u` in the counter-clockwise rotation, that is into the corner between
`after_u` and the next neighbour; `after_v` does the same at `v`. A vertex of degree
0 needs no corner and one of degree 1 has only one; a larger degree requires it.
The two corners must lie on one face, which is checked by walking that face (the
expected cost is the length of the face plus the sum of the degrees of the distinct
vertices on it). An endpoint of degree 0 can go into any
face. When the corners are on no common face, `u` and `v` may still lie in different
components; the edge then joins them (any two corners are fine), which costs one
search from `u`, `O(n + m)`, to find out.

Throws an `ArgumentError` for `u == v`, an existing edge, an unknown vertex, a
corner that is missing, wrong or on another face.

```julia
g = planar_cycle(6)
add_edge_in_face!(g, 1, 4; after_u = 2, after_v = 5)    # a chord of the inner face
```
"""
function add_edge_in_face!(
    g::PlanarGraph{T},
    u::Integer,
    v::Integer;
    after_u = nothing,
    after_v = nothing,
) where {T}
    _check_new_edge(g, u, v)
    pu = _corner(g, u, after_u)
    pv = _corner(g, v, after_v)
    _share_face(g, (u, pu), (v, pv)) ||
        !_connected(g, u, v) ||
        throw(ArgumentError("the corners of $u and $v are not on one face"))
    insert!(g.rotation[u], pu + 1, T(v))
    insert!(g.rotation[v], pv + 1, T(u))
    Graphs.add_edge!(g.graph, u, v)
    return g
end

function _check_new_edge(g::PlanarGraph, u::Integer, v::Integer)
    (Graphs.has_vertex(g.graph, u) && Graphs.has_vertex(g.graph, v)) ||
        throw(ArgumentError("$u or $v is not a vertex of the graph"))
    u == v && throw(ArgumentError("a self-loop cannot be added"))
    has_edge(g.graph, u, v) && throw(ArgumentError("$u-$v is already an edge"))
    return nothing
end

# Position in the rotation of `u` after which a new edge goes: 0 when `u` has no
# edge.
function _corner(g::PlanarGraph, u::Integer, after)
    r = g.rotation[u]
    isempty(r) && return after === nothing ? 0 : throw(_bad_corner(u, after))
    after === nothing && length(r) == 1 && return 1
    after === nothing &&
        throw(ArgumentError("vertex $u has $(length(r)) edges: give after_u"))
    i = findfirst(==(after), r)
    i === nothing && throw(_bad_corner(u, after))
    return i
end

_bad_corner(u, after) = ArgumentError("$after is not a neighbour of $u")

# The face of the corner after position `p` at `u` contains the dart from `u` to
# `r[p]`; the face to the left of a dart `x -> y` goes on along `y -> pred(x)`.
function _share_face(g::PlanarGraph, (u, pu), (v, pv))
    (pu == 0 || pv == 0) && return true
    first = (u, g.rotation[u][pu])
    target = (v, g.rotation[v][pv])
    positions = Dict{eltype(g),Dict{eltype(g),Int}}()
    dart = first
    while true
        dart == target && return true
        dart = _next_on_face(g, dart, positions)
        dart == first && return false
    end
end

# Whether `v` can be reached from `u` (only asked when the corners share no face).
function _connected(g::PlanarGraph, u::Integer, v::Integer)
    seen = falses(nv(g))
    seen[u] = true
    stack = Int[u]
    while !isempty(stack)
        x = pop!(stack)
        x == v && return true
        for w in neighbors(g.graph, x)
            seen[w] && continue
            seen[w] = true
            push!(stack, w)
        end
    end
    return false
end

# `positions[y]` maps each neighbour of `y` to its place in the rotation of `y`; it is
# built the first time the walk reaches `y`, so a face that passes a vertex many
# times (the centre of a star) pays for its rotation once.
function _next_on_face(g::PlanarGraph, (x, y), positions)
    r = g.rotation[y]
    index = get!(positions, y) do
        Dict(w => i for (i, w) in enumerate(r))
    end
    i = index[x]
    return (y, r[mod1(i - 1, length(r))])
end
