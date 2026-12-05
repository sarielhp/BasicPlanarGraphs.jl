# Helpers shared by the test files.

# Rotation systems of several graphs side by side, vertex numbers shifted.
function disjoint_union(parts::PlanarGraph...)
    rot = Vector{Vector{Int}}()
    offset = 0
    for part in parts
        append!(rot, [Int[w + offset for w in r] for r in rotation(part)])
        offset += nv(part)
    end
    return PlanarGraph(rot)
end

# Delete each edge with probability `p`, keeping the rotation order.
function thin_out(g::PlanarGraph, p::Real, rng)
    gone = Set{Tuple{Int,Int}}()
    for e in edges(g)
        rand(rng) < p && push!(gone, (src(e), dst(e)))
    end
    kept(v, w) = !((v, w) in gone || (w, v) in gone)
    rot = rotation(g)
    return PlanarGraph([Int[w for w in rot[v] if kept(v, w)] for v = 1:nv(g)])
end

# The fastest of several runs after a warm-up, with a garbage collection before
# each, so that a pause or a busy core does not decide the comparison.
function fastest(f, g; repeats = 5)
    f(g)
    return minimum(begin
        GC.gc()
        @elapsed f(g)
    end for _ = 1:repeats)
end

# A triangulated tube of circumference 4 and length L whose last ring is fanned to
# a rim of 4q vertices capped by one vertex; vertex 1 is the apex at the other end.
# Once 4q is above about 8L most faces are beyond the last BFS levels, so every rung
# of the ladder is light, and the fundamental cycle runs down the whole tube. The
# rotations are written out: a triangulation has one embedding, but the BFS and the
# dual tree, and with them the bug, depend on which one the rotation starts from.
tube_ring(i, c) = i == 0 ? 1 : 1 + 4 * (i - 1) + mod1(c, 4)
tube_rim(L, q, j) = 1 + 4L + mod1(j, 4q)

# The rim vertices that ring vertex `c` of the last ring is joined to.
tube_fan(L, q, c) = [tube_rim(L, q, j) for j = ((c-1)*q):(c*q)]

# Counter-clockwise neighbours of ring vertex `c` of ring `i`: odd columns turn
# one way, even columns the other; the entries beyond the last ring are the fan.
function tube_ring_rotation(L, q, i, c)
    up(col) = i < L ? [tube_ring(i + 1, col)] : Int[]
    fan = i < L ? Int[] : tube_fan(L, q, c)
    same(col) = tube_ring(i, col)
    below(col) = i > 1 ? [tube_ring(i - 1, col)] : Int[]
    prev = tube_ring(i - 1, c)
    if isodd(c)
        return vcat(up(c), fan, up(c + 1), same(c + 1), prev, same(c - 1), up(c - 1))
    end
    return vcat(up(c), fan, same(c + 1), below(c + 1), prev, below(c - 1), same(c - 1))
end

# The rim vertex `j`: the cap, the next rim vertex, the ring vertex or two it is
# joined to, and the previous rim vertex.
function tube_rim_rotation(L, q, j)
    cap = 2 + 4L + 4q
    c = (j - 1) ÷ q + 1
    joined = j % q == 0 ? [tube_ring(L, c + 1), tube_ring(L, c)] : [tube_ring(L, c)]
    return vcat(cap, tube_rim(L, q, j + 1), joined, tube_rim(L, q, j - 1))
end

function tube_blob(L, q)
    cap = 2 + 4L + 4q
    rot = [Int[] for _ = 1:cap]
    rot[1] = [tube_ring(1, c) for c = 1:4]
    for i = 1:L, c = 1:4
        rot[tube_ring(i, c)] = tube_ring_rotation(L, q, i, c)
    end
    for j = 1:(4q)
        rot[tube_rim(L, q, j)] = tube_rim_rotation(L, q, j)
    end
    rot[cap] = [tube_rim(L, q, j) for j = (4q):-1:1]
    return PlanarGraph(rot)
end

# A triangulated m-cycle with b random vertices stacked into the faces of one side
# only. Its BFS level boundaries are often pinched (they pass a vertex twice), which
# made the cycle separator fall back to a cycle of length Θ(n).
function zigzag_blob(m, b; seed = 1)
    B = BasicPlanarGraphs
    rng = Xoshiro(seed)
    t = triangulate(planar_cycle(m))
    rot = [Int[Int(w) for w in t.rotation[v]] for v = 1:m]
    append!(rot, [Int[] for _ = 1:b])
    dg = B.DartGraph(PlanarGraph(rot))
    orbits, face_of = B.face_orbits(dg)
    oncycle(d) =
        (a = dg.tail[d]; c = dg.head[d]; mod1(a + 1, m) == c || mod1(c + 1, m) == a)
    d12 = findfirst(d -> dg.tail[d] == 1 && dg.head[d] == 2, 1:B.ndarts(dg))
    seen = falses(length(orbits))
    seed_face = face_of[dg.twin[d12]]
    seen[seed_face] = true
    queue = [seed_face]
    for f in queue, d in orbits[f]
        oncycle(d) && continue
        h = face_of[dg.twin[d]]
        seen[h] || (seen[h] = true; push!(queue, h))
    end
    faces = [orbits[f] for f in queue]
    for v = (m+1):(m+b)
        i = rand(rng, eachindex(faces))
        face = faces[i]
        faces[i] = faces[end]
        pop!(faces)
        append!(faces, B._split_triangle!(dg, face, v))
    end
    return PlanarGraph(dg)
end

# The rungs of the cycle separator's ladder phase and the BFS depths they use.
function separator_rungs(g::PlanarGraph)
    B = BasicPlanarGraphs
    h = B.DartGraph(g)
    first = B._fundamental_cycle(h)
    pu, pv = B._tree_paths(first.parent, first.root, first.u, first.v)
    parent, depth = B._forced_tree(h, first.root, pu, pv)
    _, cycles = B._rungs(h, first, parent, depth)
    return cycles, depth
end
