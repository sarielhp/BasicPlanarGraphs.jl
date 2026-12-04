# A rotation system read off a straight-line drawing: the neighbours of every
# vertex sorted counter-clockwise by the direction of their edge.

"""
    embedding_from_positions(g, positions; check = true) -> PlanarGraph

The embedding of `g` given by a straight-line drawing: the rotation of vertex `v`
lists its neighbours in counter-clockwise order of the direction from
`positions[v]` to theirs, with y growing upwards; this is the package's convention
for rotations (see `planar_grid`). `g` is a `SimpleGraph` or a `PlanarGraph` (whose
stored rotation is ignored); `positions[v]` is an `(x, y)` pair of real numbers,
and a [`GridDrawing`](@ref) is accepted in place of the vector. Runs in
`O(n + m log Δ)` time, `Δ` the maximum degree.

!!! note
    [`grid_drawing`](@ref) currently draws the mirror image of its input embedding,
    so reading a drawing back gives every rotation reversed: the same embedding up to
    reflection (`==` holds), with clockwise and counter-clockwise exchanged.

This is the natural way in for data that comes with coordinates, such as road
networks and meshes, where the drawing already fixes the embedding.

Directions are compared exactly for integer and rational coordinates (integers are
widened, so there is no overflow) and in floating point otherwise. An
`ArgumentError` is thrown when `length(positions) != nv(g)`, a coordinate is not
finite, two adjacent vertices share a position, or two edges leave a vertex in the
same direction (one would run along the other).

With `check = true` the result must also satisfy Euler's formula on every
component ([`is_planar_embedding`](@ref)), or an `ArgumentError` is thrown. That is
what a crossing-free drawing produces, but it is not a geometric test: a drawing
whose segments cross can still define a planar rotation system (a 4-cycle drawn as
a bowtie does), and is then accepted. `check = false` skips the test.

```julia
g = cycle_graph(4)
e = embedding_from_positions(g, [(0, 0), (1, 0), (1, 1), (0, 1)])
nfaces(e)   # 2
```
"""
function embedding_from_positions(
    g::SimpleGraph,
    positions::AbstractVector;
    check::Bool = true,
)
    length(positions) == nv(g) || throw(
        ArgumentError("$(length(positions)) positions for a graph with $(nv(g)) vertices"),
    )
    points = _exact_points(positions)
    rotation = [_ccw_neighbors(g, points, v) for v in vertices(g)]
    embedded = PlanarGraph(g, rotation)
    check &&
        !is_planar_embedding(embedded) &&
        throw(ArgumentError("the rotation read off the positions is not planar"))
    return embedded
end

function embedding_from_positions(g::PlanarGraph, positions; kwargs...)
    return embedding_from_positions(g.graph, positions; kwargs...)
end

function embedding_from_positions(g::SimpleGraph, d::GridDrawing; kwargs...)
    return embedding_from_positions(g, coordinates(d); kwargs...)
end

# Points in a number type where differences and cross products are exact:
# `Int128` for integers below 2^62 in absolute value (the cross product of two
# differences then stays below 2^127), `BigInt` for larger integers, `Rational`
# as given, and `Float64` for everything else.
function _exact_points(positions::AbstractVector)
    xs = [_coordinate(p, 1) for p in positions]
    ys = [_coordinate(p, 2) for p in positions]
    S = _exact_type(vcat(xs, ys))
    return [(S(x), S(y)) for (x, y) in zip(xs, ys)]
end

function _coordinate(p, i::Int)
    length(p) == 2 || throw(ArgumentError("a position must be an (x, y) pair, got $p"))
    x = p[i]
    (x isa Real && isfinite(x)) ||
        throw(ArgumentError("coordinates must be finite real numbers, got $x"))
    return x
end

const _EXACT_INT_BOUND = Int64(2)^62

function _exact_type(values::AbstractVector)
    if all(x -> x isa Integer, values)
        small = all(x -> -_EXACT_INT_BOUND < x < _EXACT_INT_BOUND, values)
        return small ? Int128 : BigInt
    end
    all(x -> x isa Union{Integer,Rational}, values) && return Rational{BigInt}
    return Float64
end

function _ccw_neighbors(g::SimpleGraph, points::Vector{Tuple{S,S}}, v) where {S}
    p = points[v]
    dirs = [(points[w][1] - p[1], points[w][2] - p[2]) for w in neighbors(g, v)]
    for (w, d) in zip(neighbors(g, v), dirs)
        iszero(d[1]) &&
            iszero(d[2]) &&
            throw(ArgumentError("adjacent vertices $v and $w have the same position"))
    end
    order = sortperm(dirs; lt = _angle_before)
    for i = 2:length(order)
        _same_direction(dirs[order[i-1]], dirs[order[i]]) || continue
        throw(ArgumentError("two edges leave vertex $v in the same direction"))
    end
    return collect(neighbors(g, v))[order]
end

# Counter-clockwise order of directions, starting at the positive x-axis: the
# upper half-plane (including the positive x-axis) before the lower one, and
# within a half-plane by the sign of the cross product.
_half(d) = (d[2] > 0 || (iszero(d[2]) && d[1] > 0)) ? 0 : 1
_cross(a, b) = a[1] * b[2] - a[2] * b[1]

function _angle_before(a, b)
    ha, hb = _half(a), _half(b)
    ha == hb || return ha < hb
    return _cross(a, b) > 0
end

_same_direction(a, b) = _half(a) == _half(b) && iszero(_cross(a, b))
