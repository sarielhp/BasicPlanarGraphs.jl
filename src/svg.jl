# SVG output for straight-line drawings: edges as segments, vertices as discs.
#
# Positions are in the package's convention, y growing upwards (as in
# `grid_drawing`); SVG's y grows downwards, so the writer flips it.

"""
    write_svg(file, g, positions = coordinates(grid_drawing(g)); kwargs...)
    write_svg(io::IO, g, positions = ...; kwargs...)

Write a straight-line drawing of `g` as an SVG image: every edge a segment, every
vertex a disc. `file` is a path; `io` any `IO`. Returns `nothing`.

`positions[v]` is the point of vertex `v`, an `(x, y)` pair of real numbers with y
growing upwards; the default is the crossing-free [`grid_drawing`](@ref), which
needs `g` to be planar. Any positions work, for example those of a graph built
with [`embedding_from_positions`](@ref); the writer draws them as given and does not
check for crossings.

Keywords:

- `scale = 20`: SVG units per coordinate unit.
- `margin = 10`: blank border around the drawing, in SVG units.
- `radius = 3`: vertex disc radius, in SVG units (`0` draws no discs).
- `labels = false`: write each vertex number next to its disc.
- `stroke = "black"`, `fill = "black"`: edge and vertex colours.

`positions` may also be a [`GridDrawing`](@ref). Without positions `g` must be a
`PlanarGraph` or a `SimpleGraph`; with them, any graph whose `edges` are to be
drawn. An `ArgumentError` is thrown when `length(positions) != nv(g)`, a
coordinate is not finite, or a keyword is out of range.

```julia
g = planar_wheel(8)
write_svg("wheel.svg", g; labels = true)
```
"""
# Rendered in memory first, so a failure (bad positions, a non-planar graph without
# positions) leaves an existing file untouched.
function write_svg(file::AbstractString, g::AbstractGraph, args...; kwargs...)
    svg = sprint(io -> write_svg(io, g, args...; kwargs...))
    write(file, svg)
    return nothing
end

function write_svg(io::IO, g::Union{PlanarGraph,SimpleGraph}; kwargs...)
    return write_svg(io, g, coordinates(grid_drawing(g)); kwargs...)
end

function write_svg(io::IO, g::AbstractGraph, d::GridDrawing; kwargs...)
    return write_svg(io, g, coordinates(d); kwargs...)
end

# The keywords of `write_svg`, with their defaults.
Base.@kwdef struct _SvgStyle
    scale::Float64 = 20
    margin::Float64 = 10
    radius::Float64 = 3
    labels::Bool = false
    stroke::String = "black"
    fill::String = "black"
end

function write_svg(io::IO, g::AbstractGraph, positions::AbstractVector; kwargs...)
    style = _SvgStyle(; kwargs...)
    length(positions) == nv(g) || throw(
        ArgumentError("$(length(positions)) positions for a graph with $(nv(g)) vertices"),
    )
    (style.scale > 0 && style.margin >= 0 && style.radius >= 0) ||
        throw(ArgumentError("scale must be positive, margin and radius non-negative"))
    frame = _svg_frame(positions, style.scale, style.margin)
    _svg_header(io, frame)
    _svg_edges(io, g, positions, frame, style.stroke)
    _svg_vertices(io, positions, frame, style)
    println(io, "</svg>")
    return nothing
end

# Map from drawing coordinates to SVG coordinates: shift to the margin, scale, and
# flip y. `width`/`height` are the size of the whole image.
struct _SvgFrame
    xmin::Float64
    ymax::Float64
    scale::Float64
    margin::Float64
    width::Float64
    height::Float64
end

function _svg_frame(positions::AbstractVector, scale::Real, margin::Real)
    isempty(positions) && return _SvgFrame(0, 0, scale, margin, 2margin, 2margin)
    xs = Float64[p[1] for p in positions]
    ys = Float64[p[2] for p in positions]
    all(isfinite, xs) && all(isfinite, ys) ||
        throw(ArgumentError("positions must be finite numbers"))
    xmin, xmax = extrema(xs)
    ymin, ymax = extrema(ys)
    width = (xmax - xmin) * scale + 2margin
    height = (ymax - ymin) * scale + 2margin
    return _SvgFrame(xmin, ymax, scale, margin, width, height)
end

_svg_x(f::_SvgFrame, p) = (p[1] - f.xmin) * f.scale + f.margin
_svg_y(f::_SvgFrame, p) = (f.ymax - p[2]) * f.scale + f.margin

# Short decimal text: integers without a fractional part, others to 3 places.
function _svg_num(x::Real)
    r = round(x; digits = 3)
    # Whole numbers print without ".0"; beyond 2^53 a Float64 has no fractional
    # part anyway, and `Int` could not hold it.
    return isinteger(r) && abs(r) <= 2.0^53 ? string(Int(r)) : string(r)
end

function _svg_header(io::IO, f::_SvgFrame)
    w, h = _svg_num(f.width), _svg_num(f.height)
    println(io, """<?xml version="1.0" encoding="UTF-8"?>""")
    println(
        io,
        """<svg xmlns="http://www.w3.org/2000/svg" width="$w" height="$h" viewBox="0 0 $w $h">""",
    )
    return nothing
end

function _svg_edges(io::IO, g::AbstractGraph, positions, f::_SvgFrame, stroke)
    println(io, """<g stroke="$(_svg_escape(stroke))" stroke-width="1">""")
    for e in edges(g)
        p, q = positions[src(e)], positions[dst(e)]
        x1, y1 = _svg_num(_svg_x(f, p)), _svg_num(_svg_y(f, p))
        x2, y2 = _svg_num(_svg_x(f, q)), _svg_num(_svg_y(f, q))
        println(io, """<line x1="$x1" y1="$y1" x2="$x2" y2="$y2"/>""")
    end
    println(io, "</g>")
    return nothing
end

function _svg_vertices(io::IO, positions, f::_SvgFrame, style::_SvgStyle)
    radius, fill = style.radius, style.fill
    r = _svg_num(radius)
    println(io, """<g fill="$(_svg_escape(fill))" font-size="10">""")
    for (v, p) in enumerate(positions)
        x, y = _svg_x(f, p), _svg_y(f, p)
        radius > 0 &&
            println(io, """<circle cx="$(_svg_num(x))" cy="$(_svg_num(y))" r="$r"/>""")
        style.labels || continue
        lx, ly = _svg_num(x + radius + 1), _svg_num(y - radius - 1)
        println(io, """<text x="$lx" y="$ly">$v</text>""")
    end
    println(io, "</g>")
    return nothing
end

# Attribute values come from the caller; escape the characters XML reserves.
function _svg_escape(s::AbstractString)
    return replace(s, '&' => "&amp;", '<' => "&lt;", '>' => "&gt;", '"' => "&quot;")
end
