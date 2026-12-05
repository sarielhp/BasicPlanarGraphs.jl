module BasicPlanarGraphs

using Graphs:
    Graphs,
    AbstractGraph,
    SimpleGraph,
    degree,
    dst,
    edges,
    has_edge,
    ne,
    neighbors,
    nv,
    src,
    vertices
import Graphs: is_planar
using Random: Random

export PlanarGraph, planar_graph
export faces, nfaces, dual, is_planar_embedding, neighbor_order, rotation
export delete_edge!, contract_edge!, add_edge_in_face!
export triangulate, separator, cycle_separator, cycle_sides
export separator_partition, SeparatorPartition, r_division, RDivision
export separator_hierarchy, SeparatorHierarchy, HierarchyNode, child_containing
export IncidenceEdge, SimplifiedEmbedding, simplify_embedding, simplify_embedding_sparse
export planar_path, planar_cycle, planar_grid, planar_wheel, random_triangulation
export write_planar_graph, read_planar_graph, write_graph, read_graph
export is_planar, is_planar_linear, planar_embedding
export five_coloring, is_proper_coloring
export grid_drawing, GridDrawing, write_svg, embedding_from_positions
export planar_blocks, BlockDecomposition, kuratowski_subgraph, KuratowskiSubgraph
export pmfg

# Public API that is not exported: these names are generic enough to clash with
# other packages, so callers write `BasicPlanarGraphs.width(d)` or import them
# explicitly. `public` is Julia 1.11+ syntax, hence the guard for 1.10.
@static if VERSION >= v"1.11.0-DEV.469"
    eval(Meta.parse("public coordinates, width, height"))
end

include("embedded.jl")
include("planar_graph.jl")
include("edits.jl")
include("triangulate.jl")
include("separator.jl")
include("separator_partition.jl")
include("separator_hierarchy.jl")
include("simplify_embedding.jl")
include("r_division.jl")
include("cycle_separator.jl")
include("cycle_walk.jl")
include("generators.jl")
include("graph_io.jl")
include("planarity.jl")
include("grid_drawing.jl")
include("coloring.jl")
include("blocks.jl")
include("kuratowski.jl")
include("positions.jl")
include("svg.jl")
include("pmfg.jl")

end
