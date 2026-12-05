using Aqua
using Graphs
using BasicPlanarGraphs
using Random
using Test

include("helpers.jl")

@testset "BasicPlanarGraphs" begin
    include("embedding_test.jl")
    include("triangulate_test.jl")
    include("generators_test.jl")
    include("separator_test.jl")
    include("separator_partition_test.jl")
    include("separator_hierarchy_test.jl")
    include("simplify_embedding_test.jl")
    include("cycle_separator_test.jl")
    include("scaling_test.jl")
    include("graph_io_test.jl")
    include("planarity_test.jl")
    include("drawing_test.jl")
    include("coloring_test.jl")
    include("edits_test.jl")
    include("r_division_test.jl")
    include("blocks_test.jl")
    include("kuratowski_test.jl")
    include("positions_test.jl")
    include("svg_test.jl")
    include("pmfg_test.jl")

    @testset "Aqua" begin
        Aqua.test_all(BasicPlanarGraphs)
    end
end
