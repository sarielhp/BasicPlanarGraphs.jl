# Biconnected components that keep the embedding.

# Whether `sub` appears in `full` in the same cyclic order (as a subsequence of
# some rotation of `full`).
function cyclic_subsequence(sub, full)
    length(sub) <= 1 && return true
    start = findfirst(==(sub[1]), full)
    rotated = circshift(full, 1 - start)
    positions = [findfirst(==(x), rotated) for x in sub]
    return issorted(positions)
end

function check_blocks(g::PlanarGraph)
    d = planar_blocks(g)
    # The same edge partition as Graphs.jl, in original vertex numbers.
    mine = Set(
        Set(minmax(map[src(e)], map[dst(e)]) for e in edges(b)) for
        (b, map) in zip(d.blocks, d.vertex_maps)
    )
    theirs = Set(Set(minmax(src(e), dst(e)) for e in c) for c in biconnected_components(g))
    @test mine == theirs
    @test d.cut_vertices == sort(articulation(g))
    @test d.isolated == [v for v in vertices(g) if degree(g, v) == 0]
    for (b, map) in zip(d.blocks, d.vertex_maps)
        @test is_planar_embedding(b) == true
        for i in vertices(b)
            local_rotation = [map[w] for w in rotation(b)[i]]
            @test cyclic_subsequence(local_rotation, rotation(g)[map[i]])
        end
    end
    return d
end

@testset "planar_blocks" begin
    @testset "small graphs" begin
        g = planar_graph([[2, 3], [3, 1], [1, 2, 4], [3]])
        d = check_blocks(g)
        @test length(d.blocks) == 2
        @test d.cut_vertices == [3]
        @test sprint(show, d) == "BlockDecomposition(2 blocks, 1 cut vertices)"
        d = check_blocks(planar_wheel(6))
        @test length(d.blocks) == 1 && d.blocks[1] == planar_wheel(6)
        d = planar_blocks(SimpleGraph(3))
        @test isempty(d.blocks) && d.isolated == [1, 2, 3]
        check_blocks(disjoint_union(planar_cycle(5), planar_wheel(4), planar_path(4)))
    end

    @testset "random sparse planar graphs" begin
        rng = Xoshiro(11)
        for n in (10, 40, 200), p in (0.3, 0.6, 0.8)
            check_blocks(thin_out(random_triangulation(n; rng), p, rng))
        end
    end

    @testset "deep DFS" begin
        d = planar_blocks(path_graph(1_000_000))
        @test length(d.blocks) == 999_999
        @test length(d.cut_vertices) == 999_998
    end

    @testset "SimpleGraph input" begin
        @test length(planar_blocks(smallgraph(:dodecahedral)).blocks) == 1
        @test_throws ArgumentError planar_blocks(complete_graph(5))
    end
end
