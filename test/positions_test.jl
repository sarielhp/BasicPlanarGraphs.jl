# Embeddings read off straight-line drawings.

using BasicPlanarGraphs: coordinates

# Same cyclic order, without allowing a reversal (equality of PlanarGraph allows one).
same_cycle(x, y) =
    length(x) == length(y) &&
    (isempty(x) || any(k -> circshift(x, k) == y, 0:(length(x)-1)))

@testset "embedding_from_positions" begin
    @testset "counter-clockwise, y up" begin
        star = SimpleGraph(4)
        foreach(w -> add_edge!(star, 1, w), 2:4)
        e = embedding_from_positions(star, [(0, 0), (1, 0), (0, 1), (-1, -1)])
        @test same_cycle(rotation(e)[1], [2, 3, 4])
        @test !same_cycle(rotation(e)[1], [4, 3, 2])
        for diagonals in (false, true)
            g = planar_grid(3, 4; diagonals)
            pos = [(c, -r) for r = 1:3 for c = 1:4]       # rows grow downwards
            e = embedding_from_positions(g, pos)
            @test all(same_cycle(rotation(g)[v], rotation(e)[v]) for v in vertices(g))
        end
    end

    @testset "round trip through grid_drawing" begin
        for g in (
            random_triangulation(300; rng = Xoshiro(3)),
            planar_grid(6, 7),
            planar_embedding(smallgraph(:dodecahedral)),
        )
            d = grid_drawing(g)
            e = embedding_from_positions(g.graph, coordinates(d))
            @test e == g
            @test embedding_from_positions(g, d) == g
            # A drawing fixes the orientation globally: every rotation is preserved,
            # or every one is reversed (grid_drawing draws the mirror image).
            hubs = [v for v in vertices(g) if degree(g, v) >= 3]
            kept = [same_cycle(rotation(g)[v], rotation(e)[v]) for v in hubs]
            flipped = [same_cycle(reverse(rotation(g)[v]), rotation(e)[v]) for v in hubs]
            @test all(kept) || all(flipped)
        end
    end

    @testset "number types" begin
        g = cycle_graph(4)
        square = [(0, 0), (1, 0), (1, 1), (0, 1)]
        @test nfaces(embedding_from_positions(g, square)) == 2
        @test nfaces(embedding_from_positions(g, [Float64.(p) for p in square])) == 2
        @test nfaces(embedding_from_positions(g, [p .// 3 for p in square])) == 2
        big = [BigInt(2)^70 .* p for p in square]
        @test nfaces(embedding_from_positions(g, big)) == 2
        # Int32 near its range: the cross products need more than 64 bits.
        m = typemax(Int32)
        star = SimpleGraph(4)
        foreach(w -> add_edge!(star, 1, w), 2:4)
        far = Tuple{Int32,Int32}[(0, 0), (m, m - 1), (m - 1, m), (-m, -m)]
        @test same_cycle(rotation(embedding_from_positions(star, far))[1], [2, 3, 4])
        @test eltype(embedding_from_positions(SimpleGraph{Int32}(star), far)) == Int32
    end

    @testset "drawings that are not embeddings" begin
        # K4 with crossing diagonals: the rotation is not planar.
        @test_throws ArgumentError embedding_from_positions(
            complete_graph(4),
            [(0, 0), (1, 0), (1, 1), (0, 1)],
        )
        e = embedding_from_positions(
            complete_graph(4),
            [(0, 0), (1, 0), (1, 1), (0, 1)];
            check = false,
        )
        @test !is_planar_embedding(e)
        # A bowtie-drawn 4-cycle crosses but its rotation is planar (documented).
        @test nfaces(
            embedding_from_positions(cycle_graph(4), [(0, 0), (1, 1), (1, 0), (0, 1)]),
        ) == 2
    end

    @testset "errors" begin
        g = path_graph(3)
        @test_throws ArgumentError embedding_from_positions(g, [(0, 0), (1, 0)])
        @test_throws ArgumentError embedding_from_positions(g, [(0, 0), (0, 0), (1, 0)])
        @test_throws ArgumentError embedding_from_positions(g, [(0, 0), (NaN, 0), (1, 0)])
        @test_throws ArgumentError embedding_from_positions(g, [(0, 0), (1, 0, 2), (1, 0)])
        tri = complete_graph(3)                      # 1-2 and 1-3 overlap
        @test_throws ArgumentError embedding_from_positions(tri, [(0, 0), (1, 0), (2, 0)])
        # Non-adjacent vertices may share a position.
        @test ne(
            embedding_from_positions(path_graph(4), [(0, 0), (1, 0), (1, 1), (0, 0)]),
        ) == 3
    end
end
