# The algorithm is linear, so quadrupling the number of vertices must not blow
# the running time up. Generous factors keep this stable on loaded machines.

measure(g) = fastest(separator, g)

@testset "linear scaling" begin
    small = planar_grid(60, 60; diagonals = true)
    large = planar_grid(120, 120; diagonals = true)

    t_small = measure(small)
    t_large = measure(large)

    # n grows by 4: allow a factor of 30 before calling it superlinear.
    @test t_large <= 30 * t_small + 0.05

    _, _, c_small = separator(small)
    _, _, c_large = separator(large)
    @test length(c_large) <= 4 * length(c_small)
    @test length(c_large) <= 2 * sqrt(2 * nv(large)) + 1

    tri_small = random_triangulation(2000; rng = MersenneTwister(11))
    tri_large = random_triangulation(8000; rng = MersenneTwister(11))
    t_small = measure(tri_small)
    t_large = measure(tri_large)
    @test t_large <= 30 * t_small + 0.05

    # One huge face used to make the cycle separator quadratic (a ladder has a
    # single outer face of length n) and triangulate as well. A 16-fold size would
    # cost 256 times as much if quadratic and about 16 times if linear; allow 80.
    ladder_small = planar_grid(2, 5_000)
    ladder_large = planar_grid(2, 80_000)
    for f in (cycle_separator, triangulate)
        @test fastest(f, ladder_large) <= 80 * fastest(f, ladder_small) + 0.05
    end

    # Many components used to make the drawing and the planarity test quadratic:
    # each component cost a pass over all the vertices.
    isolated_small = SimpleGraph(20_000)
    isolated_large = SimpleGraph(320_000)
    for f in (grid_drawing, planar_embedding)
        @test fastest(f, isolated_large) <= 80 * fastest(f, isolated_small) + 0.05
    end

    # High-degree vertices whose rotation is not in label order used to be
    # quadratic: building the graph inserted into the middle of sorted lists
    # (PlanarGraph from rotations, dual, planar_blocks, read_graph, contraction),
    # and a face walk scanned the whole rotation of the centre at every visit.
    shifted(n) = (r = rotation(planar_wheel(n)); r[1] = circshift(r[1], n ÷ 2); r)
    small, large = shifted(8_000), shifted(128_000)
    @test fastest(PlanarGraph, large) <= 80 * fastest(PlanarGraph, small) + 0.05
    for f in (planar_blocks, dual)
        @test fastest(f, PlanarGraph(large)) <= 80 * fastest(f, PlanarGraph(small)) + 0.05
    end
    contract(r) = contract_edge!(PlanarGraph(r), 1, r[1][1])
    @test fastest(contract, large) <= 80 * fastest(contract, small) + 0.05
    star(n) = vcat([collect(2:n)], [[1] for _ = 2:n])
    leaves(r) = add_edge_in_face!(PlanarGraph(r), 2, 3)
    @test fastest(leaves, star(128_000)) <= 80 * fastest(leaves, star(8_000)) + 0.05

    # A subdivided chain inside the Kuratowski subgraph used to be quadratic in its
    # length (the pieces of a chain were joined by repeated concatenation).
    function subdivided_k5(len)
        g = SimpleGraph(5)
        for e in edges(complete_graph(5))
            prev = src(e)
            for _ = 1:(len-1)
                add_vertex!(g)
                add_edge!(g, prev, nv(g))
                prev = nv(g)
            end
            add_edge!(g, prev, dst(e))
        end
        return g
    end
    k_small, k_large = subdivided_k5(1_000), subdivided_k5(16_000)
    @test fastest(kuratowski_subgraph, k_large; repeats = 2) <=
          80 * fastest(kuratowski_subgraph, k_small; repeats = 2) + 0.05
end
