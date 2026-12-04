# Kuratowski subgraphs: certificates of non-planarity.

# Suppress the degree-2 vertices of the certificate; the result must be K5 or K3,3
# on the branch vertices, each pair joined by at most one path.
function branch_graph(k::KuratowskiSubgraph)
    h = SimpleGraph(maximum(max(src(e), dst(e)) for e in k.edges))
    foreach(e -> add_edge!(h, e), k.edges)
    branch = Set(k.branch_vertices)
    pairs = Tuple{Int,Int}[]
    for b in k.branch_vertices, w in neighbors(h, b)
        prev, cur = b, w
        while !(cur in branch)
            @assert degree(h, cur) == 2
            nxt = only(x for x in neighbors(h, cur) if x != prev)
            prev, cur = cur, nxt
        end
        b < cur && push!(pairs, (b, cur))
    end
    return h, pairs
end

function check_kuratowski(g, k::KuratowskiSubgraph; minimal = true)
    @test all(e -> has_edge(g, e), k.edges)
    @test allunique(k.edges)
    h, pairs = branch_graph(k)
    @test all(v -> degree(h, v) in (0, 2) || v in k.branch_vertices, vertices(h))
    @test allunique(pairs)
    bv = k.branch_vertices
    if k.kind == :K5
        @test length(bv) == 5 && length(pairs) == 10
    else
        @test k.kind == :K33 && length(bv) == 6 && length(pairs) == 9
        # Complete bipartite: the side of a branch vertex is its non-neighbours.
        side =
            Set([bv[1]; [b for b in bv if !((bv[1], b) in pairs || (b, bv[1]) in pairs)]])
        @test length(side) == 3
        @test all(((a, b),) -> (a in side) != (b in side), pairs)
    end
    @test !is_planar_linear(h)
    minimal || return nothing
    for e in k.edges
        rem_edge!(h, e)
        @test is_planar_linear(h)
        add_edge!(h, e)
    end
    return nothing
end

function subdivided(base::SimpleGraph, length_of_path::Int)
    g = SimpleGraph(nv(base))
    for e in edges(base)
        prev = src(e)
        for _ = 1:(length_of_path-1)
            add_vertex!(g)
            add_edge!(g, prev, nv(g))
            prev = nv(g)
        end
        add_edge!(g, prev, dst(e))
    end
    return g
end

function plus_random_edges(g::SimpleGraph, count::Int, rng)
    g = copy(g)
    while count > 0
        u, v = rand(rng, 1:nv(g)), rand(rng, 1:nv(g))
        (u == v || has_edge(g, u, v)) && continue
        add_edge!(g, u, v)
        count -= 1
    end
    return g
end

@testset "kuratowski_subgraph" begin
    @testset "planar graphs" begin
        @test kuratowski_subgraph(planar_grid(5, 5)) === nothing
        @test kuratowski_subgraph(random_triangulation(100; rng = Xoshiro(1)).graph) ===
              nothing
        @test kuratowski_subgraph(SimpleGraph(0)) === nothing
    end

    @testset "the two obstructions" begin
        k = kuratowski_subgraph(complete_graph(5))
        @test k.kind == :K5 && length(k.edges) == 10 && k.branch_vertices == 1:5
        check_kuratowski(complete_graph(5), k)
        k = kuratowski_subgraph(complete_bipartite_graph(3, 3))
        @test k.kind == :K33 && length(k.edges) == 9
        check_kuratowski(complete_bipartite_graph(3, 3), k)
        @test sprint(show, k) == "KuratowskiSubgraph(:K33, 9 edges)"
        for name in (:petersen, :heawood, :desargues)
            g = smallgraph(name)
            check_kuratowski(g, kuratowski_subgraph(g))
        end
        g = complete_graph(7)
        check_kuratowski(g, kuratowski_subgraph(g))
    end

    @testset "subdivisions" begin
        for (base, kind) in
            ((complete_graph(5), :K5), (complete_bipartite_graph(3, 3), :K33))
            g = subdivided(base, 50)
            k = kuratowski_subgraph(g)
            @test k.kind == kind && length(k.edges) == ne(g)
            check_kuratowski(g, k; minimal = false)
        end
        g = subdivided(complete_graph(5), 2_000)       # long chains: smoothed away
        @test length(kuratowski_subgraph(g).edges) == ne(g)
    end

    @testset "random non-planar graphs" begin
        rng = Xoshiro(5)
        for n in (12, 40, 150), extra in (1, 3)
            g = plus_random_edges(random_triangulation(n; rng).graph, extra, rng)
            check_kuratowski(g, kuratowski_subgraph(g))
        end
        for n in (8, 10), _ = 1:5
            g = erdos_renyi(n, 0.7; rng)
            k = kuratowski_subgraph(g)
            k === nothing ? (@test is_planar_linear(g)) : check_kuratowski(g, k)
        end
    end

    @testset "grid with crossing diagonals" begin
        s = 20
        g = copy(planar_grid(s, s).graph)
        add_edge!(g, 1, s^2)
        add_edge!(g, s, s^2 - s + 1)
        k = kuratowski_subgraph(g)
        check_kuratowski(g, k)
    end

    @testset "PlanarGraph input and vertex type" begin
        g = SimpleGraph{Int32}(complete_bipartite_graph(3, 3))
        k = kuratowski_subgraph(g)
        @test k isa KuratowskiSubgraph{Int32}
        @test kuratowski_subgraph(planar_wheel(5)) === nothing
        k5 = PlanarGraph([[w for w = 1:5 if w != v] for v = 1:5])   # rotation not planar
        @test kuratowski_subgraph(k5).kind == :K5
    end
end
