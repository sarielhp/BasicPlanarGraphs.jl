# Planar maximally filtered graph: the fast construction against one planarity test
# per pair (the definition), against Graphs.jl, and its structural guarantees.

# The definition: pairs strongest first, ties by (j, i), each kept when the graph
# stays planar, until 3n - 6 edges. Written independently of the package: a stable
# sort of the pairs, listed by (j, i), on their weights in the input type.
function pmfg_by_tests(w::AbstractMatrix; similarity::Bool = true)
    n = size(w, 1)
    pairs = [(w[i, j], i, j) for j = 2:n for i = 1:(j-1)]
    sort!(pairs; by = first, lt = similarity ? (>) : (<), alg = MergeSort)
    g = SimpleGraph(n)
    target = n <= 2 ? n - 1 : 3n - 6
    for (_, i, j) in pairs
        ne(g) >= target && break
        add_edge!(g, i, j)
        is_planar_linear(g) || rem_edge!(g, i, j)
    end
    return g
end

random_symmetric(rng, n) = (x = rand(rng, n, n); x + x')

# Correlations of samples driven by a few hidden factors: clustered, like real data.
function factor_correlations(rng, n; samples = 40, factors = 4)
    load = randn(rng, n, factors)
    x = load * randn(rng, factors, samples) .+ 0.7 .* randn(rng, n, samples)
    x .-= sum(x; dims = 2) ./ samples
    x ./= sqrt.(sum(abs2, x; dims = 2))
    return x * x'
end

function spanning_tree_edges(w; similarity = true)
    n = size(w, 1)
    pairs = sort!([(similarity ? -w[i, j] : w[i, j], i, j) for j = 2:n for i = 1:(j-1)])
    rep = collect(1:n)
    root(x) = rep[x] == x ? x : (rep[x] = root(rep[x]))
    tree = Set{Tuple{Int,Int}}()
    for (_, i, j) in pairs
        a, b = root(i), root(j)
        a == b && continue
        rep[a] = b
        push!(tree, (i, j))
    end
    return tree
end

@testset "pmfg" begin
    @testset "equals one planarity test per pair" begin
        rng = Xoshiro(7)
        for n in (4, 5, 6, 9, 17, 40, 80), similarity in (true, false)
            w = random_symmetric(rng, n)
            @test pmfg(w; similarity).graph == pmfg_by_tests(w; similarity)
        end
        for (n, seed) in ((60, 1), (120, 2), (150, 3))
            w = factor_correlations(Xoshiro(seed), n)
            @test pmfg(w).graph == pmfg_by_tests(w)
        end
    end

    @testset "ties follow the documented order" begin
        rng = Xoshiro(3)
        for n in (8, 25, 50)
            w = Float64.(rand(rng, 1:3, n, n))
            w = w + w'
            @test pmfg(w).graph == pmfg_by_tests(w)
            @test pmfg(w; similarity = false).graph == pmfg_by_tests(w; similarity = false)
        end
        @test pmfg(ones(30, 30)).graph == pmfg_by_tests(ones(30, 30))
        # -0.0 and 0.0 are equal weights, so they tie.
        z = fill(-0.0, 5, 5)
        z[4, 5] = z[5, 4] = 0.0
        @test pmfg(z).graph == pmfg_by_tests(z)
        @test has_edge(pmfg(z), 3, 5) && !has_edge(pmfg(z), 4, 5)
    end

    @testset "weights are compared in their own type" begin
        # Distinct weights that are equal as Float64.
        huge = fill(2^60, 5, 5)
        huge[4, 5] = huge[5, 4] = 2^60 + 1
        @test has_edge(pmfg(huge), 4, 5)
        @test pmfg(huge).graph == pmfg_by_tests(huge)
        top = fill(typemax(Int), 5, 5)
        top[4, 5] = top[5, 4] = typemax(Int) - 1
        @test has_edge(pmfg(top; similarity = false), 4, 5)
        q = fill(big(1) // 3, 5, 5)
        q[4, 5] = q[5, 4] = big(1) // 3 + 1 // big(10)^30
        @test has_edge(pmfg(q), 4, 5)
        @test pmfg(q).graph == pmfg_by_tests(q)
    end

    @testset "agrees with Graphs.jl" begin
        w = factor_correlations(Xoshiro(11), 45)
        reference = Graphs.planar_maximally_filtered_graph(complete_graph(45), 1 .- w)
        @test pmfg(w).graph == reference
        @test pmfg(1 .- w; similarity = false).graph == reference
    end

    @testset "structure" begin
        w = factor_correlations(Xoshiro(5), 200)
        g = pmfg(w)
        @test g isa PlanarGraph{Int}
        @test nv(g) == 200 && ne(g) == 3 * 200 - 6
        @test is_planar_embedding(g)
        @test all(((i, j),) -> has_edge(g, i, j), spanning_tree_edges(w))
        @test all(
            ((i, j),) -> has_edge(g, i, j),
            spanning_tree_edges(-w; similarity = false),
        )
        @test pmfg(w) == g                                  # deterministic
        @test pmfg(Float32.(w)) isa PlanarGraph{Int}
        @test pmfg(round.(Int, 100 .* w)) isa PlanarGraph{Int}
    end

    @testset "small inputs" begin
        @test nv(pmfg(zeros(0, 0))) == 0
        @test nv(pmfg(zeros(1, 1))) == 1 && ne(pmfg(zeros(1, 1))) == 0
        @test ne(pmfg([0 1; 1 0])) == 1
        @test ne(pmfg(random_symmetric(Xoshiro(1), 3))) == 3
        @test ne(pmfg(random_symmetric(Xoshiro(1), 4))) == 6
        @test pmfg([5 1; 1 7]) == pmfg([0 1; 1 0])          # the diagonal is ignored
    end

    @testset "rejected input" begin
        @test_throws ArgumentError pmfg(zeros(2, 3))
        @test_throws ArgumentError pmfg([0.0 1.0; 2.0 0.0])
        @test_throws ArgumentError pmfg([0.0 NaN; NaN 0.0])
        @test_throws ArgumentError pmfg([0.0 Inf; Inf 0.0])
        @test_throws ArgumentError pmfg([0.0 1.0; 1.0 + eps() 0.0])   # symmetry is exact
    end
end
