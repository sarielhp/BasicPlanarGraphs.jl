# SVG output of straight-line drawings.

svg_of(args...; kwargs...) = sprint(io -> write_svg(io, args...; kwargs...))
count_tag(svg, tag) = count(line -> occursin("<$tag ", line), split(svg, '\n'))

@testset "write_svg" begin
    @testset "structure" begin
        g = planar_wheel(6)
        svg = svg_of(g; labels = true)
        @test startswith(svg, "<?xml")
        @test occursin("<svg xmlns=\"http://www.w3.org/2000/svg\"", svg)
        @test endswith(svg, "</svg>\n")
        @test count_tag(svg, "line") == ne(g)
        @test count_tag(svg, "circle") == nv(g)
        @test count_tag(svg, "text") == nv(g)
        @test count_tag(svg_of(g; radius = 0), "circle") == 0
        @test count_tag(svg_of(g), "text") == 0
        @test count_tag(svg_of(planar_grid(4, 5).graph), "line") == ne(planar_grid(4, 5))
    end

    @testset "coordinates and y flip" begin
        g = path_graph(2)
        svg = svg_of(g, [(0, 0), (2, 1)]; scale = 10, margin = 5)
        @test occursin("width=\"30\" height=\"20\"", svg)
        # (0, 0) is the bottom-left corner, (2, 1) the top-right one.
        @test occursin("<line x1=\"5\" y1=\"15\" x2=\"25\" y2=\"5\"/>", svg)
        @test occursin("<circle cx=\"5\" cy=\"15\" r=\"3\"/>", svg)
        svg = svg_of(g, [(0.5, 0.25), (1.0, 0.0)]; scale = 3, margin = 0)
        @test occursin("<line x1=\"0\" y1=\"0\" x2=\"1.5\" y2=\"0.75\"/>", svg)
    end

    @testset "file output, colours, empty graph" begin
        mktempdir() do dir
            path = joinpath(dir, "wheel.svg")
            @test write_svg(path, planar_wheel(5)) === nothing
            @test read(path, String) == svg_of(planar_wheel(5))
            # A failed call leaves the existing file as it was, and creates no file.
            @test_throws ArgumentError write_svg(path, complete_graph(5))
            @test read(path, String) == svg_of(planar_wheel(5))
            missing_path = joinpath(dir, "never.svg")
            @test_throws ArgumentError write_svg(missing_path, path_graph(3), [(0, 0)])
            @test !isfile(missing_path)
        end
        svg = svg_of(path_graph(2), [(0, 0), (1, 0)]; stroke = "a\"b<c", fill = "red")
        @test occursin("stroke=\"a&quot;b&lt;c\"", svg) && occursin("fill=\"red\"", svg)
        @test count_tag(svg_of(SimpleGraph(0), Tuple{Int,Int}[]), "line") == 0
        # A GridDrawing serves as positions; huge finite coordinates still print.
        d = grid_drawing(planar_wheel(5))
        @test svg_of(planar_wheel(5), d) == svg_of(planar_wheel(5))
        @test occursin("e20", svg_of(path_graph(2), [(0, 0), (1e19, 0)]))
    end

    @testset "errors" begin
        g = path_graph(3)
        @test_throws ArgumentError svg_of(g, [(0, 0), (1, 0)])
        @test_throws ArgumentError svg_of(g, [(0, 0), (1, 0), (2, 0)]; scale = 0)
        @test_throws ArgumentError svg_of(g, [(0, 0), (1, 0), (2, 0)]; radius = -1)
        @test_throws ArgumentError svg_of(g, [(0, 0), (Inf, 0), (2, 0)])
        @test_throws ArgumentError svg_of(complete_graph(5))
        @test_throws MethodError svg_of(DiGraph(3))
    end
end
