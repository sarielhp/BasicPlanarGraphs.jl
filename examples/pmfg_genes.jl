#!/usr/bin/env julia
# ==============================================================================
#  examples/pmfg_genes.jl
#
#  The planar maximally filtered graph (PMFG) of gene expression correlations.
#
#  The data is the GEO series GSE2034 (Wang et al., Lancet 2005): Affymetrix
#  HG-U133A expression of 22,283 probes in 286 breast tumours, published by NCBI
#  as a "series matrix" text file. For each requested size n the program takes
#  the n probes of largest variance (of the log2 expression), computes their
#  Pearson correlation matrix, and builds its PMFG with `pmfg`. Up to `--check`
#  genes it also builds the PMFG by its definition, one planarity test per pair,
#  and checks that the two graphs are the same.
#
#  What the program does, in order:
#
#    1. download `<series>_series_matrix.txt.gz` into the cache, once, and gunzip
#       it with the system `gzip`;
#    2. read the expression table (rows with a missing value are skipped);
#    3. for each size: select the genes, correlate, run `pmfg`, verify the
#       result (a planar embedding with 3n - 6 edges), and compare with the
#       definition when the size allows;
#    4. print one table with the running times.
#
#  Usage:
#      julia --project=. examples/pmfg_genes.jl
#      julia --project=. examples/pmfg_genes.jl --sizes 500,4000 --check 500
#      julia --project=. examples/pmfg_genes.jl --synthetic 60      # offline
#      julia --project=. examples/pmfg_genes.jl --help
#
#  Cache: by default $TMPDIR/<user>/BasicPlanarGraphs; nothing outside it is
#  written. `--synthetic N` replaces the download by N random variables with a
#  few hidden factors, which is what the quality gate runs.
# ==============================================================================

using Graphs, BasicPlanarGraphs
using Printf: @printf, @sprintf
using Random: Xoshiro

const SERIES_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE2nnn/GSE2034/matrix/GSE2034_series_matrix.txt.gz"

default_cache() = joinpath(tempdir(), get(ENV, "USER", "user"), "BasicPlanarGraphs")

mutable struct Options
    cache::String
    sizes::Vector{Int}
    check::Int
    synthetic::Int   # > 0: that many synthetic variables, no download
end

function usage(io::IO = stdout)
    print(
        io,
        """
        PMFG of gene expression correlations (GEO series GSE2034).

          --cache DIR      where the download lives (default $(default_cache()))
          --sizes LIST     comma separated gene counts (default 300,1000,2000)
          --check N        compare with one planarity test per pair up to N genes
                           (default 1000; the definition takes about 80 s at 1000)
          --synthetic N    N synthetic variables instead of the download (offline)
          --help           this text
        """,
    )
    return nothing
end

function set_option!(opts::Options, flag::AbstractString, value::AbstractString)
    if flag == "--cache"
        opts.cache = value
    elseif flag == "--sizes"
        opts.sizes = [parse(Int, s) for s in split(value, ",") if !isempty(s)]
    elseif flag == "--check"
        opts.check = parse(Int, value)
    elseif flag == "--synthetic"
        opts.synthetic = parse(Int, value)
    else
        error("unknown option $flag (try --help)")
    end
    return opts
end

function parse_options(args)
    opts = Options(default_cache(), [300, 1000, 2000], 1000, 0)
    i = 1
    while i <= length(args)
        if args[i] in ("--help", "-h")
            usage()
            exit(0)
        end
        i == length(args) && error("$(args[i]) needs a value")
        set_option!(opts, args[i], args[i+1])
        i += 2
    end
    opts.synthetic > 0 && (opts.sizes = [opts.synthetic])
    return opts
end

# --- data ----------------------------------------------------------------------

"""Download `url` to `path` unless it is there, and gunzip it; returns the text file."""
function fetch_series(url::AbstractString, cache::AbstractString)
    gz = joinpath(cache, basename(url))
    txt = replace(gz, r"\.gz$" => "")
    isfile(txt) && return txt
    mkpath(cache)
    isfile(gz) || (println("downloading ", url); download(url, gz))
    Sys.which("gzip") === nothing && error("`gzip` is needed to expand $gz")
    open(io -> run(pipeline(`gzip -dc $gz`, stdout = io)), txt, "w")
    return txt
end

"""The expression table of a GEO series matrix file: one row per probe."""
function read_series(path::AbstractString)
    rows = Vector{Vector{Float64}}()
    inside = false
    for line in eachline(path)
        if startswith(line, "!series_matrix_table_")
            inside = endswith(line, "begin")
            continue
        end
        (inside && !startswith(line, "\"ID_REF\"")) || continue
        values = tryparse.(Float64, split(line, '\t')[2:end])
        any(isnothing, values) && continue
        push!(rows, [log2(max(x, 1.0)) for x in values])
    end
    isempty(rows) && error("no expression table in $path")
    return permutedims(reduce(hcat, rows))
end

"""Random data: `n` variables driven by a few hidden factors, so they cluster."""
function synthetic_series(n::Int; samples = 80, factors = 5)
    rng = Xoshiro(2034)
    return randn(rng, n, factors) * randn(rng, factors, samples) .+ randn(rng, n, samples)
end

"""Pearson correlation of the `n` rows of `x` with the largest variance."""
function top_correlations(x::Matrix{Float64}, n::Int)
    centred = x .- sum(x; dims = 2) ./ size(x, 2)
    spread = vec(sum(abs2, centred; dims = 2))
    rows = centred[partialsortperm(spread, 1:n; rev = true), :]
    rows ./= sqrt.(sum(abs2, rows; dims = 2))
    c = rows * rows'
    return (c + c') ./ 2          # exactly symmetric
end

# --- the PMFG by its definition -------------------------------------------------

"""One planarity test per pair, strongest first: the definition of the PMFG."""
function pmfg_by_definition(c::Matrix{Float64})
    n = size(c, 1)
    pairs = sort!([(-c[i, j], j, i) for j = 2:n for i = 1:(j-1)])
    g = SimpleGraph(n)
    for (_, j, i) in pairs
        ne(g) == 3n - 6 && break
        add_edge!(g, i, j)
        is_planar_linear(g) || rem_edge!(g, i, j)
    end
    return g
end

# --- the run --------------------------------------------------------------------

function run_size(x::Matrix{Float64}, n::Int, opts::Options)
    n <= size(x, 1) || error("only $(size(x, 1)) genes are available, $n requested")
    c = top_correlations(x, n)
    t = @elapsed g = pmfg(c)
    valid = ne(g) == 3n - 6 && is_planar_embedding(g)
    same = missing
    t_def = NaN
    if n <= opts.check
        t_def = @elapsed reference = pmfg_by_definition(c)
        same = reference == g.graph
    end
    return (; n, edges = ne(g), t, valid, same, t_def)
end

function print_table(rows)
    println()
    @printf(
        "%7s %8s %10s %7s %14s %10s\n",
        "genes",
        "edges",
        "pmfg",
        "valid",
        "definition",
        "same"
    )
    for r in rows
        def = isnan(r.t_def) ? "-" : @sprintf("%.2f s", r.t_def)
        same = ismissing(r.same) ? "-" : string(r.same)
        @printf("%7d %8d %8.2f s %7s %14s %10s\n", r.n, r.edges, r.t, r.valid, def, same)
    end
    return nothing
end

function main(args)
    opts = parse_options(args)
    x =
        opts.synthetic > 0 ? synthetic_series(opts.synthetic) :
        read_series(fetch_series(SERIES_URL, opts.cache))
    println(size(x, 1), " variables, ", size(x, 2), " samples")
    pmfg(top_correlations(x, min(20, size(x, 1))))           # compile outside the timing
    rows = [run_size(x, n, opts) for n in opts.sizes]
    print_table(rows)
    all(r -> r.valid && r.same !== false, rows) || exit(1)
    return nothing
end

main(ARGS)
