# Credits and sources

The algorithms are from the literature, and each Julia implementation was
written against a published reference implementation. Where a reference's
structure is mirrored — the iterative DFS stacks of the Left-Right test, the
shelling-order bookkeeping of the grid placement — the header of the
corresponding `src/` file names it.

| Algorithm | Source paper | Reference implementation consulted | Its license |
|---|---|---|---|
| Planarity testing and embedding (`src/planarity.jl`) | U. Brandes, *The Left-Right Planarity Test* (2009) | [NetworkX](https://networkx.org) `algorithms/planarity.py`: the iterative formulation of the two DFS passes, the nesting-depth rules and the conflict-stack operations | BSD-3-Clause |
| Straight-line grid drawing (`src/grid_drawing.jl`) | H. de Fraysseix, J. Pach, R. Pollack, *How to draw a planar graph on a grid* (Combinatorica 10, 1990) | [OGDF](https://ogdf.github.io) `src/ogdf/planarlayout/FPPLayout.cpp`: the shelling order over a candidate list, the level-by-level placement and the x-offset pass | GPL-2.0 or GPL-3.0 |
| Planar separator (`src/separator.jl`) | R. J. Lipton, R. E. Tarjan, *A Separator Theorem for Planar Graphs* (SIAM J. Appl. Math. 36(2), 1979) | — | — |
| Cycle separator (`src/cycle_separator.jl`, `src/cycle_walk.jl`) | S. Har-Peled, A. Nayyeri, *A Simple Algorithm for Computing a Cycle Separator* (Comput. Geom. 83, 2019) | [OGDF](https://ogdf.github.io) `src/ogdf/separator/SeparatorHarPeled.cpp`: the dual-tree fundamental cycle, the face levels, the nested level cycles and the ladder | GPL-2.0 or GPL-3.0 |
| Planar maximally filtered graph (`src/pmfg.jl`) | M. Tumminello, T. Aste, T. Di Matteo, R. N. Mantegna, *A tool for filtering information in complex systems* (PNAS 102, 2005); the rejection test is the admissible-face test of G. Demoucron, Y. Malgrange, R. Pertuiset (1964) | — (checked against [Graphs.jl](https://github.com/JuliaGraphs/Graphs.jl) `planar_maximally_filtered_graph`) | BSD-2-Clause |
| `is_planar` (re-exported) | same criterion as above | [Graphs.jl](https://github.com/JuliaGraphs/Graphs.jl) `src/planarity.jl` | BSD-2-Clause |

No source file was copied: the Julia code is an independent implementation, and
the licenses above describe the projects consulted, not the terms under which
this package is distributed (it is MIT, see [LICENSE](https://github.com/sarielhp/BasicPlanarGraphs.jl/blob/main/LICENSE)).

The planarity example [`examples/test_planarity.jl`](https://github.com/sarielhp/BasicPlanarGraphs.jl/blob/main/examples/test_planarity.jl) runs
on the SNAP road networks (J. Leskovec and A. Krevl, *SNAP Datasets*, Stanford
University), which are derived from the US Census Bureau's TIGER/Line files.

The PMFG example [`examples/pmfg_genes.jl`](https://github.com/sarielhp/BasicPlanarGraphs.jl/blob/main/examples/pmfg_genes.jl)
uses the NCBI GEO series GSE2034 (Y. Wang et al., *Gene-expression profiles to
predict distant metastasis of lymph-node-negative primary breast cancer*, Lancet
365, 2005).
