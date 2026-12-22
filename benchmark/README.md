# Benchmarks

How the time and the allocations of the cut evolve between changes, on the real-world
models of `test/data` (nothing to download).

```sh
julia -t 1 --project=benchmark benchmark/benchmarks.jl <label> [reps=5] [budget=60] [cases=a,b]
julia benchmark/compare.jl <old label> <new label>
```

`benchmark/Project.toml` lists the dependencies; `dev` this checkout of STLCutters into it.
Each run writes `results/<label>.tsv`: a header line (date, commit, Julia version, threads,
CPU) and one line per case and stage with the minimum time and the minimum allocated bytes
over `reps` runs after a warm-up (fewer, at least one, once the runs of a stage add up to
`budget` seconds: the last column says how many). The results are committed: they are the history.

| stage | what |
|---|---|
| `load` | `STLGeometry(file)`: read, merge nodes, build the surface model |
| `candidates` | `compute_cell_to_facets`: STL facets near each background cell |
| `surface_setup` | planes of the surface and the surface as a polyhedron, once per cut |
| `cell_cuts` | the polyhedra of every cut cell (inside, outside, surface): clipping and convex decomposition |
| `cell_meshes` | sub-cells, surface pieces, cut background facets and labels from those polyhedra |
| `subtriangulate` | everything after the candidates: the three pieces above, the assembly of the arrays and the propagation of in/out |
| `cut` | `cut(STLCutter(), bgmodel, geo)`: everything after loading |

The three pieces are called from `benchmarks.jl` the way `subtriangulate` calls them, with
internal functions: when the kernel changes, they change with it (and the comparison of a
piece across that change is only as meaningful as the piece is the same). `cell_cuts` keeps
the polyhedra of every cell (they are the input of `cell_meshes`), which the cut does not:
on the heavier cases the garbage collector works more and the two pieces add up to somewhat
more than `subtriangulate`. For a finer
split (every step of the cell kernel, the phases of `split`) there are the wall-clock
breakdowns of `optimisations/00_baseline/`.

Cases: a geometry of `test/data`, the number of cells along the longest side of its bounding
box enlarged by 20 % per side, and the kind of background (`:hex` Cartesian, `:tet`
simplexified). All but one have a background that resolves the geometry (2 to 23 STL facets
per cut cell on average); `bunny_80` (18 on average, up to 88) is the slow regime, with many
facets per cell. Coarser than that the cell cut needs minutes and tens of GiB (see
`test/Thingi10K/README.md`): not a benchmark for every change.

Rules for a result worth keeping: one thread unless the label says otherwise (and then the
same count in both runs compared); quiet machine; same machine for both sides of a
comparison (the CPU is in the header). Two runs of the same code, one after the other, gave
times 3–5 % apart on most stages (2026-12, 56-thread Xeon E5-2680 v4): smaller differences
mean nothing. The allocated bytes were identical in both and are the sharper signal.
