# Thingi10K battery

Cuts real-world models of the Thingi10K dataset (Zhou & Jacobson 2016) and compares every
cut with a recorded reference, in the spirit of the batch test of Badia, Martorell &
Verdugo (JCP 2022, §4.3). **It is not run at every change** (about 5 hours of CPU): that is what
`../GeometriesTests.jl` is for, ten geometries of `test/data` on backgrounds that resolve
them, checked the same way in every test run. The battery is for milestones (before a
release, after a change to the cell kernel that is meant to keep the result): a refactor
must reproduce `reference.tsv` bit for bit; a deliberate change of behaviour shows up as a
diff of that file.

| file | role |
|---|---|
| `download.jl` | fetch the valid models (closed, manifold, no self-intersections) from the HuggingFace mirror |
| `../Battery.jl` | `run_job` (one cut + checks), `read_results`, `test_against_reference`; shared with `../GeometriesTests.jl` |
| `Jobs.jl` | where the models are, `battery_jobs`, `EXCLUDED_JOBS`, `run_battery` |
| `run_chunk.jl` | chunk `k` of `K` of the battery, for parallel runs (`tsp`, one thread each) |
| `runtests.jl` | compares a run with `reference.tsv` |
| `reference.tsv` | one line per job: status, counts, measures, digest |

The models are not in the repository (size, licences). Default location
`<repo>/../data/thingi10k/raw_meshes/<id>.stl`; `STLCUTTERS_THINGI10K` overrides it. The
reference was recorded with the 200 models of `download.jl nfiles=200 max_faces=20000 seed=1`.

## Jobs

Background: the bounding box of the model enlarged by 20 % on each side, cubic cells, `n`
cells along the longest side. Every model on Cartesian backgrounds `n = 10, 20, 40`, and at
`n = 10` on the simplexified background (`:tet`) and on the same hexahedra as an
unstructured model (`:unstructured`): 5 jobs per model.

Four of these 1000 jobs are left out (`EXCLUDED_JOBS` in `Jobs.jl`): models 1063853 and
1063854 at `n = 10` on `:hex` and `:unstructured`. Their backgrounds have 10 and 40 cells,
and the cut ones hold 700 to 1800 STL facets each; the cut then needs 30 GiB to more than
40 GiB of memory (the same models pass with 4 GiB at `n = 20`). They pass when the memory is
there, but a battery that runs in parallel on a shared machine cannot count on it. They come
back when the memory of the cell cut is fixed.

## Checks (relative tolerance 1e-9)

| name | meaning |
|---|---|
| `closure` | inside + outside volume = volume of the box |
| `volume` | inside volume = volume enclosed by the STL (divergence theorem on its triangles) |
| `surface` | area of the cut surface = area of the STL |
| `closed` | Σ n A = 0 over the pieces of the cut surface, with the normals the cut stores |
| `flux` | ⅓ Σ x⋅n A over the cut surface = volume enclosed by the STL (orientation of the normals) |
| `gridap_volume`, `gridap_surface` | the same measures through Gridap's integration on `Triangulation(cut,PHYSICAL)` and `EmbeddedBoundary(cut)` (reference coordinates of the cut) |
| `labels` | every background cell is IN, OUT or CUT |

The measures are computed in `../Battery.jl` from the raw arrays, not with the library's own
`volume` / `surface`.

`status`: `passed`, `failed:<checks>` (the cut finished, those checks do not hold) or
`error:<stage>:<exception>` (e.g. `error:requisites:…`: the model is rejected by
`check_requisites`). The status must equal the reference for every job, passed or not: a
job that starts or stops passing is a change to look at, and then to record.

`digest`: order-independent hash of the whole discretisation (sub-cells with coordinates,
reference coordinates, background cell and in/out; pieces of the surface; cut background
facets; cell and facet labels). It does not depend on how points or sub-cells are numbered.

## Threads

Record and compare with **one thread**. With several threads the cut itself changes from
run to run today (found while setting this up, 2026-12): the lists of candidate STL facets
per cell come out in thread order, and the cell that triangulates a shared background facet
is the first in thread order. All checks still hold, the digest and the counts do not.
`STLCUTTERS_THINGI10K_DIGEST=0` compares everything but the digest and the sub-cell counts.

## Running

```sh
julia test/Thingi10K/download.jl nfiles=200 max_faces=20000 seed=1
STLCUTTERS_THINGI10K_TESTS=1 julia -t 1 --project -e 'using Pkg; Pkg.test()'   # with the suite
julia -t 1 --project=<env> test/Thingi10K/runtests.jl                            # alone
for k in 1 2 3; do tsp julia -t 1 --project=<env> test/Thingi10K/run_chunk.jl $k 3 <outdir>; done
```

`STLCUTTERS_THINGI10K_MAXJOBS=<k>` runs a sub-sample; `STLCUTTERS_THINGI10K_UPDATE=1`
rewrites the reference from the run.
