# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- `kernel_polytope` and `kernel_point` (not exported): the kernel of a polygon or polyhedron (the points that see all of it; empty unless it is star-shaped) and a point in its interior.
- `FaceCutter`: conforming cut of a Cartesian background by a closed STL surface, `cut(FaceCutter(), bgmodel, geo)`, as a `PolytopalDiscreteModel` of general polyhedra (uncut cells and the inside / outside polytopes of the cut cells) with `cell_to_bgcell`, `cell_to_inout` and `cell_is_cut`. The faces of the background are cut, not the cells, with exact predicates and Simulation of Simplicity. With diagnostics of the background resolution (`resolution_report`, `topology_report`) and the removal of cells with tunnels (`genus_free=true`). Brought from EmbeddedPolytopal.jl.
- `PolytopalCutter`: cut of an immersed model of general polytopes (convex or not, 2D and 3D) by a background model of strictly convex cells (Cartesian, simplicial or polytopal), `cut(PolytopalCutter(), bgmodel, imodel)`, as a GridapEmbedded `ImmersedDiscreteModel` (the pieces of every vertex, edge, face and cell of the immersed model in each background cell). Needs GridapEmbedded with `ImmersedDiscreteModel` (its `master` after v0.9.12).
- Polytopes can be clipped keeping track of everything each cut point lies on (`metadata=tracking`, `PolyhedronData{PointIncidences}`): a vertex created at a vertex lying on the cutting plane keeps all the planes and original faces of that vertex. The default (`metadata=clipping`, `EdgeIncidences`) is the behaviour so far, which the STL cut needs.
- `interior_quadrature(trian, degree)` (not exported): the same for a triangulation of a polytopal model (cells, boundary, skeleton), as a `CellQuadrature`: `dΩ = Measure(interior_quadrature(Ω, degree))`.
- `interior_quadrature(p, degree)` (not exported): quadrature on a polygon (in the plane, or in space as a face of a polyhedron) or polyhedron, convex or not, with all its points inside and no negative weight (Gridap's quadrature on a polyhedron has signed weights and points outside when the polyhedron is not star-shaped from its first vertex); and `interior_simplices(p)`, the simplices it is built on.
- `convex_decomposition(p)` (not exported): pieces of a polygon or polyhedron, with faces that need not be convex, whose connected components are convex; and `reflex_planes(p)` and `facet_planes(p)`, the planes that bisect the reflex vertices or edges of `p` and those of its facets, as `PlaneList`s.
- `split`, `clip` and `compute_distances!` work on polytopes of any dimension (`GeneralPolytope`): polygons are split by lines as polyhedra by planes. The pieces of a polygon keep its orientation (the neighbours of every vertex are previous and next).

### Changed

- The cut is about twice as fast and allocates about half the memory, with identical results: plain loops instead of lazy arrays in the cell kernel, `split` in two phases (the cut edges first, then the new vertices, with the arrays sized once), and one walk over the faces of a polyhedron (`foreach_face`) for the boundary of the cut cells.
- `compute_cell_to_facets(a, b; bounding_box=true)` accepts any pair of grids (unstructured or polytopal `a`), comparing bounding boxes only.
- The planes of a simplicial background cell are computed 90 times faster (plain code instead of lazy arrays; same values).
- Memory of the cut of a cell with many STL facets: pieces give back the room of the polyhedron they were cut from, and `decompose` uses a stack instead of recursion. A cell with 1080 candidate facets goes from 18.9 to 5.5 GiB and one with 1800 now finishes with 2.6 GiB (more than 40 GiB before); identical results, same time.
- Type instabilities removed from the cell kernels (`compact!`, the boundary face walk, `decompose`, the normal of a Cartesian plane): the STL cut is 1.12–1.16 times faster and the immersed cut 1.08–1.15, with identical results.
- Loading an STL groups the vertices in one pass (up to 1.5 times faster on large files).
- Julia 1.10 (LTS) is now the minimum supported version.
- The Stokes example no longer has the `ENABLE_MKL` option, which installed `GridapPardiso` at run time (not compatible with Gridap ≥ 0.19).
- `AlgebraicMultigrid`, `IterativeSolvers` and `MPI` are no longer dependencies of the package: they were only used by the tests and examples, and are now test dependencies. The MPI tests run in the environment of the tests.

### Fixed

- The planes of a simplicial background cell (`cell_plane_list`, `normal(cell, facet)`) pointed inwards when the vertices of the simplex were in negative orientation (half the cells of `simplexify(model)` without `positive=true`). The normals are now outward for any orientation; positively oriented cells are unchanged.

- `cut_facets(cutter, bgmodel, geo)` failed with a `MethodError` when the cutter had options.
- `aggregate(strategy, cut, name, in_or_out)` (geometry given by name) read a field that does not exist.
- `check_requisites(geo, bgmodel; kwargs...)` ignored its keyword arguments (`verbose`, `max_num_facets`).
- `num_edges(::STL)` returned the number of vertices.
- `bisector_plane(stl, d, dface, Πf)` called a method that does not exist.
- `split` and `clip` of a polyhedron with non-convex faces: a face crossed more than twice by the plane was closed along its boundary, which gave overlapping pieces. The crossings of such a face are now paired along the cut line. Convex faces (all that the STL cut produces) are closed as before.
- `subtriangulate(...; surfacesource)`: the documented values `:interior` and `:exterior` were not accepted (the code took `:inside` and `:outside`, which are no longer accepted), and the faces of the exterior source were labelled as interior.

### Removed

- Removed the unused dependency `MiniQhull`.
- Removed internal functions that were never called: `face_dim`, `has_vertices`, `has_edges`, `split_gapping`, `is_cartesian(::Face)`, `get_vertex(::DiscreteModel, i)`.
- `get_polytope(::Triangle)` no longer writes into Gridap's `TRI`.

## [0.3.3] - 2026-04-10

### Added

- Added support for MeshIO v0.5

## [0.3.2] - 2026-03-29

### Added

- Added support for Gridap v0.20.

## [0.3.1] - 2025-06-13

### Added

- Added support for Gridap v0.19.

## [0.3.0] - 2024-08-01

### Added

- New distributed drivers with `p4est` in the documentation.
- Contributing guidelines in the documentation.

### Changed

- `Polyhedron` is now defined in `Gridap` as `GeneralPolytope{3}<Polytope{3}`. Its internal `data` is renamed to `metadata`. Since [#33](https://github.com/gridap/STLCutters.jl/pull/33)
- `get_data(::Polyhedron)` is renamed to `get_metadata(::Polyhedron)`.
- `simplexify(::Polyhedron)` now returns the same data structure as `simplexify(::Polytope)`. The previous implementation is renamed to `simplexify_interior`.
- `check_graph` is renamed to `check_polytope_graph`.

## [0.2.1] - 2024-07-11

### Added

- Distributed cutter (`cut()`) using `GridapDistributed` and `PartitionedArrays` since [#28](https://github.com/gridap/STLCutters.jl/pull/28).
- New documentation pages with examples of usage.

### Changed

- `compute_cell_to_facets` is more efficient for non-Cartesian meshes. It exploits AABB intersections.

## [0.2.0] - 2024-02-15

### Added

- `cut_facets()` for the integration of cut cell boundaries with `GridapEmbeded` [#27](https://github.com/gridap/STLCutters.jl/pull/27). `cut_facets()` allows moment fitting integration.

### Changed

- `cut()` interface has been changed to align with `GridapEmbeded`.
- `subtriangulate()` also returns cut facet data.
- The output order of _simplexify_ functions has changed: (1st) coordinates, (2nd) connectivities.

### Removed

- `plot(::Polyhedron)` is removed to reduce dependencies [#28](https://github.com/gridap/STLCutters.jl/pull/28).


## [0.1.0] - 2021-09-04

A changelog is not maintained for this version.
