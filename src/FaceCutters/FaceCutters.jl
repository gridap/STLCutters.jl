"""
    module FaceCutters

  The conforming cut of a Cartesian background by a closed triangulated surface: instead
  of clipping every background cell by planes (which is local to the cell, so the cut
  cells of neighbouring cells do not match), the background *faces* are cut, once, and
  each cut cell is assembled from its faces with Gridap's `polyhedron_from_faces`. The
  result is a conforming `PolytopalDiscreteModel` of general (non-convex) polyhedra.

  * Every entity of the cut is a pair (background entity, surface entity) with a global
    key, and incidences follow from membership, not from geometry: neighbouring cells use
    the same vertices and faces by construction.
  * Geometry enters only through a few predicates, evaluated exactly (floating-point
    filter, rational fallback). Degenerate positions are resolved by Simulation of
    Simplicity: the background is translated by the infinitesimal vector (ε,ε²,ε³).

  Files: `Predicates.jl` (the exact predicates), `Surfaces.jl` (`TriSurface`),
  `FaceCutter.jl` (the cutter: `face_cut`), `Diagnostics.jl` (is the background fine
  enough: `resolution_report`, `topology_report`) and `GenusRemoval.jl` (optional:
  `face_cut_genus_free`), `Interface.jl` (`FaceCutter`, for `cut`).

  Brought from EmbeddedPolytopal.jl (`reports/01_face_cutter`, where the design notes, the
  report and the proofs are). Limitations: Cartesian backgrounds, 3D, closed surfaces.
  Cut cells can have more than 127 faces: Gridap's preference `local_integer_type` must
  then be `"Int16"`.
"""
module FaceCutters

using LinearAlgebra
using Gridap, Gridap.Geometry, Gridap.ReferenceFEs, Gridap.Arrays, Gridap.TensorValues
using Gridap.Geometry: PolytopalDiscreteModel, PolytopalGridTopology, PolytopalGrid
using GridapEmbedded
using GridapEmbedded.Interfaces: Cutter
import GridapEmbedded.Interfaces: cut

using ..STLCutters: STLGeometry, get_stl

include("Predicates.jl")
include("Surfaces.jl")
include("FaceCutter.jl")
include("Diagnostics.jl")
include("GenusRemoval.jl")
include("Interface.jl")

export FaceCutter
export TriSurface, face_cut, face_cut_genus_free, FaceCutResult
export resolution_report, topology_report, marked_cells, print_diagnostics

end # module
