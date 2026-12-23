module STLCutters

import MeshIO
import Downloads

using Gridap
using Gridap.Arrays
using Gridap.Geometry
using Gridap.Fields
using Gridap.Helpers
using Gridap.ReferenceFEs
using GridapEmbedded
using GridapEmbedded.CSG
using GridapEmbedded.Interfaces
using GridapEmbedded.LevelSetCutters
using LinearAlgebra
using FillArrays
using FileIO
using ProgressMeter
using GridapDistributed
using PartitionedArrays

using Gridap.Geometry: get_face_to_parent_face
using Gridap.Geometry: get_cell_to_parent_cell
using Gridap.ReferenceFEs: check_polytope_graph
using Gridap.ReferenceFEs: get_graph
using Gridap.ReferenceFEs: get_facet_normal
using Gridap.ReferenceFEs: signed_volume
using Gridap.ReferenceFEs: signed_area
using Gridap.ReferenceFEs: PolytopalQuadrature
using Gridap.ReferenceFEs: simplex_polytope
using Gridap.Geometry: PolytopalDiscreteModel, PolytopalGridTopology, PolytopalGrid
using Gridap.Geometry: generate_cells_around
using Gridap.Geometry: get_cell_polytopes
using Gridap.ReferenceFEs: polyhedron_from_faces
using Gridap.Arrays: length_to_ptrs!
using GridapEmbedded.Interfaces: ImmersedDiscreteModel, ImmersedFaceData, SubFaceData
using Gridap.ReferenceFEs: get_metadata
using Gridap.ReferenceFEs: isactive
using Gridap.ReferenceFEs: point_eltype
using GridapEmbedded.Distributed: DistributedEmbeddedDiscretization
using GridapEmbedded.Distributed: AbstractEmbeddedDiscretization
using GridapDistributed: DistributedDiscreteModel

import Gridap: writevtk
import Gridap.ReferenceFEs: get_polytope
import Gridap.ReferenceFEs: is_simplex
import Gridap.ReferenceFEs: is_n_cube
import Gridap.ReferenceFEs: get_vertex_coordinates
import Gridap.ReferenceFEs: get_faces
import Gridap.ReferenceFEs: get_face_vertices
import Gridap.ReferenceFEs: num_faces
import Gridap.ReferenceFEs: num_vertices
import Gridap.ReferenceFEs: num_edges
import Gridap.ReferenceFEs: num_facets
import Gridap.ReferenceFEs: num_dims
import Gridap.ReferenceFEs: num_point_dims
import Gridap.ReferenceFEs: get_offset
import Gridap.ReferenceFEs: get_offsets
import Gridap.ReferenceFEs: get_facedims
import Gridap.ReferenceFEs: simplexify
import Gridap.ReferenceFEs: simplexify_interior
import Gridap.ReferenceFEs: simplexify_surface
import Gridap.ReferenceFEs: generate_polytope_data
import Gridap.ReferenceFEs: get_bounding_box
import Gridap.ReferenceFEs: get_facet_orientations
import Gridap.ReferenceFEs: GeneralPolytope
import Gridap.Geometry: num_cells
import Gridap.Geometry: get_cell_vertices
import Gridap.Geometry: get_polytopes
import Gridap.Geometry: Triangulation

import GridapEmbedded.Interfaces: cut
import GridapEmbedded.Interfaces: cut_facets
import GridapEmbedded.Interfaces: get_background_model
import GridapEmbedded.Interfaces: get_geometry
import GridapEmbedded.Interfaces: compute_bgcell_to_inoutcut
import GridapEmbedded.Interfaces: compute_bgfacet_to_inoutcut
import GridapEmbedded.Interfaces: compute_subcell_to_inout
import GridapEmbedded.Interfaces: EmbeddedBoundary
import GridapEmbedded.Interfaces: GhostSkeleton
import GridapEmbedded.CSG: get_tree
import GridapEmbedded.CSG: compatible_geometries
import GridapEmbedded.CSG: similar_geometry
import GridapEmbedded.AgFEM: aggregate
import GridapEmbedded.Distributed: change_bgmodel
import GridapEmbedded.Distributed: remove_ghost_subfacets
import GridapEmbedded.Distributed: distributed_aggregate

import Base: split

export STLGeometry
export STLCutter
export PolytopalCutter
export FaceCutter

export subtriangulate
export get_bounding_box
export check_requisites
export download_thingi10k

# Geometry primitives: simplices and planes as values, distances, predicates
include("Geometry/Faces.jl")
include("Geometry/Planes.jl")
include("Geometry/Distances.jl")
include("Geometry/Intersections.jl")

# The surface: topology, files, repair, checks, planes
include("Surfaces/STLTopologies.jl")
include("Surfaces/Grids.jl")
include("Surfaces/STLFiles.jl")
include("Surfaces/STLRepair.jl")
include("Surfaces/STLChecks.jl")
include("Surfaces/SurfacePlanes.jl")

# STL facets near each background cell
include("CandidateSearch.jl")

# The planes that cut polyhedra and their ids
include("PlaneLists.jl")

# Polyhedra: data, clipping by planes, simplexification
include("Polyhedra/Polyhedra.jl")
include("Polyhedra/PlaneData.jl")
include("Polyhedra/Clipping.jl")
include("Polyhedra/FaceWalks.jl")
include("Polyhedra/PolytopePlanes.jl")
include("Polyhedra/ConvexDecomposition.jl")
include("Polyhedra/Kernels.jl")
include("Polyhedra/Simplexify.jl")
include("Polyhedra/InteriorSimplices.jl")
include("Polyhedra/KdTrees.jl")

# The cut of one background cell
include("CellCuts/CellCuts.jl")
include("CellCuts/CoplanarPlanes.jl")

# The cut of the whole background as simplicial grids
include("SubTriangulations/SubTriangulations.jl")
include("SubTriangulations/SubMeshes.jl")
include("SubTriangulations/InOut.jl")

# Gridap interfaces
include("Quadratures.jl")
include("ImmersedCuts.jl")
include("Embedded.jl")

# The conforming cut as a polytopal model
include("FaceCutters/ExactPredicates.jl")
include("FaceCutters/TriSurfaces.jl")
include("FaceCutters/CutComplexes.jl")
include("FaceCutters/FaceSubdivisions.jl")
include("FaceCutters/CellPolytopes.jl")
include("FaceCutters/FaceCutter.jl")
include("FaceCutters/Diagnostics.jl")
include("FaceCutters/GenusRemoval.jl")

include("Distributed.jl")

end # module
