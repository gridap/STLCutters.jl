module ImmersedCutsTests

# The cut of immersed polytopal models by a background of convex cells (`PolytopalCutter`).
#
# Coverage: the cutfaces of every iface add up to it. Each ivertex is in exactly one
# background cell; the measures of the cutfaces of every edge, face and cell equal its
# measure, computed without the cut (edge lengths, areas and volumes of the polytopes).
#
# Cross-check: a simplicial model cut as a polytopal model has, in every background cell,
# the volume that GridapEmbedded's cutter of simplicial models gives.
#
# Backgrounds: Cartesian, simplicial (simplices of both orientations) and of strictly
# convex polytopes, with the same coverage; a Cartesian background as boxes and as polytopes gives the same
# volume in every cell.

using Test
using LinearAlgebra
using Gridap
using Gridap.Geometry
using Gridap.ReferenceFEs
using Gridap.Arrays
using Gridap.ReferenceFEs: signed_volume
using Gridap.ReferenceFEs: polyhedron_from_faces
using Gridap.Geometry: PolytopalGridTopology, PolytopalGrid
using GridapEmbedded
using GridapEmbedded.Interfaces: ImmersedDiscreteModel, SubFaceTriangulation
using GridapEmbedded.Interfaces: get_iface_to_cutfaces, get_cutfaces, get_bgcell_to_cutfaces
using GridapEmbedded.LevelSetCutters: RecursivePlaneCutter
using STLCutters
using STLCutters: graph_area, reflex_planes, get_plane_ids

include("PolytopalModels.jl")

# Measures of the d-cutfaces
function cutface_measures(m,d)
  collect(get_array(∫(1)Measure(SubFaceTriangulation(m,d),0)))
end

# Measure of each d-iface, from the immersed model alone
function iface_measures(imodel,d)
  D = num_cell_dims(imodel)
  topo = get_grid_topology(imodel)
  X = get_vertex_coordinates(topo)
  if d == 1
    [ norm(X[e[2]]-X[e[1]]) for e in get_faces(topo,1,0) ]
  elseif d == D
    [ D == 2 ? abs(graph_area(p)) : abs(signed_volume(p)) for p in get_polytopes(topo) ]
  else
    [ norm(sum( i -> X[f[i]] × X[f[mod1(i+1,length(f))]], 1:length(f) ))/2 for f in get_faces(topo,2,0) ]
  end
end

# Largest error of the coverage for each dimension of the ifaces
function coverage_errors(m)
  imodel = m.imodel
  D = num_cell_dims(imodel)
  map(0:D) do d
    iface_to_cutfaces = get_iface_to_cutfaces(m,d)
    if d == 0
      return Float64(maximum( f -> abs(length(iface_to_cutfaces[f])-1), 1:length(iface_to_cutfaces) ))
    end
    measures = cutface_measures(m,d)
    exact = iface_measures(imodel,d)
    maximum( f -> abs(sum(view(measures,iface_to_cutfaces[f]);init=0.0)-exact[f]), 1:length(exact) )
  end
end

num_nonconvex(imodel) = count( p -> !isempty(get_plane_ids(reflex_planes(p))), get_polytopes(get_grid_topology(imodel)) )

function test_coverage(imodel,bgmodel;nonconvex)
  @test (num_nonconvex(imodel) > 0) == nonconvex
  m = cut(PolytopalCutter(),bgmodel,imodel)
  @test isa(m,ImmersedDiscreteModel)
  errors = coverage_errors(m)
  @test errors[1] == 0
  @test all( <(1e-12), errors[2:end] )
  m
end

# Volume of the immersed model in each background cell
function bgcell_volumes(m)
  D = num_cell_dims(m.imodel)
  measures = cutface_measures(m,D)
  bgcell_to_cutfaces = get_bgcell_to_cutfaces(m,D)
  [ sum(view(measures,bgcell_to_cutfaces[c]);init=0.0) for c in 1:num_cells(m.bgmodel) ]
end

rotation2(θ) = x -> Point(0.5+cos(θ)*(x[1]-0.5)-sin(θ)*(x[2]-0.5),0.5+sin(θ)*(x[1]-0.5)+cos(θ)*(x[2]-0.5))
rotation3(θ) = x -> Point(rotation2(θ)(x)...,0.5+0.9*(x[3]-0.5))

bg2 = CartesianDiscreteModel((0,1,0,1),(8,8))
bg3 = CartesianDiscreteModel((0,1,0,1,0,1),(5,5,5))

# 2D: quadrilaterals not aligned with the background, and their non-convex merges
quads = PolytopalDiscreteModel(CartesianDiscreteModel((0.2,0.8,0.2,0.8),(6,6);map=rotation2(0.3)))
test_coverage(quads,bg2;nonconvex=false)
test_coverage(first(merge_blocks(quads,6)),bg2;nonconvex=true)

# 2D: Voronoi cells
voronoi = Geometry.voronoi(simplexify(CartesianDiscreteModel((0.13,0.87,0.21,0.79),(5,5))))
test_coverage(voronoi,bg2;nonconvex=false)

# 2D: vertices and edges on the lines of the background
aligned2 = PolytopalDiscreteModel(CartesianDiscreteModel((0,1,0,1),(4,4)))
test_coverage(aligned2,bg2;nonconvex=false)
test_coverage(first(merge_blocks(aligned2,4)),bg2;nonconvex=true)
test_coverage(Geometry.voronoi(simplexify(CartesianDiscreteModel((0,1,0,1),(4,4)))),bg2;nonconvex=false)

# 3D: hexahedra not aligned with the background, and their non-convex merges
hexes = PolytopalDiscreteModel(CartesianDiscreteModel((0.2,0.8,0.2,0.8,0.2,0.8),(4,4,4);map=rotation3(0.3)))
test_coverage(hexes,bg3;nonconvex=false)
test_coverage(first(merge_blocks(hexes,4)),bg3;nonconvex=true)

# 3D: vertices, edges and faces on the planes of the background (h = 1/5)
aligned = PolytopalDiscreteModel(CartesianDiscreteModel((0.2,0.8,0.2,0.8,0.2,0.8),(6,6,6)))
test_coverage(aligned,bg3;nonconvex=false)
test_coverage(first(merge_blocks(aligned,6)),bg3;nonconvex=true)
test_coverage(PolytopalDiscreteModel(simplexify(CartesianDiscreteModel((0.2,0.8,0.2,0.8,0.2,0.8),(3,3,3)))),bg3;nonconvex=false)

# The same simplicial model cut as simplices (GridapEmbedded) and as polytopes
for (simplices,bgmodel) in (
  (simplexify(CartesianDiscreteModel((0.2,0.8,0.2,0.8),(6,6);map=rotation2(0.3))),bg2),
  (simplexify(CartesianDiscreteModel((0.2,0.8,0.2,0.8,0.2,0.8),(3,3,3);map=rotation3(0.3))),bg3))
  a = bgcell_volumes(cut(RecursivePlaneCutter(),bgmodel,simplices))
  b = bgcell_volumes(cut(PolytopalCutter(),bgmodel,PolytopalDiscreteModel(simplices)))
  @test maximum(abs.(a.-b)) < 1e-12
  @test sum(b) > 0
end

# Other backgrounds: simplices (of both orientations), strictly convex polytopes
pyramids = let
  # a cube as six pyramids around its centre, where the facets of each of them all meet
  X = [ [Point(x,y,z) for z in (0.0,1.0) for y in (0.0,1.0) for x in (0.0,1.0)]..., Point(0.5,0.5,0.5) ]
  cell_to_vertices = Table([ Int32[base[[1,2,4,3]]...,9] for base in get_faces(HEX,2,0) ])
  faces = [[1,2,3,4],[2,1,5],[3,2,5],[4,3,5],[1,4,5]]
  polytopes = [ first(polyhedron_from_faces(X[vertices],faces)) for vertices in cell_to_vertices ]
  topo = PolytopalGridTopology(X,cell_to_vertices,polytopes)
  PolytopalDiscreteModel(PolytopalGrid(X,cell_to_vertices,polytopes),topo,FaceLabeling(topo))
end
for (imodels,bgmodels) in (
  ( (quads, first(merge_blocks(quads,6)), aligned2),
    (simplexify(bg2), PolytopalDiscreteModel(bg2), PolytopalDiscreteModel(simplexify(bg2))) ),
  ( (hexes, first(merge_blocks(hexes,4)), aligned),
    (simplexify(bg3), PolytopalDiscreteModel(bg3), PolytopalDiscreteModel(simplexify(bg3)), pyramids) ))
  for imodel in imodels, bgmodel in bgmodels
    test_coverage(imodel,bgmodel;nonconvex=num_nonconvex(imodel) > 0)
  end
end

for (imodel,bgmodel) in ((quads,bg2),(aligned2,bg2),(hexes,bg3),(aligned,bg3))
  a = bgcell_volumes(cut(PolytopalCutter(),bgmodel,imodel))
  b = bgcell_volumes(cut(PolytopalCutter(),PolytopalDiscreteModel(bgmodel),imodel))
  @test maximum(abs.(a.-b)) < 1e-14
end

# Cells that are not convex, with two facets on a plane (the Voronoi cells on the boundary)
# or not planar are rejected
@test_throws ErrorException cut(PolytopalCutter(),voronoi,quads)
@test_throws ErrorException cut(PolytopalCutter(),first(merge_blocks(aligned2,4)),quads)
@test_throws ErrorException cut(PolytopalCutter(),UnstructuredDiscreteModel(CartesianDiscreteModel((0,1,0,1),(8,8);map=rotation2(0.3))),quads)

end # module
