module PlaneListsTests

using Test
using Gridap
using Gridap.ReferenceFEs
using STLCutters

using STLCutters: PlaneList, cell_plane_list, expand, plane_index, get_plane, num_planes
using STLCutters: get_plane_ids, cell_facet_id, cell_facet, is_cell_facet, expanded_id
using STLCutters: signed_distance, Polyhedron, compute_distances!, clip, volume, clipping

# Ids of the planes of a cell

nf = num_facets(HEX)
@test all( f -> is_cell_facet(cell_facet_id(f),nf), 1:nf )
@test all( f -> cell_facet(cell_facet_id(f)) == f, 1:nf )
@test !is_cell_facet(1,nf)
@test !is_cell_facet(expanded_id(cell_facet_id(1),nf),nf)
@test !is_cell_facet(cell_facet_id(nf+1),nf)

# The planes of a cell: the interior is on the side the list says, for boxes, simplices
# with their vertices in any order and general polytopes; plane `f` is that of facet `f`

hexbox = [Point(x,y,z) for z in (0.0,2.0) for y in (0.0,1.0) for x in (0.0,1.0)]
tet = [Point(0.0,0.0,0.0),Point(1.0,0.0,0.0),Point(0.0,1.0,0.0),Point(0.0,0.0,1.0)]
tri = [Point(0.0,0.0),Point(1.0,0.0),Point(0.0,1.0)]
for (p,coords) in (
  (HEX,hexbox), (TET,tet), (TET,tet[[2,1,3,4]]), (TRI,tri), (TRI,tri[[2,1,3]]),
  (Polyhedron(HEX,hexbox),hexbox), (Polyhedron(TET,tet[[2,1,3,4]]),tet[[2,1,3,4]]),
  (Polygon(TRI,tri),tri), (Polygon(reverse(tri)),reverse(tri)) )

  Πk = cell_plane_list(p,coords)
  for f in 1:num_facets(p), v in get_faces(p,num_dims(p)-1,0)[f]
    @test abs(signed_distance(coords[v],Πk.planes[f])) < 1e-14
  end
  @test num_planes(Πk) == num_facets(p)
  @test get_plane_ids(Πk) == [ cell_facet_id(f) for f in 1:num_facets(p) ]
  centre = sum(coords)/length(coords)
  for f in 1:num_facets(p)
    id = cell_facet_id(f)
    @test plane_index(Πk,id) == f
    side = Πk.interior_is_negative[f] ? -1 : 1
    @test side*signed_distance(centre,get_plane(Πk,id)) > 0
  end

  # Moved outwards, the planes are farther from the centre by that distance
  Πk⁺ = expand(Πk,0.1)
  @test get_plane_ids(Πk⁺) == [ expanded_id(id,num_facets(p)) for id in get_plane_ids(Πk) ]
  for i in 1:num_planes(Πk)
    d = abs(signed_distance(centre,Πk.planes[i]))
    d⁺ = abs(signed_distance(centre,Πk⁺.planes[i]))
    @test d⁺ ≈ d + 0.1
  end
end

# A cell clipped by the planes of another cell is their intersection

box(pmin,pmax) = [Point(x,y,z) for z in (pmin[3],pmax[3]) for y in (pmin[2],pmax[2]) for x in (pmin[1],pmax[1])]
K = Polyhedron(HEX,box(Point(0.0,0.0,0.0),Point(1.0,1.0,1.0));metadata=clipping)
Πk = cell_plane_list(HEX,box(Point(0.5,0.25,-1.0),Point(2.0,2.0,2.0)))
compute_distances!(K,Πk)
@test volume(clip(K,Πk)) ≈ 0.5*0.75

end # module
