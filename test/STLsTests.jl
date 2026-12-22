module STLsTests

using Test
using STLCutters
using Gridap
using Gridap.Geometry
using Gridap.ReferenceFEs

using STLCutters: read_stl
using STLCutters: compute_stl_model
using STLCutters: split_disconnected_parts
using STLCutters: save_as_stl

using STLCutters: is_water_tight
using STLCutters: merge_nodes

using STLCutters: STL
using STLCutters: get_facet_planes, bisector_plane, signed_distance, normal

X,T,N = read_stl(joinpath(@__DIR__,"data/cube.stl"))

stlmodel = compute_stl_model(X,T)
@test !is_water_tight(stlmodel)
#writevtk(stl.grid,"cube",cellfields=["normals"=>N])

stl = STL(stlmodel)

@test num_faces(stl) == num_faces(stlmodel)
@test num_vertices(stl) == num_vertices(stlmodel)
@test num_edges(stl) == num_edges(stlmodel)
@test num_facets(stl) == num_facets(stlmodel)

stlmodel = merge_nodes(stlmodel)
@test is_water_tight(stlmodel)
#writevtk(stl.grid,"cube",cellfields=["normals"=>N])

stl = STL(stlmodel)

@test num_faces(stl) == num_faces(stlmodel)
@test num_vertices(stl) == num_vertices(stlmodel) == 8
@test num_edges(stl) == num_edges(stlmodel) == 18
@test num_facets(stl) == num_facets(stlmodel) == 18   # the facets of a surface are its edges
@test num_cells(stl) == num_cells(stlmodel) == 12

# The bisector plane of an edge contains it and makes the same angle with both facets
Πf = get_facet_planes(stl)
e_to_v = get_faces(stl,1,0)
e_to_f = get_faces(stl,1,2)
Xstl = get_vertex_coordinates(stl)
for e in 1:num_edges(stl)
  Π = bisector_plane(stl,1,e,Πf)
  f1,f2 = e_to_f[e]
  @test all(v->abs(signed_distance(Xstl[v],Π)) < 1e-12,e_to_v[e])
  @test abs(normal(Π)⋅normal(Πf[f1])) ≈ abs(normal(Π)⋅normal(Πf[f2]))
end

f = save_as_stl(stlmodel,"_cube")
X1,T1,N1 = read_stl(f)
@test X1 == X
@test T1 == T
@test N1 == N
rm(f)

X,T,N = read_stl(joinpath(@__DIR__,"data/65904.stl"))
stlmodel = compute_stl_model(X,T)
stlmodel = merge_nodes(stlmodel)

stls = split_disconnected_parts(stlmodel)

@test length(stls) == 3
@test sum(num_cells,stls) == num_cells(stlmodel)
@test sum(num_vertices,stls) == num_vertices(stlmodel)

f = save_as_stl(stls,"_65904")

rm.(f)

end # module
