# Negative tests for the conformity battery: every broken mesh must be flagged.
module FaceCutterConformityChecksTests

include("harness.jl")
using Gridap.Geometry: PolytopalDiscreteModel, PolytopalGridTopology, PolytopalGrid
using Gridap.Arrays: Table

function rebuild(X,cells,polys)
  c2n = Table(cells)
  t = PolytopalGridTopology(X,c2n,polys)
  PolytopalDiscreteModel(PolytopalGrid(X,c2n,polys),t,FaceLabeling(t))
end

function mesh_data(n=3)
  m = PolytopalDiscreteModel(CartesianDiscreteModel((0,1,0,1,0,1),(n,n,n)))
  topo = get_grid_topology(m)
  X = copy(get_vertex_coordinates(topo))
  cells = [collect(c) for c in get_faces(topo,3,0)]
  polys = collect(get_polytopes(topo))
  return m, X, cells, polys
end

errors(m) = Set(keys(check_polytopal_mesh(m).errors))

@testset "Battery: valid meshes pass" begin
  m, = mesh_data(3)
  @test passed(check_polytopal_mesh(m))
end

@testset "Battery: hanging nodes (one hex split in two)" begin
  m, X, cells, polys = mesh_data(3)
  c = 14; cx = X[cells[c]]; xm = (cx[1][1]+cx[2][1])/2
  mid(i) = Point(xm, cx[i][2], cx[i][3])
  nv0 = length(X); append!(X,[mid(1),mid(3),mid(5),mid(7)]); mids = Int32.(nv0 .+ (1:4))
  v = cells[c]
  cells[c] = Int32[v[1],mids[1],v[3],mids[2],v[5],mids[3],v[7],mids[4]]
  push!(cells, Int32[mids[1],v[2],mids[2],v[4],mids[3],v[6],mids[4],v[8]])
  polys[c] = Polyhedron(HEX,X[cells[c]]); push!(polys,Polyhedron(HEX,X[cells[end]]))
  @test :nonconforming_face ∈ errors(rebuild(X,cells,polys))
end

@testset "Battery: duplicated vertex" begin
  m, X, cells, polys = mesh_data(3)
  # cell 14 uses a copy of one of its vertices -> its faces no longer match the neighbours
  push!(X, X[cells[14][1]])
  cells[14] = copy(cells[14]); cells[14][1] = length(X)
  @test :nonconforming_face ∈ errors(rebuild(X,cells,polys))
end

@testset "Battery: missing cell" begin
  m, X, cells, polys = mesh_data(3)
  deleteat!(cells,14); deleteat!(polys,14)
  e = errors(rebuild(X,cells,polys))
  @test :nonconforming_face ∈ e
  @test :total_volume ∈ e
end

@testset "Battery: inverted cell" begin
  m, X, cells, polys = mesh_data(3)
  p = polys[14]
  polys[14] = Polyhedron(get_vertex_coordinates(p),map(reverse,ReferenceFEs.get_graph(p)))
  e = errors(rebuild(X,cells,polys))
  @test :negative_volume ∈ e
end

@testset "Battery: non-planar face (moved vertex)" begin
  m, X, cells, polys = mesh_data(3)
  v = cells[14][8]           # interior vertex shared by 8 cells
  X[v] = X[v] + VectorValue(0.01,0.02,0.03)
  for c in eachindex(cells)
    v ∈ cells[c] && (polys[c] = Polyhedron(get_vertex_coordinates(polys[c]) |> x -> X[cells[c]], ReferenceFEs.get_graph(polys[c])))
  end
  @test :nonplanar_face ∈ errors(rebuild(X,cells,polys))
end

@testset "Battery: polytope coordinates differ from mesh coordinates" begin
  m, X, cells, polys = mesh_data(3)
  X2 = copy(X); X2[cells[14][8]] += VectorValue(0.01,0.0,0.0)
  @test :vertex_mismatch ∈ errors(rebuild(X2,cells,polys))
end

end # module
