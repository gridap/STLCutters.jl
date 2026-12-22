# The hashed topology (populate_topology!) must coincide with Gridap's own construction:
# same faces/edges (as vertex sets), same cell-to-face incidence.
module FaceCutterTopologyTests

include("harness.jl")
using Random


function compare_topologies(S,bg)
  r1 = face_cut(bg,S;fast_topology=true)
  r2 = face_cut(bg,S;fast_topology=false)
  return topology_signature(r1.model) == topology_signature(r2.model)
end

@testset "Hashed topology == Gridap topology" begin
  rng = MersenneTwister(1)
  C = Point(0.5,0.5,0.5)
  cube = FaceCutters.box_surface(Point(0.3,0.3,0.3),Point(0.7,0.7,0.7))
  for it in 1:10
    S = FaceCutters.rotate(cube,VectorValue(randn(rng,3)...),2π*rand(rng);center=C)
    @test compare_topologies(S,CartesianDiscreteModel((0,1,0,1,0,1),(4,4,4)))
  end
  @test compare_topologies(FaceCutters.box_surface(Point(0.25,0.25,0.25),Point(0.75,0.75,0.75)),
                           CartesianDiscreteModel((0,1,0,1,0,1),(4,4,4)))
  for name in (:rabbit,:eiffel)
    S = load_stl(name)
    @test compare_topologies(S,stl_bg(S,(5,5,5)))
  end
end

end # module
