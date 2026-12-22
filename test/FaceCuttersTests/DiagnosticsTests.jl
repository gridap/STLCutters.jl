# Diagnostics (Diagnostics.jl): `resolution_report` (before cutting) and
# `topology_report` (after cutting).
#
# Main property: the exact pre-cut predictor `:surface_not_disk` (a component of S ∩ K that is
# not a disk) flags exactly the cells whose cut has a polytope of genus > 0 or with a void.
module FaceCutterDiagnosticsTests

include("harness.jl")
using Random

function check_predictor(S,bg;name="")
  pre = resolution_report(bg,S)
  res = face_cut(bg,S)
  post = topology_report(res)
  defects = marked_cells(post;issues=(:genus,:voids))
  ok = pre.cells[:surface_not_disk] == defects
  ok || println("MISMATCH $name: predicted $(pre.cells[:surface_not_disk]) actual $defects")
  @test ok
  @test pre.cells[:face_holes] == post.cells[:face_holes]
  @test issubset(pre.cells[:enclosed_components],pre.cells[:surface_not_disk])
  return pre, post
end

@testset "Pre-cut predictor == post-cut topology" begin
  C = Point(0.5,0.5,0.5)
  cube = FaceCutters.box_surface(Point(0.3,0.3,0.3),Point(0.7,0.7,0.7))
  unitbg(n) = CartesianDiscreteModel((0,1,0,1,0,1),(n,n,n))
  rng = MersenneTwister(3)
  ngenus = 0
  for it in 1:15
    S = FaceCutters.rotate(cube,VectorValue(randn(rng,3)...),2π*rand(rng);center=C)
    _, post = check_predictor(S,unitbg(rand(rng,2:6));name="cube $it")
    ngenus += length(post.cells[:genus])
  end
  for it in 1:15
    S = FaceCutters.torus(12,6;R=0.3,r=0.1,center=C)
    S = FaceCutters.rotate(S,VectorValue(randn(rng,3)...),2π*rand(rng);center=C)
    _, post = check_predictor(S,unitbg(rand(rng,2:6));name="torus $it")
    ngenus += length(post.cells[:genus])
  end
  check_predictor(FaceCutters.icosphere(2;center=C,radius=0.3),unitbg(5);name="centred sphere (tangency)")
  for (name,n) in ((:rabbit,(5,5,5)),(:eiffel,(4,4,20)),(:statue,(5,5,5)),(:heart,(5,5,5)))
    S = load_stl(name)
    pre, post = check_predictor(S,stl_bg(S,n);name="$name $n")
    ngenus += length(post.cells[:genus])
    if name in (:statue,:heart) # small closed components inside a cell
      @test !isempty(pre.cells[:enclosed_components])
    end
  end
  @test ngenus > 0 # the test set does contain genus
end

@testset "Indicators on a well and a badly resolved sphere" begin
  C = Point(0.5,0.5,0.5)
  S = FaceCutters.icosphere(3;center=C+VectorValue(0.013,0.021,0.034),radius=0.3)
  θ = π/4 # an octant of a sphere spreads ~55° around its mean normal
  fine = resolution_report(CartesianDiscreteModel((0,1,0,1,0,1),(20,20,20)),S;max_normal_angle=θ)
  @test isempty(marked_cells(fine))
  coarse = resolution_report(CartesianDiscreteModel((0,1,0,1,0,1),(2,2,2)),S;max_normal_angle=θ)
  @test !isempty(coarse.cells[:normal_spread])
end

end # module
