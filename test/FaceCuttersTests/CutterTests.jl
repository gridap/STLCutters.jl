# Battery of cutting tests. Every case must produce a mesh that passes the full
# conformity battery (ConformityChecks.jl), with exact IN volume and interface area.
module FaceCutterCutterTests

include("harness.jl")
using Random

const CUBE = FaceCutters.box_surface(Point(0.3,0.3,0.3),Point(0.7,0.7,0.7))
const C = Point(0.5,0.5,0.5)
unitbg(n) = CartesianDiscreteModel((0,1,0,1,0,1),(n,n,n))

# Every case is run raw and with the degeneracy clean-up (agglomeration + collapse)
const OPTS = [(;), (;merge_tol=1e-10,collapse_tol=1e-12)]

function test_case(S,bg;name="")
  local res, r
  for opts in OPTS
    res, r = run_case(S,bg;verbose=false,name,opts...)
    if !passed(r)
      println("FAILED: $name $opts"); print_report(r)
    end
    @test passed(r)
    if !isempty(opts) # after clean-up no degenerate entities may remain
      @test get(r.warnings,:zero_volume,0) == 0
    end
  end
  return res, r
end


@testset "Generic cubes" begin
  for n in (2,3,4,5,7,10)
    test_case(FaceCutters.rotate(CUBE,VectorValue(1.0,2.0,3.0),0.4;center=C),unitbg(n);name="cube n=$n")
  end
end

@testset "Degenerate (grid-aligned) cubes" begin
  # Faces exactly on background planes, edges on background lines, vertices on background vertices
  test_case(FaceCutters.box_surface(Point(0.25,0.25,0.25),Point(0.75,0.75,0.75)),unitbg(4);name="aligned cube")
  test_case(FaceCutters.box_surface(Point(0.25,0.3,0.3),Point(0.75,0.7,0.7)),unitbg(4);name="half-aligned cube")
  test_case(FaceCutters.rotate(CUBE,VectorValue(0.0,0.0,1.0),0.3;center=C),unitbg(4);name="z-rotated cube")
  test_case(FaceCutters.rotate(CUBE,VectorValue(0.0,0.0,1.0),π/4;center=C),unitbg(4);name="45deg cube")
  # Sphere poles exactly on background planes (0.5 ± 0.3 on the 5³ grid): infinitesimal
  # loops of size O(ε³), only crossed by auxiliary lines perturbed by ε⁴.
  for n in (2,4,5,10)
    test_case(FaceCutters.icosphere(2;center=C,radius=0.3),unitbg(n);name="centred sphere n=$n")
  end
end

# Tetrahedron with apex v and base triangle at v + h e_a + lean (radius r in the (b,c) plane)
function tetra(v,a,h,lean;r=0.25)
  b, c = mod1(a+1,3), mod1(a+2,3)
  ws = map((0,2π/3,4π/3)) do θ
    w = collect(v); w[a] += h
    w[b] += lean[1] + r*cos(θ); w[c] += lean[2] + r*sin(θ)
    Point(w...)
  end
  X = [Point(v...),ws...]
  tri = [(1,2,3),(1,3,4),(1,4,2),(2,4,3)]
  S = FaceCutters.TriSurface(X,tri)
  surface_volume(S) < 0 ? FaceCutters.TriSurface(X,map(reverse,tri)) : S
end

@testset "Vertex on a plane with a leaning star" begin
  # The loop of S ∩ F around the apex is infinitesimal and, for |lean| > r, lies on one side
  # of the apex in the leaning direction: the auxiliary coordinate needs the λ ε^a term
  # (exact midpoint in ℝ(ε), `auxiliary_coordinate`).
  bg = CartesianDiscreteModel((0,2,0,2,0,2),(2,2,2))
  for a in 1:3, h in (0.5,-0.5), lean in ((0.3,0.0),(-0.3,0.0),(0.0,0.3),(0.0,-0.3),(0.3,0.3),(-0.3,0.3),(0.0,0.0))
    v = ntuple(i -> i == a ? 1.0 : 0.55, 3)               # apex on the plane x_a = 1
    test_case(tetra(v,a,h,lean),bg;name="apex on plane a=$a h=$h lean=$lean")
  end
  for a in 1:3, lean in ((0.3,0.0),(0.3,0.3))
    v = ntuple(i -> i == mod1(a+2,3) ? 0.55 : 1.0, 3)     # apex on a background line
    test_case(tetra(v,a,0.5,lean),bg;name="apex on line a=$a lean=$lean")
  end
  test_case(tetra((1.0,1.0,1.0),1,0.5,(0.3,0.3)),bg;name="apex on a background vertex")
end

@testset "Random rigid motions" begin
  rng = MersenneTwister(0)
  for it in 1:30
    axis = VectorValue(randn(rng,3)...)
    θ = 2π*rand(rng)
    shift = VectorValue((0.2*rand(rng,3) .- 0.1)...)
    n = rand(rng,2:6)
    S = FaceCutters.translate(FaceCutters.rotate(CUBE,axis,θ;center=C),shift)
    test_case(S,unitbg(n);name="random cube $it (n=$n)")
  end
  for it in 1:20
    S = FaceCutters.icosphere(rand(rng,1:2);center=C+VectorValue((0.1*rand(rng,3) .- 0.05)...),radius=0.3)
    S = FaceCutters.rotate(S,VectorValue(randn(rng,3)...),2π*rand(rng);center=C)
    n = rand(rng,2:8)
    test_case(S,unitbg(n);name="random sphere $it (n=$n)")
  end
  for it in 1:20
    S = FaceCutters.torus(12,6;R=0.3,r=0.1,center=C)
    S = FaceCutters.rotate(S,VectorValue(randn(rng,3)...),2π*rand(rng);center=C)
    n = rand(rng,2:8)
    test_case(S,unitbg(n);name="random torus $it (n=$n)")
  end
end

using GridapEmbedded
using GridapEmbedded.Interfaces: IN, OUT

@testset "The cutter of GridapEmbedded" begin
  # cut(FaceCutter(),bgmodel,geo): the same model as `face_cut`, labels of GridapEmbedded
  geo = STLGeometry(joinpath(@__DIR__,"..","data","293137.stl"))
  S = TriSurface(geo)
  bgmodel = stl_bg(S,(5,5,5))
  result = cut(FaceCutter(),bgmodel,geo)
  reference = face_cut(bgmodel,S)
  @test isa(result.model,Gridap.Geometry.PolytopalDiscreteModel)
  @test topology_signature(result.model) == topology_signature(reference.model)
  @test all( l -> l in (IN,OUT), result.cell_to_inout )
  @test (result.cell_to_inout .== IN) == (reference.cell_to_inout .== FaceCutters.IN)
  volumes = [ abs(Gridap.ReferenceFEs.signed_volume(p)) for p in get_polytopes(get_grid_topology(result.model)) ]
  @test sum(volumes[result.cell_to_inout .== IN]) ≈ surface_volume(S)
  free = cut(FaceCutter(genus_free=true,merge_tol=1e-10,collapse_tol=1e-12),bgmodel,geo)
  @test num_cells(free.model) ≥ num_cells(result.model)
end

end # module
