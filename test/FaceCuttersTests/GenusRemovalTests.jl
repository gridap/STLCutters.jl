# Add-on: removal of genus > 0 cells by refinement with auxiliary planes + coarsening
# (`face_cut_genus_free`, src/GenusRemoval.jl), compared with the core cutter `face_cut`.
#
# For every case:
#  * the mesh passes the conformity battery, with exact IN volume and interface area;
#  * no polytope of genus > 0 remains;
#  * if the plain cut has no genus, the result is identical to it (coarsening is exact);
#  * uncut background cells are still plain hexahedra away from the refined cells.
module FaceCutterGenusRemovalTests

include("harness.jl")
using Random

genus_count(r) = get(r.warnings,:polytope_genus,0)

function genus_case(S,bg;name="",opts=(;),expect_free=true)
  res0, r0 = run_case(S,bg;verbose=false,name,opts...)
  t = @elapsed res1, r1 = run_case(S,bg;verbose=false,name,cutter=face_cut_genus_free,opts...)
  passed(r1) || (println("FAILED: $name"); print_report(r1))
  @test passed(r1)
  expect_free ? (@test genus_count(r1) == 0) : (@test_broken genus_count(r1) == 0)
  if genus_count(r0) == 0
    @test topology_signature(res0.model) == topology_signature(res1.model)
  end
  nhex(res) = count(!,res.cell_is_cut)
  println(rpad(name,28)," genus: $(genus_count(r0)) -> $(genus_count(r1))   cells: $(num_cells(res0.model)) -> $(num_cells(res1.model))",
          "   uncut hexes: $(nhex(res0)) -> $(nhex(res1))   ($(round(t,digits=2)) s)")
  return res1, r1
end

@testset "Genus removal" begin
  C = Point(0.5,0.5,0.5)
  cube = FaceCutters.box_surface(Point(0.3,0.3,0.3),Point(0.7,0.7,0.7))
  unitbg(n) = CartesianDiscreteModel((0,1,0,1,0,1),(n,n,n))
  genus_case(FaceCutters.rotate(cube,VectorValue(1.0,2.0,3.0),0.4;center=C),unitbg(4);name="rotated cube n=4")
  genus_case(FaceCutters.icosphere(2;center=C+VectorValue(0.013,0.021,0.034),radius=0.3),unitbg(5);name="sphere (no genus)")
  # Known limitation: genus created by an exact tangency (sphere pole exactly on a background
  # plane) is a tunnel of size O(ε³), which promoted planes (perturbed by ε^b) cannot cut.
  genus_case(FaceCutters.icosphere(2;center=C,radius=0.3),unitbg(5);name="centred sphere (tangency)",expect_free=false)
  rng = MersenneTwister(0)
  for it in 1:10
    S = FaceCutters.torus(12,6;R=0.3,r=0.1,center=C)
    S = FaceCutters.rotate(S,VectorValue(randn(rng,3)...),2π*rand(rng);center=C)
    genus_case(S,unitbg(rand(rng,2:6));name="random torus $it")
  end
  # statue (8,16,4): refinement puts the statue's cavity (a 4-triangle void) in a fine cell
  # with several IN components; resolved by planes through the void (no containment test).
  # Cells with more than 127 faces: the queries of the mesh checks need Gridap's
  # preference `local_integer_type = "Int16"`. Those cases run only with it.
  large_cells = Gridap.Helpers.GridapLocalInt !== Int8
  for (name,n,large) in ((:rabbit,(5,5,5),false),(:eiffel,(4,4,20),true),
                         (:statue,(4,4,20),true),(:statue,(8,16,4),true))
    (!large || large_cells) || continue
    S = load_stl(name)
    genus_case(S,stl_bg(S,n);name="$name $n")
  end
end

end # module
