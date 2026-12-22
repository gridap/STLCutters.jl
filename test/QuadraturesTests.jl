module QuadraturesTests

# `interior_quadrature` of the triangulations of a polytopal model with non-convex cells:
# the integrals of Gridap's quadrature, no negative weight, and the points of every cell
# inside it.

using Test
using Gridap
using Gridap.Geometry
using Gridap.CellData
using Gridap.Arrays
using Gridap.Adaptivity
using STLCutters
using STLCutters: interior_quadrature

include("PolytopalModels.jl")

# Whether the point is in one of the fine cells (closed boxes of size 1/n)
function is_in_cells(x,fine_cells,id;tol=1e-12)
  n = size(id,1)
  ranges = map( xi -> max(1,ceil(Int,(xi-tol)*n)):min(n,floor(Int,(xi+tol)*n)+1), Tuple(x) )
  any( k -> id[k] ∈ fine_cells, CartesianIndices(ranges) )
end

f(x) = x[1]^2 + x[2] + x[1]*x[end]

for D in (2,3)
  model,cell_to_fine_cells,id = blocks_model(D,2)
  Ω = Triangulation(model)
  Γ = BoundaryTriangulation(model)
  Λ = SkeletonTriangulation(model)

  for trian in (Ω,Γ,Λ)
    quad = interior_quadrature(trian,2)
    @test isa(quad,CellQuadrature)
    @test all( w -> all(≥(-1e-14),w), get_array(quad.cell_weight) )
    reference = CellQuadrature(trian,2)
    u = CellField(f,trian)
    @test sum(integrate(u,quad)) ≈ sum(integrate(u,reference))
    @test integrate(u,quad) ≈ integrate(u,reference)
  end

  # As a measure
  dΩ = Measure(interior_quadrature(Ω,2))
  @test sum(∫(1)dΩ) ≈ 1
  @test sum(∫(f)dΩ) ≈ 1/3 + 1/2 + 1/4

  # The points of each cell are inside it
  quad = interior_quadrature(Ω,2)
  cell_to_points = get_array(get_cell_points(quad).cell_phys_point)
  @test all( c -> all( x -> is_in_cells(x,cell_to_fine_cells[c],id), cell_to_points[c] ), 1:num_cells(Ω) )
  # (not so for every point of the box: the check above can fail)
  @test !all( x -> is_in_cells(x,cell_to_fine_cells[2],id), cell_to_points[1] )
end

end # module
