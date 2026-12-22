module InteriorSimplicesTests

# Simplices and quadratures inside polygons and polyhedra that are not convex: the simplices
# add up to the polytope with none of the opposite orientation, the weights are not negative,
# the points are inside, and polynomials are integrated as by Gridap's quadrature on the
# polytope (exact, with signed weights).

using Test
using Gridap
using Gridap.ReferenceFEs
using Gridap.ReferenceFEs: GeneralPolytope, signed_volume
using STLCutters
using STLCutters: interior_simplices, interior_quadrature, graph_area

include("PolytopeSamples.jl")

measure(p::GeneralPolytope{2}) = graph_area(p)
measure(p::GeneralPolytope{3}) = signed_volume(p)

function simplex_measure(X,s)
  J = TensorValue(( (X[s[i]]-X[s[1]])[k] for i in 2:length(s) for k in 1:length(s)-1 )...)
  det(J) / factorial(length(s)-1)
end

# Whether the point (x,y) is inside the polygon `xy` or on its boundary (crossing number,
# after the boundary itself)
function in_polygon(xy,x,y;tol=1e-12)
  n = length(xy)
  inside = false
  for i in 1:n
    (x1,y1),(x2,y2) = xy[i],xy[mod1(i+1,n)]
    d = (x2-x1)*(y-y1) - (y2-y1)*(x-x1)
    if abs(d) ≤ tol && min(x1,x2)-tol ≤ x ≤ max(x1,x2)+tol && min(y1,y2)-tol ≤ y ≤ max(y1,y2)+tol
      return true
    end
    if (y1 > y) ≠ (y2 > y) && (x < x1 + (y-y1)*(x2-x1)/(y2-y1))
      inside = !inside
    end
  end
  inside
end

monomials(::GeneralPolytope{2}) = [x->1.0, x->x[1], x->x[2], x->x[1]*x[2], x->x[1]^2*x[2], x->x[2]^3]
monomials(::GeneralPolytope{3}) = [x->1.0, x->x[3], x->x[1]*x[2], x->x[1]*x[2]*x[3], x->x[3]^3, x->x[1]^2*x[3]]

integrate(f,quad) = sum( w*f(x) for (x,w) in zip(get_coordinates(quad),get_weights(quad)) )

function test_interior(p,is_inside;flat=0,reference=Quadrature(p,3))
  X,S = interior_simplices(p)
  measures = [ simplex_measure(X,s) for s in S ]
  @test sum(measures) ≈ measure(p)
  @test all( m -> sign(measure(p))*m ≥ -1e-14, measures )
  @test count( m -> abs(m) ≤ 1e-14, measures ) == flat
  quad = interior_quadrature(p,3)
  @test all( ≥(-1e-14), get_weights(quad) )
  @test sum(get_weights(quad)) ≈ abs(measure(p))
  @test all( is_inside, get_coordinates(quad) )
  for f in monomials(p)
    @test integrate(f,quad) ≈ integrate(f,reference) atol=1e-12
  end
end

in_base(xy) = x -> in_polygon(xy,x[1],x[2])
in_prism(xy) = x -> in_polygon(xy,x[1],x[2]) && -1e-12 ≤ x[3] ≤ 1+1e-12

@inferred interior_simplices(polygon(U))
@inferred interior_simplices(prism(U))

for xy in (square,L,U,arches,M,star,comb)
  test_interior(polygon(xy),in_base(xy))
  test_interior(prism(xy),in_prism(xy))
end

# Polygons in space (faces of polyhedra): the quadrature of the polygon in the plane, taken
# to space
for xy in (square,U,arches,M,comb,reverse(U))
  quad = interior_quadrature(embedded_polygon(xy),3)
  flat = interior_quadrature(polygon(xy),3)
  @test all( ≥(-1e-14), get_weights(quad) )
  @test sum(get_weights(quad)) ≈ sum(get_weights(flat))
  @test all( x -> embed(flatten(x)) ≈ x && in_polygon(xy,flatten(x)...), get_coordinates(quad) )
  for f in monomials(polygon(xy))
    @test integrate(f∘flatten,quad) ≈ integrate(f,flat) atol=1e-12
  end
end
@inferred interior_simplices(embedded_polygon(U))

in_cube_without_octant(x) = all( xi -> -1e-12 ≤ xi ≤ 2+1e-12, Tuple(x) ) && !all( xi -> xi > 1+1e-12, Tuple(x) )
test_interior(cube_without_octant(),in_cube_without_octant)

# Gridap's quadrature on a polyhedron is exact too, but with negative weights and points
# outside when the polyhedron is not star-shaped from its first vertex
reference = Quadrature(prism(U),3)
@test any( <(0), get_weights(reference) )
@test !all( in_prism(U), get_coordinates(reference) )

# Clockwise polygon, polyhedron oriented inwards (negative measure): the weights are still
# not negative. The reference is the quadrature on the same shape with the usual orientation
@test measure(prism(reverse(U))) ≈ -5
test_interior(polygon(reverse(U)),in_base(U);reference=Quadrature(polygon(U),3))
test_interior(prism(reverse(U)),in_prism(U);reference=Quadrature(prism(U),3))

end # module
