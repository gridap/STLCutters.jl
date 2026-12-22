module ConvexDecompositionTests

# Convex decomposition of polygons and polyhedra: the pieces cover the polytope without
# overlapping (the measures add up, none is negative) and each connected component of a
# piece is convex.

using Test
using Gridap
using Gridap.ReferenceFEs
using Gridap.ReferenceFEs: GeneralPolytope, get_graph, isactive, signed_volume
using Gridap.ReferenceFEs: generate_facet_to_vertices
using STLCutters
using STLCutters: convex_decomposition, reflex_faces, graph_area

const tol = 1e-12

include("PolytopeSamples.jl")

# The components of a polygon as cycles of points, without repeated consecutive points
function cycles(p::GeneralPolytope{2})
  X,graph = get_vertex_coordinates(p),get_graph(p)
  seen = falses(num_vertices(p))
  map(filter(v->isactive(p,v),1:num_vertices(p))) do v
    cycle = eltype(X)[]
    while !seen[v]
      seen[v] = true
      isempty(cycle) || norm(X[v]-cycle[end]) > tol ? push!(cycle,X[v]) : nothing
      v = graph[v][2]
    end
    !isempty(cycle) && norm(cycle[1]-cycle[end]) ≤ tol && pop!(cycle)
    cycle
  end |> c -> filter(!isempty,c)
end

cross2(a,b) = a[1]*b[2] - a[2]*b[1]

# Convex with the given orientation (1 counter-clockwise, -1 clockwise): it turns to the
# same side at every vertex, once around in total
function is_convex_cycle(c,orientation)
  n = length(c)
  n ≥ 3 || return true # no area
  turns = map(1:n) do i
    d1 = normalize(c[i]-c[mod1(i-1,n)])
    d2 = normalize(c[mod1(i+1,n)]-c[i])
    orientation * atan(cross2(d1,d2),d1⋅d2)
  end
  all(≥(-tol),turns) && sum(turns) ≈ 2π
end

function test_decomposition(p::GeneralPolytope{2};area,reflex)
  faces,planes = reflex_faces(p)
  @test length(faces) == length(planes) == reflex
  pieces = convex_decomposition(p)
  @test sum(abs∘graph_area,pieces) ≈ abs(area)
  @test all( q -> sign(graph_area(q)) == sign(area), pieces )
  @test all( q -> all(c->is_convex_cycle(c,sign(area)),cycles(q)), pieces )
  reflex > 0 || @test pieces == [p] || length(pieces) == 1
  pieces
end

# Connected components of a polyhedron, as a component id per vertex
function components(p)
  graph = get_graph(p)
  component = zeros(Int,num_vertices(p))
  n = 0
  for v in 1:num_vertices(p)
    (isactive(p,v) && component[v] == 0) || continue
    n += 1
    stack = [v]
    component[v] = n
    while !isempty(stack)
      for w in graph[pop!(stack)]
        component[w] == 0 || continue
        component[w] = n
        push!(stack,w)
      end
    end
  end
  component
end

# Every vertex of a component is behind the plane of every facet of the component (in
# front of it if the polyhedron is oriented inwards)
function has_convex_components(p::GeneralPolytope{3})
  X = get_vertex_coordinates(p)
  orientation = sign(signed_volume(p))
  component = components(p)
  all(generate_facet_to_vertices(p)) do facet
    n = sum( i -> X[facet[i]] × X[facet[mod1(i+1,length(facet))]], 1:length(facet) )
    all(1:num_vertices(p)) do v
      component[v] ≠ component[facet[1]] || orientation*(n⋅(X[v]-X[facet[1]])) ≤ tol*max(1,norm(n))
    end
  end
end

function test_decomposition(p::GeneralPolytope{3};volume,reflex)
  faces,planes = reflex_faces(p)
  @test length(faces) == length(planes) == reflex
  @test signed_volume(p) ≈ volume
  pieces = convex_decomposition(p)
  @test sum(signed_volume,pieces) ≈ volume
  @test all(has_convex_components,pieces)
  pieces
end

# Polygons

@inferred reflex_faces(polygon(U))
@inferred convex_decomposition(polygon(U))
@test convex_decomposition(polygon(square)) |> only |> graph_area ≈ 1
test_decomposition(polygon(square);area=1,reflex=0)
test_decomposition(polygon(L);area=3,reflex=1)
test_decomposition(polygon(U);area=5,reflex=2)
test_decomposition(polygon(arches);area=9,reflex=2)
test_decomposition(polygon(M);area=6,reflex=1)
test_decomposition(polygon(star);area=graph_area(polygon(star)),reflex=5)
test_decomposition(polygon(comb);area=13,reflex=6)

# Polygons in space (faces of polyhedra): the same pieces as in the plane
flattened(q) = GeneralPolytope{2}(flatten.(get_vertex_coordinates(q)),get_graph(q))
for (xy,area,reflex) in ((square,1,0),(U,5,2),(arches,9,2),(M,6,1),(comb,13,6),(reverse(U),-5,2))
  p = embedded_polygon(xy)
  @test length(first(reflex_faces(p))) == reflex
  pieces = convex_decomposition(p)
  @test length(pieces) == length(convex_decomposition(polygon(xy)))
  @test sum(norm∘graph_area,pieces) ≈ abs(area)
  @test sum(graph_area,pieces) ≈ area * (plane_e1 × plane_e2)
  @test all( q -> all(c->is_convex_cycle(c,sign(area)),cycles(flattened(q))), pieces )
end
@inferred convex_decomposition(embedded_polygon(U))

# Clockwise: the reflex vertices are the same
test_decomposition(polygon(reverse(U));area=-5,reflex=2)

# Polyhedra with non-convex faces

@inferred reflex_faces(prism(U))
@inferred convex_decomposition(prism(U))
@test length(convex_decomposition(prism(square))) == 1
test_decomposition(prism(L);volume=3,reflex=1)
test_decomposition(prism(U);volume=5,reflex=2)
test_decomposition(prism(arches);volume=9,reflex=2)
test_decomposition(prism(M);volume=6,reflex=1)
test_decomposition(prism(star);volume=graph_area(polygon(star)),reflex=5)
test_decomposition(prism(comb);volume=13,reflex=6)

# Oriented inwards (negative volume): the reflex edges are the same
test_decomposition(prism(reverse(U));volume=-5,reflex=2)

# A cube without one octant: three reflex edges that meet at a vertex
test_decomposition(cube_without_octant();volume=7,reflex=3)

end # module
