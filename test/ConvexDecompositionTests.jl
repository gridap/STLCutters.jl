module ConvexDecompositionTests

# Convex decomposition of polygons and polyhedra: the pieces cover the polytope without
# overlapping (the measures add up, none is negative) and each connected component of a
# piece is convex.

using Test
using Gridap
using Gridap.ReferenceFEs
using Gridap.ReferenceFEs: GeneralPolytope, Polygon, get_graph, isactive, signed_volume
using Gridap.ReferenceFEs: polyhedron_from_faces, generate_facet_to_vertices
using STLCutters
using STLCutters: convex_decomposition, reflex_faces, graph_area

const tol = 1e-12

polygon(xy) = Polygon([ Point(Float64(x),Float64(y)) for (x,y) in xy ])

polyhedron(X,faces) = first(polyhedron_from_faces([Point(Float64.(x)...) for x in X],faces))

# Prism with base the polygon `xy` (counter-clockwise) and height 1
function prism(xy)
  n = length(xy)
  X = [ [(x,y,0) for (x,y) in xy] ; [(x,y,1) for (x,y) in xy] ]
  sides = [ [i, i%n+1, i%n+1+n, i+n] for i in 1:n ]
  polyhedron(X,[[collect(reverse(1:n))];[collect(n+1:2n)];sides])
end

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

square = [(0,0),(1,0),(1,1),(0,1)]
L = [(0,0),(2,0),(2,1),(1,1),(1,2),(0,2)]
U = [(0,0),(3,0),(3,2),(2,2),(2,1),(1,1),(1,2),(0,2)]
arches = [(0,0),(1,0),(1,2),(4,2),(4,0),(5,0),(5,3),(0,3)]
M = [(0,0),(4,0),(4,2),(2,1),(0,2)]
star = [(0,3),(-1,1),(-3,1),(-1.5,-0.5),(-2,-3),(0,-1.5),(2,-3),(1.5,-0.5),(3,1),(1,1)]
comb = [(0,0),(7,0),(7,3),(6,3),(6,1),(5,1),(5,2),(4,2),(4,1),(3,1),(3,3),(2,3),(2,1),(1,1),(1,2),(0,2)]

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
X = [(0,0,0),(2,0,0),(2,2,0),(0,2,0),(0,0,2),(2,0,2),(0,2,2),
     (2,1,2),(1,1,2),(1,2,2),(2,2,1),(2,1,1),(1,2,1),(1,1,1)]
id(x) = findfirst(isequal(x),X)
faces = [
  [(0,0,0),(0,2,0),(2,2,0),(2,0,0)],
  [(0,0,0),(0,0,2),(0,2,2),(0,2,0)],
  [(0,0,0),(2,0,0),(2,0,2),(0,0,2)],
  [(0,0,2),(2,0,2),(2,1,2),(1,1,2),(1,2,2),(0,2,2)],
  [(2,0,0),(2,2,0),(2,2,1),(2,1,1),(2,1,2),(2,0,2)],
  [(0,2,0),(0,2,2),(1,2,2),(1,2,1),(2,2,1),(2,2,0)],
  [(1,1,1),(1,2,1),(1,2,2),(1,1,2)],
  [(1,1,1),(1,1,2),(2,1,2),(2,1,1)],
  [(1,1,1),(2,1,1),(2,2,1),(1,2,1)] ]
corner = polyhedron(X,[id.(f) for f in faces])
test_decomposition(corner;volume=7,reflex=3)

end # module
