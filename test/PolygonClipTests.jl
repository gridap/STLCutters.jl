module PolygonClipTests

# `split` and `clip` in 2D: polygons, convex or not, by lines. The result is a polytope with
# one or several components, each a cycle of the graph with the orientation of the input:
# the neighbours of every vertex are [previous, next].

using Test
using Gridap
using Gridap.ReferenceFEs
using Gridap.ReferenceFEs: GeneralPolytope, get_graph, get_metadata, isactive
using STLCutters
using STLCutters: Plane, clip, clipping, tracking, compute_distances!

# Polygon with the vertices `xy`, counter-clockwise
function polygon(xy)
  n = length(xy)
  X = [ Point(Float64(x),Float64(y)) for (x,y) in xy ]
  graph = [ Int32[mod1(i-1,n),mod1(i+1,n)] for i in 1:n ]
  GeneralPolytope{2}(X,graph,false,clipping)
end

line(origin,normal) = Plane(Point(Float64.(origin)...),VectorValue(Float64.(normal)...))

function with_lines(xy,lines)
  p = polygon(xy)
  compute_distances!(p,lines,collect(1:length(lines)))
  p
end

# Area from the graph: ½ Σ x(v) × x(next(v)). It is the area only if every vertex has its
# neighbours as [previous, next]
function area(p)
  X,G = get_vertex_coordinates(p),get_graph(p)
  sum( X[v][1]*X[G[v][2]][2] - X[G[v][2]][1]*X[v][2] for v in 1:num_vertices(p) ) / 2
end
area(::Nothing) = 0.0

function is_oriented(p)
  G = get_graph(p)
  all( v -> length(G[v]) == 2 && G[G[v][2]][1] == v && G[G[v][1]][2] == v, 1:num_vertices(p) )
end

function num_components(p)
  G = get_graph(p)
  seen = falses(num_vertices(p))
  n = 0
  for v in 1:num_vertices(p)
    seen[v] && continue
    n += 1
    while !seen[v]
      seen[v] = true
      v = G[v][2]
    end
  end
  n
end

function test_split(xy,origin,normal;areas,components,vertices)
  p = with_lines(xy,[line(origin,normal)])
  p⁻,p⁺ = split(p,1)
  @test is_oriented(p⁻) && is_oriented(p⁺)
  @test area(p⁻) ≈ areas[1]
  @test area(p⁺) ≈ areas[2]
  @test (num_components(p⁻),num_components(p⁺)) == components
  @test (num_vertices(p⁻),num_vertices(p⁺)) == vertices
  # The same piece from `clip`, which computes one side only
  @test area(clip(p,1,:left)) ≈ areas[1]
  @test area(clip(p,1,:right)) ≈ areas[2]
end

square = [(0,0),(1,0),(1,1),(0,1)]
U = [(0,0),(3,0),(3,2),(2,2),(2,1),(1,1),(1,2),(0,2)]      # arms x ∈ (0,1), (2,3) up to y = 2
arches = [(0,0),(1,0),(1,2),(4,2),(4,0),(5,0),(5,3),(0,3)] # feet x ∈ (0,1), (4,5) down to y = 0
M = [(0,0),(4,0),(4,2),(2,1),(0,2)]                        # notch down to (2,1)

@test area(polygon(U)) ≈ 5
@test is_oriented(polygon(U))

# Convex: two crossings
test_split(square,(0.25,0),(1,0);areas=(0.25,0.75),components=(1,1),vertices=(4,4))
test_split(square,(0.25,0),(-1,0);areas=(0.75,0.25),components=(1,1),vertices=(4,4))
test_split(square,(0,0.5),(-1,1);areas=(0.875,0.125),components=(1,1),vertices=(5,3))

# The line misses the polygon
p = with_lines(square,[line((2,0),(1,0)),line((0,0),(1,0))])
@test split(p,1) == (p,nothing)
@test split(p,2) == (nothing,p)

# Vertices on the line are on the positive side, and the edges that reach them from the
# negative side are cut there: the positive piece has the vertex and a copy of it for each
# of those edges. Through two opposite vertices, and along an edge (the positive piece is
# that edge twice, with no area)
test_split(square,(0,0),(-1,1);areas=(0.5,0.5),components=(1,1),vertices=(3,5))
test_split(square,(1,0),(1,0);areas=(1,0),components=(1,1),vertices=(4,4))

# Non-convex, four crossings: the U across its arms, the arches across their feet (the same
# pattern along the boundary, the opposite pairing)
test_split(U,(0,1.5),(0,1);areas=(4,1),components=(1,2),vertices=(8,8))
test_split(U,(0,1.5),(0,-1);areas=(1,4),components=(2,1),vertices=(8,8))
test_split(arches,(0,1),(0,1);areas=(2,7),components=(2,1),vertices=(8,8))
test_split(arches,(0,1),(0,-1);areas=(7,2),components=(1,2),vertices=(8,8))
test_split(U,(1.5,1.5),(1,4);areas=(4,1),components=(1,2),vertices=(8,8))

# Through the two reflex vertices of the U, and through the end of the notch of the M (two
# crossings at the same point). The positive pieces are in one component: the arms of the U
# joined by the edge on the line, the two halves of the M by the vertex on it
test_split(U,(0,1),(0,1);areas=(3,2),components=(1,1),vertices=(4,8))
test_split(U,(0,1),(0,-1);areas=(2,3),components=(2,1),vertices=(8,8))
test_split(M,(0,1),(0,-1);areas=(2,4),components=(2,1),vertices=(6,7))
test_split(M,(0,1),(0,1);areas=(4,2),components=(1,1),vertices=(4,5))

# `clip` by several lines: the U inside the box (0.5,2.5) × (0.5,1.5)
box = [line((0.5,0),(-1,0)),line((2.5,0),(1,0)),line((0,0.5),(0,-1)),line((0,1.5),(0,1))]
p = clip(with_lines(U,box),1:4)
@test is_oriented(p)
@test area(p) ≈ 2*0.5 + 2*0.5*0.5
@test num_components(p) == 1
@test num_vertices(p) == 8
box[4] = line((0,0.75),(0,1))
p = clip(with_lines(U,box),1:4)
@test area(p) ≈ 2*0.25
@test num_vertices(p) == 4

# A polygon away from every line is returned as it is; outside one of them, nothing is left
box = [line((-1,0),(-1,0)),line((4,0),(1,0))]
p = with_lines(U,box)
@test clip(p,1:2) === p
@test clip(p,1:2,inside=false) === nothing

# What a copy of a vertex on the line records (`VertexIncidences`). The square is split
# through its vertices 1 and 3; its vertex i lies on the edges i-1 and i, here its original
# faces (ids 1 to 4). The negative piece has the vertex 2 and a copy of the vertices 1 and
# 3, each made on one edge: with `clipping` a copy is on that edge only, with `tracking` on
# everything its vertex is on.
function split_square_through_vertices(metadata)
  n = length(square)
  X = [ Point(Float64(x),Float64(y)) for (x,y) in square ]
  graph = [ Int32[mod1(i-1,n),mod1(i+1,n)] for i in 1:n ]
  p = GeneralPolytope{2}(X,graph,false,metadata)
  for v in 1:n
    append!(get_metadata(p).vertex_to_original_faces[v],(mod1(v-1,n),v))
  end
  compute_distances!(p,[line((0,0),(-1,1))],[10])
  p⁻,p⁺ = split(p,10)
  faces_at(q,x) = [ sort(get_metadata(q).vertex_to_original_faces[v])
    for v in 1:num_vertices(q) if get_vertex_coordinates(q)[v] ≈ Point(x...) ]
  planes_at(q,x) = [ sort(get_metadata(q).vertex_to_planes[v])
    for v in 1:num_vertices(q) if get_vertex_coordinates(q)[v] ≈ Point(x...) ]
  p⁻,p⁺,faces_at,planes_at
end

p⁻,p⁺,faces_at,planes_at = split_square_through_vertices(clipping)
@test faces_at(p⁻,(1,0)) == [[1,2]]
@test faces_at(p⁻,(0,0)) == [[1]]
@test faces_at(p⁻,(1,1)) == [[2]]
@test planes_at(p⁻,(0,0)) == [[10]]

p⁻,p⁺,faces_at,planes_at = split_square_through_vertices(tracking)
@test faces_at(p⁻,(1,0)) == [[1,2]]
@test faces_at(p⁻,(0,0)) == [[1,4]]
@test faces_at(p⁻,(1,1)) == [[2,3]]
@test planes_at(p⁻,(0,0)) == [[10]]
@test area(p⁻) ≈ 0.5 && area(p⁺) ≈ 0.5 && is_oriented(p⁻) && is_oriented(p⁺)
# In the positive piece the vertices 1 and 3 are there themselves, next to their copies
@test sort(faces_at(p⁺,(0,0))) == [[1,4],[1,4]]

end # module
