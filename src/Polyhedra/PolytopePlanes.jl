# The planes of a polytope's own faces, as `PlaneList`s: those of its facets
# (`facet_planes`) and those that bisect its reflex faces (`reflex_planes`). And what they
# are computed from: the orientation of a polygon, its area.
#
# The faces of the polytope must be planar and simple; they need not be convex.

"""
    facet_planes(p::GeneralPolytope) -> PlaneList

  The planes of the facets of `p` (the edges of a polygon, the faces of a polyhedron), with
  the normals outwards. The id of each plane is its facet, numbered in the order of
  `foreach_facet`.
"""
function facet_planes(p::GeneralPolytope{2})
  X = get_vertex_coordinates(p)
  normal = polygon_normal(p)
  planes = empty_planes(p)
  foreach_facet(p) do (v,next)
    push!(planes,Plane(X[v],outward(normal,normalize(X[next]-X[v]))))
  end
  PlaneList(1:length(planes),planes)
end

function facet_planes(p::GeneralPolytope{3})
  X = get_vertex_coordinates(p)
  orientation = sign(signed_volume(p))
  planes = empty_planes(p)
  foreach_facet(p) do facet
    push!(planes,Plane(X[first(facet)],orientation*normalize(signed_area(X,facet))))
  end
  PlaneList(1:length(planes),planes)
end

"""
    reflex_planes(p::GeneralPolytope{D};tol=1e-10) -> PlaneList

  For each reflex (D-2)-face of `p` (a vertex of a polygon, an edge of a polyhedron), the
  plane through it that bisects its interior angle; its id is the face (local id). For a
  polygon in space (a face of a polyhedron), the planes are perpendicular to it. A face is
  reflex if the sine of its interior angle is below `-tol`.

  The decision is local to the face (the directions of its two facets there), so that the
  facets of a polyhedron need not be convex.
"""
function reflex_planes(p::GeneralPolytope{2};tol=1e-10)
  X,graph = get_vertex_coordinates(p),get_graph(p)
  normal = polygon_normal(p)
  faces,planes = Int32[],empty_planes(p)
  for v in 1:num_vertices(p)
    isactive(p,v) || continue
    previous,next = graph[v]
    d1 = normalize(X[v]-X[previous])
    d2 = normalize(X[next]-X[v])
    if left_turn(normal,d1,d2) < -tol
      push!(faces,v)
      push!(planes,Plane(X[v],normalize(outward(normal,d1)-outward(normal,d2))))
    end
  end
  PlaneList(faces,planes)
end

# The normal of a polygon, around which its vertices turn to the left: a unit vector for a
# polygon in space, ±1 for a polygon in the plane (the sign of its area). With the edge
# directions `d1` and then `d2`, `left_turn` is the sine of the turn from one to the other,
# and `outward(normal,d)` the direction, in the plane of the polygon, that leaves it across
# an edge of direction `d`.
polygon_normal(p::GeneralPolytope{2,2}) = sign(graph_area(p))
polygon_normal(p::GeneralPolytope{2,3}) = normalize(graph_area(p))

left_turn(normal::Real,d1,d2) = normal * (d1[1]*d2[2]-d1[2]*d2[1])
left_turn(normal::VectorValue,d1,d2) = (d1×d2)⋅normal

outward(normal::Real,d) = normal * VectorValue(d[2],-d[1])
outward(normal::VectorValue,d) = d×normal

function reflex_planes(p::GeneralPolytope{3};tol=1e-10)
  X = get_vertex_coordinates(p)
  edge_to_vertices = get_faces(p,1,0)
  edge_to_facets = get_faces(p,1,2)
  facet_to_vertices = get_faces(p,2,0)
  normals = get_facet_normal(p)
  orientation = sign(signed_volume(p))
  faces,planes = Int32[],empty_planes(p)
  for (edge,(f1,f2)) in enumerate(edge_to_facets)
    a,b = edge_to_vertices[edge]
    d = normalize(X[b]-X[a])
    if !follows(facet_to_vertices[f2],a,b)
      d = -d
    end
    # n₂ × d points into the facet f₂ if the normals are outward: the edge is reflex if
    # that direction leaves the half-space of f₁
    if orientation * ((normals[f1]×normals[f2])⋅d) > tol
      push!(faces,edge)
      Π1,Π2 = Plane(X[a],normals[f1]),Plane(X[a],normals[f2])
      push!(planes,bisector_plane(Segment(X[a],X[b]),Π1,Π2))
    end
  end
  PlaneList(faces,planes)
end

empty_planes(p::GeneralPolytope{D,Dp,Tp}) where {D,Dp,Tp} = Plane{Dp,Tp}[]

# Whether `b` comes right after `a` in the cycle of vertices
function follows(cycle,a,b)
  i = findfirst(isequal(a),cycle)
  cycle[ i % length(cycle) + 1 ] == b
end

# Area of a polygon from its graph (neighbours = previous, next): its vertices need not be
# in order, and it can have several components. Signed for a polygon in the plane; the area
# vector (the area times the normal) for a polygon in space
function graph_area(p::GeneralPolytope{2})
  X,graph = get_vertex_coordinates(p),get_graph(p)
  area = zero(cross_product(first(X),first(X)))
  for v in 1:num_vertices(p)
    isactive(p,v) || continue
    area += cross_product(X[v],X[graph[v][2]])
  end
  area/2
end

cross_product(a::Point{2},b::Point{2}) = a[1]*b[2] - b[1]*a[2]
cross_product(a::Point{3},b::Point{3}) = a×b
