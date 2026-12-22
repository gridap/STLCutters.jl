# Convex decomposition of a polytope: it is split along the planes that bisect its reflex
# faces (the vertices of a polygon and the edges of a polyhedron where the interior angle is
# larger than π). A closed polytope without reflex faces is convex, a split creates none
# (the two angles at a new edge add up to π) and it halves the reflex face it goes through,
# so every connected component of the pieces is convex.
#
# The faces of the polytope must be planar and simple; they need not be convex.

"""
    convex_decomposition(p::GeneralPolytope;tol=1e-10,atol=0) -> Vector{<:GeneralPolytope}

  Pieces of the polygon or polyhedron `p` that cover it without overlapping and whose
  connected components are all convex (a piece can have several components). `[p]` if `p`
  is convex.

  A face is reflex if the sine of its interior angle is below `-tol`. Vertices closer than
  `atol` to a bisector plane are taken to be on it.

  The pieces carry clipping data (`PolyhedronData`): vertices created at the same place
  have the same parent vertex.
"""
function convex_decomposition(p::GeneralPolytope{D};tol=1e-10,atol=0) where D
  faces,planes = reflex_faces(p;tol)
  q = GeneralPolytope{D}(get_vertex_coordinates(p),get_graph(p),isopen(p),clipping)
  mark_faces!(q,p,faces)
  convex_decomposition(q,planes,faces;atol)
end

"""
    convex_decomposition(p::GeneralPolytope,planes,ids;atol=0)

  The same for a polytope with clipping data, given the bisector planes of its reflex faces
  (see `reflex_faces`) and their ids: the vertices of `p` on the reflex face `ids[i]` must
  have it among their original faces. The ids must be positive.
"""
function convex_decomposition(p::GeneralPolytope,planes,ids;atol=0)
  pieces = [p]
  for (plane,id) in zip(planes,ids)
    previous,pieces = pieces,empty(pieces)
    for piece in previous
      if touches_face(piece,id)
        piece = copy_for_clipping(piece)
        compute_distances!(piece,(plane,),(id,);atol)
        for side in split(piece,id)
          isnothing(side) || push!(pieces,side)
        end
      else
        push!(pieces,piece)
      end
    end
  end
  pieces
end

function touches_face(p::GeneralPolytope,id)
  v_to_f = get_metadata(p).vertex_to_original_faces
  any( v -> isactive(p,v) && id ∈ v_to_f[v], 1:num_vertices(p) )
end

# `p` with its own clipping data; the vertices and the graph, which `split` does not
# modify, are shared
function copy_for_clipping(p::GeneralPolytope{D}) where D
  GeneralPolytope{D}(get_vertex_coordinates(p),get_graph(p),isopen(p),copy(get_metadata(p)))
end

# The (D-2)-faces `faces` of `p` (local ids) as original faces of the vertices of `q`, a
# polytope with the vertices of `p`
function mark_faces!(q::GeneralPolytope{D},p::GeneralPolytope{D},faces) where D
  v_to_f = get_metadata(q).vertex_to_original_faces
  face_to_vertices = get_faces(p,D-2,0)
  for face in faces, v in face_to_vertices[face]
    push!(v_to_f[v],face)
  end
  q
end

"""
    reflex_faces(p::GeneralPolytope{D};tol=1e-10) -> faces, planes

  The reflex (D-2)-faces of `p` (local ids: vertices of a polygon, edges of a polyhedron)
  and, for each, the plane through it that bisects its interior angle. For a polygon in
  space (a face of a polyhedron), the planes are perpendicular to it. A face is reflex if
  the sine of its interior angle is below `-tol`.

  The decision is local to the face (the directions of its two facets there), so that the
  facets of a polyhedron need not be convex.
"""
function reflex_faces(p::GeneralPolytope{2};tol=1e-10)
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
  faces,planes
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

function reflex_faces(p::GeneralPolytope{3};tol=1e-10)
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
  faces,planes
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
