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
  planes = reflex_planes(p;tol)
  q = GeneralPolytope{D}(get_vertex_coordinates(p),get_graph(p),isopen(p),clipping)
  mark_faces!(q,p,get_plane_ids(planes))
  convex_decomposition(q,planes;atol)
end

"""
    convex_decomposition(p::GeneralPolytope,planes::PlaneList;atol=0)

  The same for a polytope with clipping data, given the bisector planes of its reflex faces
  (see `reflex_planes`): the vertices of `p` on the reflex face of each plane must have the
  id of the plane among their original faces. The ids must be positive.
"""
function convex_decomposition(p::GeneralPolytope,planes::PlaneList;atol=0)
  pieces = [p]
  for (plane,id) in zip(planes.planes,planes.ids)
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
