# The kernel of a polytope: the points from which all of it is seen. It is the intersection
# of the half-spaces behind its facets, so it is convex, and it is not empty exactly when
# the polytope is star-shaped. From a point in its interior, the cones over the facets fill
# the polytope without overlapping.
#
# The faces of the polytope must be planar and simple; they need not be convex.

"""
    kernel_polytope(p::GeneralPolytope;atol=0) -> Union{GeneralPolytope,Nothing}

  The kernel of the polygon or polyhedron `p`: `p` clipped by the planes of all its facets
  (`facet_planes`). `nothing` if it is empty. It can have no interior (a face, an edge or
  a point of `p`): see [`kernel_point`](@ref).

  Vertices closer than `atol` to the plane of a facet are taken to be on it; those of the
  facet itself always are.
"""
kernel_polytope(p::GeneralPolytope;atol=0) = kernel_polytope(p,facet_planes(p);atol)

function kernel_polytope(p::GeneralPolytope{D},planes::PlaneList;atol=0) where D
  q = GeneralPolytope{D}(get_vertex_coordinates(p),get_graph(p),isopen(p),tracking)
  vertex_to_facets = get_metadata(q).vertex_to_original_faces
  facet = Ref(0)
  foreach_facet(p) do vertices
    facet[] += 1
    for v in vertices
      push!(vertex_to_facets[v],get_plane_ids(planes)[facet[]])
    end
  end
  compute_distances!(q,planes;atol)
  clip(q,planes;boundary=true)
end

"""
    kernel_point(p::GeneralPolytope;atol=0) -> Union{Point,Nothing}

  A point in the interior of the kernel of `p` (the mean of the vertices of
  [`kernel_polytope`](@ref)): farther than `atol` behind the plane of every facet of `p`.
  `nothing` if there is none, that is, if `p` is not star-shaped or its kernel has no
  interior.
"""
function kernel_point(p::GeneralPolytope;atol=0)
  planes = facet_planes(p)
  kernel = kernel_polytope(p,planes;atol)
  !isnothing(kernel) || return nothing
  X = get_vertex_coordinates(kernel)
  vertices = findall( v -> isactive(kernel,v), 1:num_vertices(kernel) )
  x = sum( v -> X[v], vertices ) / length(vertices)
  all( plane -> signed_distance(x,plane) < -atol, planes.planes ) ? x : nothing
end
