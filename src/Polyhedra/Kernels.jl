# The kernel of a polytope: the points from which all of it is seen. It is the intersection
# of the half-spaces behind its facets, so it is convex, and it is not empty exactly when
# the polytope is star-shaped. From a point in its interior, the cones over the facets fill
# the polytope without overlapping.
#
# The faces of the polytope must be planar and simple; they need not be convex.

"""
    kernel_polytope(p::GeneralPolytope;atol=0) -> Union{GeneralPolytope,Nothing}

  The kernel of the polygon or polyhedron `p`: `p` clipped by the planes of all its facets.
  `nothing` if it is empty. It can have no interior (a face, an edge or a point of `p`):
  see [`kernel_point`](@ref).

  Vertices closer than `atol` to the plane of a facet are taken to be on it; those of the
  facet itself always are.
"""
function kernel_polytope(p::GeneralPolytope{D};atol=0) where D
  facets,planes = facet_planes(p)
  q = GeneralPolytope{D}(get_vertex_coordinates(p),get_graph(p),isopen(p),tracking)
  vertex_to_facets = get_metadata(q).vertex_to_original_faces
  for (facet,vertices) in enumerate(facets), v in vertices
    push!(vertex_to_facets[v],facet)
  end
  ids = 1:length(planes)
  compute_distances!(q,planes,ids;atol)
  clip(q,ids;boundary=true)
end

"""
    kernel_point(p::GeneralPolytope;atol=0) -> Union{Point,Nothing}

  A point in the interior of the kernel of `p` (the mean of the vertices of
  [`kernel_polytope`](@ref)): farther than `atol` behind the plane of every facet of `p`.
  `nothing` if there is none, that is, if `p` is not star-shaped or its kernel has no
  interior.
"""
function kernel_point(p::GeneralPolytope;atol=0)
  kernel = kernel_polytope(p;atol)
  !isnothing(kernel) || return nothing
  x = vertex_mean(kernel)
  _,planes = facet_planes(p)
  all( plane -> signed_distance(x,plane) < -atol, planes ) ? x : nothing
end

# The mean of the vertices of a clipped polytope, those at the same place counted once
function vertex_mean(p::GeneralPolytope)
  X = get_vertex_coordinates(p)
  parent = get_metadata(p).vertex_to_parent_vertex
  vertices = filter( v -> isactive(p,v) && parent[v] == v, 1:num_vertices(p) )
  sum( v -> X[v], vertices ) / length(vertices)
end

# The facets of `p`, each as its vertices, and their planes, with the normal outwards
function facet_planes(p::GeneralPolytope{2})
  X,graph = get_vertex_coordinates(p),get_graph(p)
  normal = polygon_normal(p)
  facets,planes = NTuple{2,Int32}[],empty_planes(p)
  for v in 1:num_vertices(p)
    isactive(p,v) || continue
    next = graph[v][2]
    push!(facets,(v,next))
    push!(planes,Plane(X[v],outward(normal,normalize(X[next]-X[v]))))
  end
  facets,planes
end

function facet_planes(p::GeneralPolytope{3})
  X = get_vertex_coordinates(p)
  facets = get_faces(p,2,0)
  orientation = sign(signed_volume(p))
  planes = empty_planes(p)
  for (vertices,normal) in zip(facets,get_facet_normal(p))
    push!(planes,Plane(X[first(vertices)],orientation*normal))
  end
  facets,planes
end
