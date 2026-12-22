# Simplices that fill a polytope, all of them inside it: each convex component of its convex
# decomposition is a cone from one of its vertices over the facets that do not contain it.
# And the quadrature built on them: positive weights and all the points inside, which
# Gridap's default on a polytope (a cone from one vertex of the whole polytope, with signed
# weights) does not give when the polytope is not star-shaped from that vertex.

"""
    interior_quadrature(p::GeneralPolytope,degree;kwargs...) -> PolytopalQuadrature

  Quadrature of the given `degree` on the polygon or polyhedron `p`, convex or not, with
  all its points inside `p` and no negative weight: a simplex quadrature on each of
  `interior_simplices(p;kwargs...)`.
"""
function interior_quadrature(p::GeneralPolytope{D},degree;kwargs...) where D
  coords,simplices = interior_simplices(p;kwargs...)
  PolytopalQuadrature(Quadrature(simplex_polytope(Val{D}()),degree),simplices,coords)
end

"""
    interior_simplices(p::GeneralPolytope;kwargs...) -> coords, simplices

  Simplices (triangles, tetrahedra) that cover the polygon or polyhedron `p` without
  overlapping, each given by its vertices in `coords`. They have the orientation of `p`.
  `kwargs` are those of `convex_decomposition`.

  No simplex has two vertices at the same place, but a simplex can be flat (no measure)
  when vertices of a convex piece are aligned.
"""
function interior_simplices(p::GeneralPolytope;kwargs...)
  coords = empty(get_vertex_coordinates(p))
  simplices = Vector{Int32}[]
  for piece in convex_decomposition(p;kwargs...)
    cone_simplices!(simplices,piece,length(coords))
    append!(coords,get_vertex_coordinates(piece))
  end
  coords,simplices
end

# The cones of the components of `p`, each of them convex, appended to `simplices` with the
# vertex ids shifted by `offset`. Vertices with the same parent are at the same place: the
# facets through the apex or one of its copies, and the simplices with two such vertices,
# have no measure and are left out.
function cone_simplices!(simplices,p::GeneralPolytope{D},offset::Integer) where D
  parent = get_metadata(p).vertex_to_parent_vertex
  apex = component_first_vertices(p)
  foreach_facet(p) do facet
    a = apex[first(facet)]
    any( v -> parent[v] == parent[a], facet ) && return
    foreach_fan_simplex(facet,parent) do simplex
      push!(simplices,Int32[ a+offset, (simplex .+ offset)... ])
    end
  end
  simplices
end

# For each vertex, the first vertex of its connected component (0 if the vertex is inactive)
function component_first_vertices(p::GeneralPolytope)
  graph = get_graph(p)
  first_vertex = zeros(Int32,num_vertices(p))
  stack = Int32[]
  for v in 1:num_vertices(p)
    (isactive(p,v) && first_vertex[v] == 0) || continue
    first_vertex[v] = v
    push!(stack,v)
    while !isempty(stack)
      for w in graph[pop!(stack)]
        if w ∉ (UNSET,OPEN) && first_vertex[w] == 0
          first_vertex[w] = v
          push!(stack,w)
        end
      end
    end
  end
  first_vertex
end

# `f(facet)` for every facet of `p`, as the list of its vertices: the edges (vertex, next)
# of a polygon, the faces of a polyhedron
function foreach_facet(f,p::GeneralPolytope{2})
  graph = get_graph(p)
  for v in 1:num_vertices(p)
    isactive(p,v) && f((Int32(v),graph[v][2]))
  end
end

foreach_facet(f,p::GeneralPolytope{3}) = foreach_face(f,p)

# `f(simplex)` for the simplices of a convex facet: the edge itself, the triangles of the
# fan of a face from its first vertex
function foreach_fan_simplex(f,edge::NTuple{2},parent)
  v,w = edge
  parent[v] ≠ parent[w] && f(edge)
  nothing
end

function foreach_fan_simplex(f,face::AbstractVector,parent)
  u = first(face)
  for i in 2:length(face)-1
    v,w = face[i],face[i+1]
    if parent[u] ≠ parent[v] && parent[v] ≠ parent[w] && parent[w] ≠ parent[u]
      f((u,v,w))
    end
  end
end
