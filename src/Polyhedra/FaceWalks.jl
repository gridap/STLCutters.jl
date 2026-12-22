# The faces of a polytope read from its graph (Gridap's rotation system: for each vertex,
# its neighbours in order): the edges, the faces of a polyhedron, the facets in any
# dimension and the connected components. They work on clipped polytopes too, whose
# vertices are not in any order and can be inactive, which the face tables of Gridap
# (`get_faces(p,d,0)`) do not.

"""
    foreach_face(f,poly::Polyhedron)

  Call `f(face)` for every closed face of `poly`, where `face` lists the vertices around
  it. The vector is reused from one face to the next: copy it to keep it.

  The faces are the orbits of the rotation system stored in the graph of `poly`: after the
  edge `(a,b)` comes the edge from `b` to the neighbour of `b` that follows `a`. Each face
  is visited once, starting at its first vertex in the numbering of `poly` (so in the order
  of `simplexify_surface`). Faces interrupted by an open or unset edge are skipped.
"""
function foreach_face(f,poly::Polyhedron)
  graph = get_graph(poly)
  # the edge leaving `v` towards its `i`-th neighbour has the id `first_edge[v]+i`
  first_edge = zeros(Int,num_vertices(poly)+1)
  for v in 1:num_vertices(poly)
    first_edge[v+1] = first_edge[v] + length(graph[v])
  end
  visited = falses(first_edge[end])
  face = Int32[]
  for v in 1:num_vertices(poly)
    isactive(poly,v) || continue
    for i in eachindex(graph[v])
      !visited[first_edge[v]+i] || continue
      visited[first_edge[v]+i] = true
      empty!(face)
      push!(face,v)
      vcurrent, vnext = v, graph[v][i]
      while vnext ∉ (v,OPEN,UNSET)
        push!(face,vnext)
        inext = findfirst(isequal(vcurrent),graph[vnext])
        inext = ( inext % length(graph[vnext]) ) + 1
        visited[first_edge[vnext]+inext] = true
        vcurrent, vnext = vnext, graph[vnext][inext]
      end
      vnext == v && f(face)
    end
  end
end

# `f(v,w)` for every edge of `p`, once, with `v < w`
function foreach_edge(f,p::GeneralPolytope)
  graph = get_graph(p)
  for v in 1:num_vertices(p), w in graph[v]
    v < w && f(Int32(v),w)
  end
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
