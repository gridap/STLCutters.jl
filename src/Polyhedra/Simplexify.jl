# From polyhedra to simplices: the walk over the faces of a polyhedron (`foreach_face`), the
# triangulation of its boundary (the part on the surface, the part on the facets of the
# background cell) and the tetrahedra of its interior.

"""
    simplexify_boundary(p::Polyhedron,t::GridTopology)

  It generates a simplex mesh of the surface of the polyhedron that touches the
  grid topology.

  It returns the coordinates of the vertices, the connectivities and a mapping
  to the topology facets.
"""
function simplexify_boundary(poly::Polyhedron{3},stl::GridTopology)
  D = 3
  stack = Int32[]
  v_to_pv = get_metadata(poly).vertex_to_parent_vertex
  if isopen(poly)
    v_to_Π = get_metadata(poly).vertex_to_original_faces
  else
    v_to_Π = get_metadata(poly).vertex_to_planes
  end
  facedims = get_facedims(stl)
  facet_list = Int32[]
  istouch = map( i -> falses(length(i)), get_graph(poly) )
  vertex_coordinates = get_vertex_coordinates(poly)
  T = Vector{Int32}[]
  X = empty(vertex_coordinates)
  f_to_stlf = Int32[]
  for v in 1:num_vertices(poly)
    isactive(poly,v) || continue
    for i in 1:length(get_graph(poly)[v])
      !istouch[v][i] || continue
      istouch[v][i] = true
      vcurrent = v
      vnext = get_graph(poly)[v][i]
      vnext ∉ (OPEN,UNSET) || continue
      empty!(facet_list)
      append!( facet_list, v_to_Π[v] )
      filter!( i -> i > 0, facet_list)
      filter!( i -> facedims[i] == num_dims(stl), facet_list)
      filter!( i -> i ∈ v_to_Π[vnext], facet_list )
      while vnext != v
        inext = findfirst( isequal(vcurrent), get_graph(poly)[vnext] )
        inext = ( inext % length( get_graph(poly)[vnext] ) ) + 1
        istouch[vnext][inext] = true
        vcurrent = vnext
        vnext = get_graph(poly)[vnext][inext]
        vnext ∉ (OPEN,UNSET) || break
        filter!( i -> i ∈ v_to_Π[vnext], facet_list )
        !isempty(facet_list) || break
        if v ∉ (vcurrent,vnext)
          kx = (v,vcurrent,vnext)
          k = (1:D) .+ length(X)
          for x in kx
            push!(X,vertex_coordinates[x])
          end
          push!(T,k)
          push!(f_to_stlf,first(facet_list))
        end
      end
    end
  end
  X,T,f_to_stlf
end

function simplexify_boundary(::Nothing,args...)
  nothing,nothing,nothing
end

function simplexify_interior(polys::AbstractVector{<:Polyhedron{Dp,Tp}}) where {Dp,Tp}
  T = Vector{Int32}[]
  X = Point{Dp,Tp}[]
  for poly in polys
    Xi,Ti = simplexify_interior(poly)
    append!(T, map(i->i.+length(X),Ti) )
    append!(X,Xi)
  end
  X,T
end

function simplexify_boundary(
  polys::AbstractVector{<:Polyhedron{Dp,Tp}},
  stl::GridTopology) where {Dp,Tp}

  T = Vector{Int32}[]
  X = Point{Dp,Tp}[]
  f_to_stlf = Int32[]
  for poly in polys
    Xi,Ti,f_to_f_i = simplexify_boundary(poly,stl)
    append!(T, map(i->i.+length(X),Ti) )
    append!(X,Xi)
    append!(f_to_stlf,f_to_f_i)
  end
  X,T,f_to_stlf
end

function simplexify_boundary(::NTuple{N,Nothing},args...) where N
  nothing,nothing,nothing,nothing
end

function simplexify_boundary(p::Tuple,labels::Tuple,stl::GridTopology)
  P = eltype(p[1])
  Dp = num_dims(P)
  Tp = point_eltype(P)
  T = Vector{Int32}[]
  X = Point{Dp,Tp}[]
  f_to_stlf = Int32[]
  f_to_ios = Int8[]
  for (p_i,ios) in zip( p, labels )
    Xi, Ti, f_to_f_i = simplexify_boundary(p_i,stl)
    if !isnothing(Ti)
      append!(T, map(i->i.+length(X),Ti) )
      append!(X,Xi)
      append!(f_to_stlf,f_to_f_i)
      append!(f_to_ios, fill(Int8(ios),length(Ti)) )
    end
  end
  X,T,f_to_stlf,f_to_ios
end

function simplexify_cell_boundary(P::Polyhedron,p::Polytope)
  simplexify_cell_boundary(P,num_facets(p))
end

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

"""
    common_planes!(planes,a,b,c)

  Fill `planes` with the entries common to the lists `a`, `b` and `c`, each once, in the
  order of `a` (as `intersect(a,b,c)`, for short lists and without allocating).
"""
function common_planes!(planes,a,b,c)
  empty!(planes)
  for Π in a
    if Π ∈ b && Π ∈ c && Π ∉ planes
      push!(planes,Π)
    end
  end
  planes
end

function simplexify_cell_boundary(p::Polyhedron,nf::Integer)
  v_to_planes = p.metadata.vertex_to_planes
  is_cell_facet(Π) = -nf ≤ Π < 0
  T = Vector{Int32}[]
  t_to_facet = eltype(eltype(v_to_planes))[]
  planes = eltype(v_to_planes)()
  foreach_face(p) do face
    v1 = face[1]
    for k in 2:length(face)-1
      v2, v3 = face[k], face[k+1]
      common_planes!(planes,v_to_planes[v1],v_to_planes[v2],v_to_planes[v3])
      Π = first(planes)
      if length(planes) == 1 && is_cell_facet(Π)
        push!(T,Int32[v1,v2,v3])
        push!(t_to_facet,abs(Π))
      end
    end
  end
  get_vertex_coordinates(p),T,t_to_facet
end

function simplexify_cell_boundary(
  polys::AbstractVector{<:Polyhedron{Dp,Tp}},
  args...) where {Dp,Tp}

  T = Vector{Int32}[]
  X = Point{Dp,Tp}[]
  c_to_bgf = Int32[]
  for poly in polys
    Xi,Ti,c_to_bgf_i = simplexify_cell_boundary(poly,args...)
    append!(T, map(i->i.+length(X),Ti) )
    append!(X,Xi)
    append!(c_to_bgf,c_to_bgf_i)
  end
  X,T,c_to_bgf
end
