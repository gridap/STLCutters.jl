# `split` of a polytope by a plane into its two sides and `clip` by one or several planes,
# from the distances of the vertices to the planes (`compute_distances!`).
#
# In any dimension: polygons by lines, polyhedra by planes ("plane" below is a hyperplane).
# The faces of the polytope must be planar and simple; they need not be convex.

"""
    clip(p::GeneralPolytope,planes;kwargs...) -> GeneralPolytope

  It clips a polytope (polygon or polyhedron) by the halfspace of a plane or a set of planes.

  # Optional keyword arguments
  * `inside::Bool=true`: It clips the polyhedron by the inside ourside of the union of halfspace.
  * `inout::Vector{Bool}=trues(length(planes))`: In reverses the halfspaces with `inside[i]=false`.
  * `boundary::nothing`:
      * If `boundary=true`, it preserves the vertices on the planes (zero distance)
      * If `boundary=false`, it removes the vertices on the planes (zero distance)
      * If `boundary=nothing`, it preserves the vertices on the planes if the normal of the plane points inwards.
"""
function clip(poly::GeneralPolytope,planes::PlaneList;kwargs...)
  clip(poly,planes.ids;inout=planes.interior_is_negative,kwargs...)
end

function clip(poly::GeneralPolytope,Π;inside=true,inout=trues(length(Π)),boundary=nothing)
  p = poly
  for (i,Πi) in enumerate(Π)
    side = inside == inout[i] ? :left : :right
    p = clip(p,Πi,side;boundary)
    !isnothing(p) || break
  end
  p
end

function split_overlapping(p::GeneralPolytope,Π)
  p⁻ = clip(p,Π,:left,boundary=true)
  p⁺ = clip(p,Π,:right,boundary=true)
  p⁻,p⁺
end

function clip(p::GeneralPolytope,Π,side;boundary::Union{Nothing,Bool}=nothing,invert=false)
  @assert side ∈ (:right,:left)
  if boundary === nothing
    p⁻,p⁺ = split(p,Π,side;invert)
    p  = side == :left ? p⁻ : p⁺
  else
    invert = false
    if side == :right && !boundary
      invert = true
      side = :left
    elseif side == :left && boundary
      invert = true
      side = :right
    end
    p = clip(p,Π,side;invert)
  end
  p
end

"""
    split(p::GeneralPolytope,plane;kwargs...)

  It splits a polytope (polygon or polyhedron) by a plane into two polytopes.

  It returns a tuple of `Union{GeneralPolytope,Nothing}`.
  If one side is empty, it returns `nothing` for that side.

  # Optional keyword arguments
  * `side::Symbol=:both`: It returns `:both` sides, the `:left` side, or the `:right` side
  * `invert::Bool=false`: It inverts the plane
"""
function split(p::GeneralPolytope,Π,side=:both;invert=false)
  @assert side ∈ (:both,:left,:right)
  distances = get_plane_distances(get_metadata(p),Π)
  distances = invert ? -distances : distances
  smin = Inf
  smax = -Inf
  for v in 1:num_vertices(p)
    isactive(p,v) || continue
    smin = min(smin,distances[v])
    smax = max(smax,distances[v])
  end
  if smin ≥ 0
    return nothing,p
  end
  if smax < 0
    if has_coplanars(get_metadata(p),Π)
      add_plane!(get_metadata(p),Π)
    end
    return p,nothing
  end
  ≶ = side ∈ (:both,:left) ? (≥) : (<)
  cut_edges = find_cut_edges(p,distances,≶)
  new_vertices = empty( get_vertex_coordinates(p) )
  in_graph = _copy(get_graph(p))
  if side == :both
    out_graph = _copy(get_graph(p))
  end
  data = copy_with_room( get_metadata(p), length(cut_edges) )
  D = num_dims(p)
  for (v,i,vneig) in cut_edges
    vertex = compute_intersection(p[v],distances[v],p[vneig],distances[vneig])
    push!( new_vertices, vertex )
    add_vertex!(data,v,vneig,Π)
    push!( in_graph, fill(UNSET,D) )
    in_graph[v][i] = num_vertices(p) + length(new_vertices)
    in_graph[end][1] = v
    if side == :both
      push!( out_graph, fill(UNSET,D) )
      ineig = findfirst( isequal(v), get_graph(p)[vneig] )
      out_graph[vneig][ineig] = num_vertices(p) + length(new_vertices)
      out_graph[end][1] = vneig
    end
  end
  if side == :both
    p_out = split_postprocess!(out_graph,copy(data),new_vertices,cut_edges,p,distances,(<))
  else
    p_out = nothing
  end
  p_in = split_postprocess!(in_graph,data,new_vertices,cut_edges,p,distances,(≶))
  p⁻ = side ≠ :right ? p_in : p_out
  p⁺ = side ≠ :right ? p_out : p_in
  p⁻,p⁺
end

"""
    find_cut_edges(p::GeneralPolytope,distances,≶) -> Vector of (v,i,vneig)

  The edges of `p` crossed by a plane, given the `distances` of the vertices to it: `v` is
  on the side that is kept (`!(distances[v] ≶ 0)`), its `i`-th neighbour `vneig` on the
  side that is removed. A new vertex is created on each of them.
"""
function find_cut_edges(p::GeneralPolytope,distances,(≶)::Function)
  cut_edges = Tuple{Int32,Int32,Int32}[]
  for v in 1:num_vertices(p)
    isactive(p,v) || continue
    distances[v] ≶ 0 && continue
    for (i,vneig) in enumerate( get_graph(p)[v] )
      vneig ∉ (UNSET,OPEN) || continue
      distances[vneig] ≶ 0 || continue
      push!(cut_edges,(v,i,vneig))
    end
  end
  cut_edges
end

"""
    compute_distances!(p::GeneralPolytope,planes,plane_ids[;atol=0])

  Compute the distances from the vertices of the polytope to each plane of
  the list `planes`. If the distance is below `atol`, it sets the distance to
  zero.
"""
function compute_distances!(p::GeneralPolytope,planes::PlaneList;kwargs...)
  compute_distances!(p,planes.planes,planes.ids;kwargs...)
end

function compute_distances!(p::GeneralPolytope,Π,faces;atol=0)
  data = get_metadata(p)
  v_to_f = get_metadata(p).vertex_to_original_faces
  Π_to_v_to_d = get_plane_distances(data)
  Π_ids = get_plane_ids(data)
  Π_to_rΠ = data.plane_to_ref_plane
  num_Π = length(Π_ids)
  append!(Π_ids,faces)
  append!(Π_to_rΠ,fill(UNSET,length(faces)))
  append!(Π_to_v_to_d, [ zeros(num_vertices(p)) for _ in faces ] )
  for (i,(Πi,fi)) in enumerate(zip(Π,faces))
    v_to_d = Π_to_v_to_d[i+num_Π]
    for v in 1:num_vertices(p)
      if fi ∈ v_to_f[v]
        dist = 0.0
      else
        dist = signed_distance(p[v],Πi)
        if abs(dist) < atol
          dist = 0.0
        end
      end
      v_to_d[v] = dist
    end
  end
end

@inline function split_postprocess!(
  graph,data,new_vertices,cut_edges,input_poly::GeneralPolytope{D},distances,(≶)::F) where {D,F}

  complete_graph!(graph,input_poly,new_vertices,cut_edges,distances,(≶))
  orient_new_vertices!(graph,input_poly)
  disconnect_graph!(graph,num_vertices(input_poly),distances,(≶))
  add_open_vertices!(graph,input_poly)
  vertices = [input_poly.vertices;new_vertices]
  update_data!(data,graph,num_vertices(input_poly))
  poly = GeneralPolytope{D}(vertices,graph,isopen(input_poly),data)
  compact!(poly)
end

# Closing the faces that the plane crosses
#
# `graph` is the graph of the polytope `p` where every cut edge ends, on the side that is
# kept, at a new vertex (the crossing), whose other slots are still unset. Each crossing x
# is now joined to its partner y on the face that the walk from x into the kept side goes
# around: `graph[x][end] = y`, `graph[y][2] = x`.
#
# The kept part of the boundary of that face goes from x to the next crossing, y₁. If the
# face has no other crossing, y₁ is the partner: always so for a convex face. A non-convex
# face can be crossed more than twice, and then the boundary does not say who the partner
# is (a U cut across its arms and two nested arches cut at their feet have the same
# boundary pattern and opposite pairings): the chords that close the kept part are the
# stretches of the cut line inside the face, i.e. the crossings sorted along the line and
# paired 1–2, 3–4, …
#
# Faces that reach the open boundary of a surface keep the pairing along the boundary.
function complete_graph!(graph,p::GeneralPolytope,new_vertices,cut_edges,distances,(≶)::F) where F
  nv = num_vertices(p)
  for x in nv+1:length(graph)
    y = next_vertex(graph,nv,x)
    y ∉ (UNSET,OPEN) || continue
    z = next_crossing(graph,p,cut_edges,distances,(≶),y)
    if z ∉ (x,UNSET) # more than two crossings: rare, the only case that allocates
      crossings = Int[]
      if face_crossings!(crossings,graph,p,cut_edges,distances,(≶),x)
        y = partner_along_line(x,crossings,p,new_vertices,cut_edges,distances)
      end
    end
    graph[x][end] = y
    graph[y][2] = x
  end
end

"""
    next_crossing(graph,p,cut_edges,distances,≶,y)

  The crossing that follows the crossing `y` around the face on which the kept part of the
  boundary ends at `y`: the walk goes on through the part of the face that is removed
  (vertices with `distances[v] ≶ 0`), in the graph of `p`. `UNSET` if it reaches the open
  boundary of a surface.
"""
function next_crossing(graph,p::GeneralPolytope,cut_edges,distances,(≶)::F,y::Integer) where F
  G = get_graph(p)
  v,_,vneig = cut_edges[y-num_vertices(p)]
  u = graph[y][1]
  w = u == v ? vneig : v
  while distances[w] ≶ 0
    i = findfirst(isequal(u),G[w])
    u,w = w,G[w][ i % length(G[w]) + 1 ]
    w ∉ (UNSET,OPEN) || return UNSET
  end
  graph[w][ findfirst(isequal(u),G[w]) ]
end

# All the crossings of the face that the walk from the crossing x goes around. Returns
# whether the face is closed (false if the walk reaches the open boundary of a surface).
function face_crossings!(crossings,graph,p::GeneralPolytope,cut_edges,distances,(≶)::F,x::Integer) where F
  empty!(crossings)
  c = x
  while true
    push!(crossings,c)
    c = next_vertex(graph,num_vertices(p),c)
    c ∉ (UNSET,OPEN) || return false
    push!(crossings,c)
    c = next_crossing(graph,p,cut_edges,distances,(≶),c)
    c ≠ UNSET || return false
    c ≠ x || return true
  end
end

# The partner of x among the crossings of a face: sorted along the cut line, 1–2, 3–4, …
#
# Vertices on the plane are on its positive side (as in `split`), that is, the plane is
# moved by an infinitesimal ε to the negative side: two crossings at the same point (the
# edges at a vertex on the plane) are ordered by the first-order term of their position in ε.
function partner_along_line(x,crossings,p::GeneralPolytope,new_vertices,cut_edges,distances)
  nv = num_vertices(p)
  X = get_vertex_coordinates(p)
  position(c) = new_vertices[c-nv]
  function velocity(c) # of the crossing when the plane moves to the negative side
    a,_,b = cut_edges[c-nv]
    a,b = distances[a] < 0 ? (a,b) : (b,a)
    (X[a]-X[b]) / (distances[b]-distances[a])
  end
  extent(k) = maximum(c->position(c)[k],crossings) - minimum(c->position(c)[k],crossings)
  k = argmax(ntuple(extent,length(position(x))))
  sort!(crossings,by=c->(position(c)[k],velocity(c)[k]))
  i = findfirst(isequal(x),crossings)
  crossings[ isodd(i) ? i+1 : i-1 ]
end

# The two neighbours of a vertex of a polygon are [previous, next] (a rotation system says
# nothing about the orientation in 2D). `complete_graph!` leaves a new vertex as [the vertex
# of its edge that is kept, its partner]: right if the new vertex follows the kept one,
# reversed here if it precedes it.
orient_new_vertices!(graph,p::GeneralPolytope) = graph

function orient_new_vertices!(graph,p::GeneralPolytope{2})
  for x in num_vertices(p)+1:length(graph)
    v = graph[x][1]
    if graph[v][1] == x
      reverse!(graph[x])
    end
  end
  graph
end

function disconnect_graph!(edge_graph,num_vertices,distances,(≶)::Function)
  for i in 1:num_vertices
    if distances[i] ≶ 0
      edge_graph[i] = empty!( edge_graph[i] )
    end
  end
end

function update_data!(data,graph,num_vertices)
  v_to_pv = data.vertex_to_parent_vertex
  v_to_pe = data.vertex_to_parent_edge
  Π_to_v_to_d = get_plane_distances(data)
  for v in num_vertices+1:length(graph)
    v_to_pv[v] == v || continue
    for vnext in num_vertices+1:length(graph)
      v_to_pv[vnext] == vnext || continue
      if v_to_pe[v] == v_to_pe[vnext] && v_to_pe[v] ≠ (UNSET,UNSET)
        v_to_pv[vnext] = v
        for v_to_d in Π_to_v_to_d
          v_to_d[v] = v_to_d[v_to_pv[v]]
        end
      end
    end
  end
end

function next_vertex(edge_graph::Vector,num_vertices::Integer,vstart::Integer)
  vcurrent = vstart
  vnext = first( edge_graph[vcurrent] )
  while vnext ≤ num_vertices && vnext ∉ (UNSET,OPEN)
    i = findfirst( isequal(vcurrent), edge_graph[vnext] )
    vcurrent = vnext
    inext = ( i % length( edge_graph[vcurrent] ) ) + 1
    vnext = edge_graph[vcurrent][ inext ]
  end
  vnext
end

function compute_intersection(p1::Point,d1::Real,p2::Point,d2::Real)
  ( p1*(abs(d2))+p2*(abs(d1)) ) / ( abs(d1) + abs(d2) )
end

function _intersect(a::AbstractVector{T},b::AbstractVector{T}) where T
  n = count(in(a),b)
  r = Vector{T}(undef,n)
  n = 0
  for i in a
    if i ∈ b
      n += 1
      r[n] = i
    end
  end
  r
end

# The planes (or original faces) of a vertex created on the edge (v1,v2), whose ends are at
# the distances d1 and d2 of the cutting plane, from the `lists` of the vertices: see
# `VertexIncidences`
function inherited(::PolyhedronData{EdgeIncidences},lists,v1,v2,d1,d2)
  _intersect(lists[v1],lists[v2])
end

function inherited(::PolyhedronData{PointIncidences},lists,v1,v2,d1,d2)
  iszero(d1) ? copy(lists[v1]) : iszero(d2) ? copy(lists[v2]) : _intersect(lists[v1],lists[v2])
end

function add_vertex!(data::PolyhedronData,v1::Integer,v2::Integer,Πid::Integer)
  v_to_Π = data.vertex_to_planes
  v_to_f = data.vertex_to_original_faces
  v_to_pv = data.vertex_to_parent_vertex
  v_to_pe = data.vertex_to_parent_edge
  Π_to_v_to_d = get_plane_distances(data)
  Π_to_id = get_plane_ids(data)
  i = findfirst(isequal(Πid),Π_to_id)
  d1 = Π_to_v_to_d[i][v1]
  d2 = Π_to_v_to_d[i][v2]
  Πs = inherited(data,v_to_Π,v1,v2,d1,d2)
  fs = inherited(data,v_to_f,v1,v2,d1,d2)
  pe = (v_to_pv[v1],v_to_pv[v2])
  Πid ∈ Πs || push!( Πs, Πid )
  push!( v_to_Π, Πs )
  push!( v_to_f, fs )
  push!( v_to_pe, pe)
  pv = iszero(d1) ? v_to_pv[v1] : length(v_to_pv)+1
  pv = iszero(d2) ? v_to_pv[v2] : pv
  push!(v_to_pv,pv)
  @assert d1 ≠ d2
  ref_i = data.plane_to_ref_plane[i]
  for i in 1:length(Π_to_v_to_d)
    v_to_d = Π_to_v_to_d[i]
    if pv ≠ length(v_to_pv)
      dist = v_to_d[pv]
    elseif ref_i == UNSET || data.plane_to_ref_plane[i] ∈ (UNSET,i)
      if Π_to_id[i] == Πid
        dist = 0.0
      else
        dist = (d1*v_to_d[v2]-d2*v_to_d[v1])/(d1-d2)
      end
    else
      j = data.plane_to_ref_plane[i]
      @assert abs(j) < i
      dist = sign(j) * Π_to_v_to_d[abs(j)][end]
    end
    push!(v_to_d,dist)
  end
  data
end
