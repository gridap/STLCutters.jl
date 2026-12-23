# Polyhedra as rotation systems (Gridap's `GeneralPolytope`: vertices and, for each vertex,
# its neighbours in order) with the data that clipping needs, `PolyhedronData`: the planes
# each vertex lies on, the STL faces it comes from, its parents, and the distances of every
# vertex to every plane. Construction (from a cell, from a surface), copies, restriction,
# measures and queries.

# The data a polyhedron carries to be clipped, and its construction

const OPEN = -1

"""
    abstract type VertexIncidences

  What is recorded for a vertex created by a cut at an end of its edge that lies on the
  cutting plane (a copy of that end, at the same place), in the lists of planes and of
  original faces of the vertices of a polytope:

  * `EdgeIncidences`: the planes and faces common to both ends of the edge, as for any
    other new vertex. The lists then say which faces of the cut polytope the vertex is a
    corner of: what the STL cut reads the faces of its pieces from.
  * `PointIncidences`: all the planes and faces of the end it copies. The lists then say
    everything the point lies on, whichever piece it ends up in: what is needed to track
    where each cut point comes from (the faces of an immersed mesh, the planes that define
    a vertex of a conforming cut).

  Chosen when the polytope is built: `metadata=clipping` (`EdgeIncidences`) or
  `metadata=tracking` (`PointIncidences`).
"""
abstract type VertexIncidences end
struct EdgeIncidences <: VertexIncidences end
struct PointIncidences <: VertexIncidences end

"""
    PolyhedronData

  Metadata for `Gridap.ReferenceFEs.GeneralPolytope` that serves for performing geometrical
  operations.

  The metadata stores the following information:
    * `vertex_to_planes`: A list of planes that intersect each vertex.
    * `vertex_to_original_faces`: A list of d-faces of the original polytope or STL
    * `vertex_to_parent_vertex`: It maps a vertex to a vertex that has the same coordinates
    * `vertex_to_parent_edge`: It maps a vertex a vertex pair that generated that vertex
    * `plane_to_vertex_to_distances`: A list of distances from each plane to each vertex
    * `plane_to_ref_plane`: It maps a plane to a plane that (almost) co-planar
    * `plane_to_ids`: It maps the plane to the plane id

  The parameter `I<:VertexIncidences` says what a copy of a vertex lying on a cutting plane
  inherits from it (see `VertexIncidences`).
"""
struct PolyhedronData{I<:VertexIncidences}
  vertex_to_planes::Vector{Vector{Int32}}
  vertex_to_original_faces::Vector{Vector{Int32}}
  vertex_to_parent_vertex::Vector{Int32}
  vertex_to_parent_edge::Vector{Tuple{Int32,Int32}}
  plane_to_vertex_to_distances::Vector{Vector{Float64}}
  plane_to_ref_plane::Vector{Int32}
  plane_to_ids::Vector{Int32}
end

# Requests for clipping data when a polytope is built (`metadata=clipping`), one per kind of
# `VertexIncidences`
struct ClipPolytopeData{I<:VertexIncidences} end

const clipping = ClipPolytopeData{EdgeIncidences}()
const tracking = ClipPolytopeData{PointIncidences}()

function GeneralPolytope{D}(t::GridTopology{Dc,D};metadata=nothing) where {Dc,D}
  graph = compute_graph(t)
  X = get_vertex_coordinates(t)
  isopen = is_open_surface(t)
  p = GeneralPolytope{D}(X,graph;isopen,metadata)
  set_polytope_data!(p,t,metadata)
  p
end

function GeneralPolytope{D}(
    vertices::Vector{<:Point},
    graph::Vector{Vector{Int32}},
    isopen::Bool,
    ::ClipPolytopeData{I}) where {D,I}

  data = polyhedron_data(I,length(vertices))
  GeneralPolytope{D}(vertices,graph,isopen,data)
end

function set_polytope_data!(p::GeneralPolytope,t::GridTopology,::Nothing)
  p
end

function set_polytope_data!(p::GeneralPolytope,t::GridTopology,::ClipPolytopeData)
  set_original_faces!(p,t)
  p
end

function generate_polytope_data(p::Polytope,::ClipPolytopeData{I}) where I
  polyhedron_data(I,p)
end

function polyhedron_data(::Type{I},num_vertices::Integer) where I
  v_to_Π = [ Int32[] for _ in 1:num_vertices ]
  v_to_of = [ Int32[] for _ in 1:num_vertices ]
  v_to_v = collect(1:num_vertices)
  v_to_e = fill((UNSET,UNSET),num_vertices)
  Π_to_v_to_d = Vector{Int32}[]
  Π_to_rΠ = Int32[]
  Π_to_id = Int32[]
  args = v_to_Π, v_to_of, v_to_v, v_to_e, Π_to_v_to_d, Π_to_rΠ, Π_to_id
  PolyhedronData{I}(args...)
end

function polyhedron_data(::Type{I},p::Polytope) where I
  v_to_Π = map( i-> Int32.(i), -get_faces(p,0,num_dims(p)-1) )
  v_to_of = [ Int32[] for _ in 1:num_vertices(p) ]
  v_to_v = Int32.(collect(1:num_vertices(p)))
  v_to_e = fill((Int32(UNSET),Int32(UNSET)),num_vertices(p))
  Π_to_v_to_d = Vector{Int32}[]
  Π_to_rΠ = Int32[]
  Π_to_id = Int32[]
  args = v_to_Π, v_to_of, v_to_v, v_to_e, Π_to_v_to_d, Π_to_rΠ, Π_to_id
  PolyhedronData{I}(args...)
end

function set_original_faces!(p::GeneralPolytope,a...)
  set_original_faces!(get_metadata(p),a...)
  p
end

function set_original_faces!(data::PolyhedronData,stl::GridTopology)
  Dc = num_dims(stl)
  v_to_f = data.vertex_to_original_faces
  for d in 0:Dc
    offset = get_offset(stl,d)
    _v_to_f = get_faces(stl,0,d)
    c = array_cache(_v_to_f)
    for v in 1:length(v_to_f)
      append!( v_to_f[v], map( i -> i.+offset, getindex!(c,_v_to_f,v) ) )
    end
  end
  data
end

function compute_graph(stl::GridTopology{2})
  @notimplementedif only(get_polytopes(stl)) ≠ TRI
  D = 2
  v_to_e = get_faces(stl,0,1)
  v_to_f = get_faces(stl,0,D)
  f_to_v = get_faces(stl,D,0)
  ec = array_cache(v_to_e)
  fc = array_cache(v_to_f)
  vc = array_cache(f_to_v)
  graph = [ Int32[] for _ in 1:num_vertices(stl) ]
  for v in 1:num_vertices(stl)
    vfacets = getindex!(fc,v_to_f,v)
    !isempty(vfacets) || continue
    f0 = first(vfacets)
    fnext = f0
    while true
      i = findfirst(isequal(v), getindex!(vc,f_to_v,fnext) )
      inext = i == D+1 ? 1 : i+1
      vnext = getindex!(vc,f_to_v,fnext)[inext]
      push!(graph[v],vnext)
      faces = getindex!(fc,v_to_f,vnext)
      i = findfirst( f -> f ≠ fnext && v ∈ getindex!(vc,f_to_v,f), faces )
      fnext = isnothing(i) ? UNSET : faces[i]
      fnext ≠ UNSET || break
      fnext ≠ f0 || break
    end
    if fnext == UNSET
      n_edges = length( getindex!(ec,v_to_e,v) )
      if length(graph[v]) < n_edges
        v0 = first(graph[v])
        fnext = f0
        while fnext ≠ UNSET
          i = findfirst(isequal(v), getindex!(vc,f_to_v,fnext) )
          inext = i == 1 ? D+1 : i-1
          vnext = getindex!(vc,f_to_v,fnext)[inext]
          pushfirst!(graph[v],vnext)
          faces = getindex!(fc,v_to_f,vnext)
          i = findfirst( f -> f ≠ fnext && v ∈ getindex!(vc,f_to_v,f), faces )
          fnext = isnothing(i) ? UNSET : faces[i]
        end
        @assert length(graph[v]) == n_edges
      end
      push!(graph[v],OPEN)
    end
  end
  check_polytope_graph(graph) || error("Unable to build vertex-edge graph")
  graph
end

function add_open_vertices!(graph,poly::GeneralPolytope)
  if isopen(poly)
    for v in num_vertices(poly)+1:length(graph)
      if UNSET ∉ graph[v]
        push!(graph[v],graph[v][end])
        graph[v][end-1] = OPEN
      end
    end
  end
end

function restrict(poly::Polyhedron,stl::GridTopology,stl_facets)
  cell_to_nodes = get_cell_vertices(stl)
  c = array_cache(cell_to_nodes)
  nodes = Int32[]
  for f in stl_facets
    for n in getindex!(c,cell_to_nodes,f)
      if n ∉ nodes
        push!(nodes,n)
      end
    end
  end
  sort!(nodes)
  restrict(poly,nodes)
end

function restrict(p::Polyhedron,nodes)
  graph = get_graph(p)[nodes]
  f = i -> Int32( i ∈ nodes ? findfirst(isequal(i),nodes) : OPEN )
  graph = map(i->map(f,i),graph)
  data = restrict(get_metadata(p),nodes)
  vertices = get_vertex_coordinates(p)[nodes]
  isopen = true
  Polyhedron(vertices,graph,isopen,data)
end

function restrict(data::PolyhedronData,nodes)
  v_to_Π = data.vertex_to_planes[nodes]
  v_to_of = data.vertex_to_original_faces[nodes]
  v_to_v = collect(1:length(nodes))
  v_to_e = fill((UNSET,UNSET),length(nodes))
  Π_to_rΠ = copy(data.plane_to_ref_plane)
  Π_to_id = copy(data.plane_to_ids)
  _Π_to_v_to_d = data.plane_to_vertex_to_distances
  Π_to_v_to_d = [ _Π_to_v_to_d[i][nodes] for i in 1:length(Π_to_id) ]
  args = v_to_Π, v_to_of, v_to_v, v_to_e, Π_to_v_to_d, Π_to_rΠ, Π_to_id
  typeof(data)(args...)
end

# Copies and compaction

function Base.copy(data::PolyhedronData)
  v_to_Π = copy(data.vertex_to_planes)
  v_to_of = copy(data.vertex_to_original_faces)
  v_to_pv = copy(data.vertex_to_parent_vertex)
  v_to_pe = copy(data.vertex_to_parent_edge)
  Π_to_v_to_dist = _copy(data.plane_to_vertex_to_distances)
  Π_to_ref_Π = copy(data.plane_to_ref_plane)
  Π_to_id = copy(data.plane_to_ids)
  args = v_to_Π, v_to_of, v_to_pv, v_to_pe, Π_to_v_to_dist, Π_to_ref_Π, Π_to_id
  typeof(data)(args...)
end

function _copy(a::AbstractVector{<:AbstractVector})
  [ copy(i) for i in a ]
end

"""
    copy_with_room(data::PolyhedronData,n::Integer)

  A copy of `data` (as `copy(data)`) whose per-vertex arrays can take `n` more vertices
  without being reallocated.
"""
function copy_with_room(data::PolyhedronData,n::Integer)
  with_room(a) = append!( sizehint!(empty(a),length(a)+n), a )
  v_to_Π = with_room(data.vertex_to_planes)
  v_to_of = with_room(data.vertex_to_original_faces)
  v_to_pv = with_room(data.vertex_to_parent_vertex)
  v_to_pe = with_room(data.vertex_to_parent_edge)
  Π_to_v_to_dist = map(with_room,data.plane_to_vertex_to_distances)
  Π_to_ref_Π = copy(data.plane_to_ref_plane)
  Π_to_id = copy(data.plane_to_ids)
  args = v_to_Π, v_to_of, v_to_pv, v_to_pe, Π_to_v_to_dist, Π_to_ref_Π, Π_to_id
  typeof(data)(args...)
end

function compact!(p::GeneralPolytope)
  ids = findall(i->!isactive(p,i),1:num_vertices(p))
  old_to_new = fill(UNSET,num_vertices(p))
  new = 0
  for i in 1:num_vertices(p)
    isactive(p,i) || continue
    new += 1
    old = i
    old_to_new[old] = new
  end
  vertices = get_vertex_coordinates(p)
  graph = get_graph(p)
  deleteat!(vertices,ids)
  deleteat!(graph,ids)
  f = i -> i ∈ (OPEN,UNSET) ? i : old_to_new[i]
  map!(i->map!(f,i,i),graph,graph)
  compact!(p.metadata,ids,old_to_new)
  p
end

function compact!(data::PolyhedronData,ids,old_to_new)
  v_to_Π = data.vertex_to_planes
  v_to_of = data.vertex_to_original_faces
  v_to_pv = data.vertex_to_parent_vertex
  v_to_pe = data.vertex_to_parent_edge
  Π_to_v_to_dist = data.plane_to_vertex_to_distances
  Π_to_ref_Π = data.plane_to_ref_plane
  Π_to_id = data.plane_to_ids

  deleteat!(v_to_Π,ids)
  deleteat!(v_to_of,ids)
  deleteat!(v_to_pv,ids)
  for (i,pv) in enumerate(v_to_pv)
    if old_to_new[pv] == UNSET
      old_to_new[pv] = i
    end
    v_to_pv[i] = old_to_new[pv]
  end
  deleteat!(v_to_pe,ids)
  f = i -> i == UNSET ? Int32(UNSET) : Int32(old_to_new[i])
  for (i,pe) in enumerate(v_to_pe)
    v_to_pe[i] = (f(pe[1]),f(pe[2]))
  end
  # `deleteat!` keeps the memory of the removed entries, and a piece cut off a large
  # polyhedron lives on with the room of the whole (`split` copies the data with room
  # for all the vertices; one vector of distances per plane). `sizehint!` gives that
  # room back. It copies the vector, so it is done only when the piece holds more than
  # four times what it uses: always, it costs 10-17 % of the cut.
  shrink = length(ids) > 3*length(v_to_pv)
  for v_to_dist in Π_to_v_to_dist
    deleteat!(v_to_dist,ids)
    shrink && sizehint!(v_to_dist,length(v_to_dist))
  end
  if shrink
    sizehint!(v_to_Π,length(v_to_Π))
    sizehint!(v_to_of,length(v_to_of))
    sizehint!(v_to_pv,length(v_to_pv))
    sizehint!(v_to_pe,length(v_to_pe))
  end
  data
end

# Planes and distances of a polyhedron

get_vertex_to_planes(a::PolyhedronData) = a.vertex_to_planes

function get_plane_distances(data::PolyhedronData)
  data.plane_to_vertex_to_distances
end

function get_plane_distances(data::PolyhedronData,Π)
  i = findfirst(isequal(Π),get_plane_ids(data))
  get_plane_distances(data)[i]
end

function get_plane_ids(data::PolyhedronData)
  data.plane_to_ids
end

function has_plane(data::PolyhedronData,Π)
  Π ∈ get_plane_ids(data)
end

# The faces of the surface a polyhedron comes from

function get_original_reflex_faces(p::Polyhedron{D},stl::GridTopology;empty=true) where D
  get_original_faces(p,stl,Val{D-2}();empty)
end

function get_original_facets(p::Polyhedron{D},stl::GridTopology;empty=false) where D
  get_original_faces(p,stl,Val{D-1}();empty)
end

function get_original_faces(p::Polyhedron,stl::GridTopology,::Val{d};empty) where d
  faces = collect_original_faces(p,stl,d)
  filter!(f->has_original_face(p,f,Val{d}();empty),faces)
  faces
end

function collect_original_faces(p::Polyhedron,stl::GridTopology,d::Integer)
  v_to_f = get_metadata(p).vertex_to_original_faces
  facedims = get_facedims(stl)
  faces = Int32[]
  for v in 1:num_vertices(p)
    if isactive(p,v)
      for f ∈ v_to_f[v]
        if facedims[f] == d && f ∉ faces
          push!(faces,f)
        end
      end
    end
  end
  faces
end

function has_original_reflex_face(p::Polyhedron{D},face::Integer;empty=true) where D
  has_original_face(p,face,Val{D-2}();empty)
end

function has_original_facet(p::Polyhedron{D},face::Integer;empty=false) where D
  has_original_face(p,face,Val{D-1}();empty)
end

function has_original_face(p::Polyhedron,face::Integer,::Val{0};empty=false)
  v_to_f = get_metadata(p).vertex_to_original_faces
  for v in 1:num_vertices(p)
    if isactive(p,v) && face ∈ v_to_f[v]
      return true
    end
  end
  false
end

function has_original_face(p::Polyhedron,face::Integer,::Val{1};empty=true)
  v_to_f = get_metadata(p).vertex_to_original_faces
  v_to_v = get_metadata(p).vertex_to_parent_vertex
  for v in 1:num_vertices(p)
    if isactive(p,v) && face ∈ v_to_f[v]
      for vneig in get_graph(p)[v]
        vneig ∉ (OPEN,UNSET) || continue
        if face ∈ v_to_f[vneig] && ( empty || v_to_v[v] ≠ v_to_v[vneig] )
          return true
        end
      end
    end
  end
  false
end

function has_original_face(p::Polyhedron,face::Integer,::Val{2};empty=false)
  d = 2
  v_to_f = get_metadata(p).vertex_to_original_faces
  v_to_v = get_metadata(p).vertex_to_parent_vertex
  for v in 1:num_vertices(p)
    if isactive(p,v) && face ∈ v_to_f[v]
      for vneig in get_graph(p)[v]
        vneig ∉ (OPEN,UNSET) || continue
        if face ∈ v_to_f[vneig]
          num_v = 1
          vcurrent = v
          vnext = vneig
          while vnext ≠ v
            if v_to_v[vnext] ∉ (v_to_v[v],v_to_v[vcurrent]) || empty
              num_v += 1
            end
            vcurrent,vnext = vnext,next_vertex(p,vcurrent,vnext)
            vnext ∉ (UNSET,OPEN) || break
            face ∈ v_to_f[vnext] || break
          end
          if vnext == v && num_v ≥ d+1
            return true
          end
        end
      end
    end
  end
  false
end

function has_faces(p::Polyhedron,::Val{2})
  d = 2
  v_to_v = get_metadata(p).vertex_to_parent_vertex
  for v in 1:num_vertices(p)
    isactive(p,v) || continue
    for vneig in get_graph(p)[v]
      vneig ∉ (OPEN,UNSET) || continue
      num_v = 1
      vcurrent = v
      vnext = vneig
      while vnext ≠ v
        if v_to_v[vnext] ∉ (v_to_v[v],v_to_v[vcurrent])
          num_v += 1
        end
        vcurrent,vnext = vnext,next_vertex(p,vcurrent,vnext)
        vnext ∉ (UNSET,OPEN) || break
        if vnext == v && num_v ≥ d+1
          return true
        end
      end
    end
  end
  false
end

has_facets(p::Polyhedron{D}) where D = has_faces(p,Val{D-1}())

# Geometry and output

function surface(poly::Polyhedron{3})
  X,T = simplexify_surface(poly)
  p = TRI
  c = array_cache(T)
  !isempty(T) || return 0.0
  sum( i -> measure(get_cell!(c,X,T,p,i)), 1:length(T) )
end

function surface(poly::Polyhedron{3},stl::GridTopology)
  X,T = simplexify_boundary(poly,stl)
  p = TRI
  c = array_cache(T)
  !isempty(T) || return 0.0
  sum( i -> measure(get_cell!(c,X,T,p,i)), 1:length(T) )
end

function surface(polys::AbstractVector{<:Polyhedron},args...)
  s = 0.0
  for p in polys
    s += surface(p,args...)
  end
  s
end

function volume(poly::Polyhedron{3})
  X,T = simplexify_interior(poly)
  p = TET
  c = array_cache(T)
  sum( i -> measure(get_cell!(c,X,T,p,i)), 1:length(T) )
end

function volume(polys::AbstractVector{<:Polyhedron},args...)
  v = 0.0
  for p in polys
    v += volume(p,args...)
  end
  v
end

function get_bounding_box(cell::Polyhedron)
  i = findfirst(i->isactive(cell,i),1:num_vertices(cell))
  pmin,pmax = cell[i],cell[i]
  for i in 1:num_vertices(cell)
    if isactive(cell,i)
      pmin = Point( min.(Tuple(cell[i]),Tuple(pmin)) )
      pmax = Point( max.(Tuple(cell[i]),Tuple(pmax)) )
    end
  end
  pmin,pmax
end

function has_intersection(cell::Polyhedron,v::Point)
  pmin,pmax = get_bounding_box(cell)
  all( Tuple(pmin) .< Tuple(v) ) || return false
  all( Tuple(pmax) .> Tuple(v) ) || return false
  true
end

function next_vertex(p::Polyhedron,vprevious::Integer,vcurrent::Integer)
  i = findfirst( isequal(vprevious), get_graph(p)[vcurrent] )
  i = ( i % length( get_graph(p)[vcurrent] ) ) + 1
  get_graph(p)[vcurrent][ i ]
end

function edge_mesh(p::Polyhedron)
  edge_to_vertices = Vector{Int32}[]
  for v in 1:num_vertices(p)
    for vneig in get_graph(p)[v]
      if vneig > v
        push!(edge_to_vertices,[v,vneig])
      end
    end
  end
  X = get_vertex_coordinates(p)
  T = Table(edge_to_vertices)
  UnstructuredGrid(X,T,[SEG2],fill(1,length(T)))
end

function writevtk(p::Polyhedron,filename;kwargs...)
  writevtk(edge_mesh(p),filename;kwargs...)
end

function writevtk(ps::Array{<:Polyhedron},filename)
  for (i,p) in enumerate(ps)
    writevtk(p,filename*"$i")
  end
end
