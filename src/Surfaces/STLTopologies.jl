# `STLTopology` (`STL`): the surface as a `GridTopology` with every incidence stored (no lazy
# arrays), its faces numbered over all dimensions (`get_offset`, `get_facedims`), and its
# faces as values (`get_cell!`, `get_dface!`).

"""
    struct STLTopology{Dc,Dp,T} <: GridTopology{Dc,D}

  [`STLTopology`](@ref) is a `Gridap.GridTopology` without lazy arrays.
  It reduces computations when accessing their properties. It is used to
  save the STL geometries. It is alliased as [`STL`](@ref).
"""
struct STLTopology{Dc,Dp,T} <: GridTopology{Dc,Dp}
  vertex_to_coordinates::Vector{Point{Dp,T}}
  n_m_to_nface_to_mfaces::Matrix{Table{Int32,Vector{Int32},Vector{Int32}}}
  polytope::Polytope{Dc}
  facedims::Vector{Int8}
  offsets::Vector{Int32}
end

"""
    const STL = STLTopology

  Alias [`STLTopology`](@ref) as `STL`.
"""
const STL = STLTopology

function STL(model::DiscreteModel)
  topo = get_grid_topology(model)
  STL(topo)
end

function STL(topo::GridTopology{Dc,Dp}) where {Dc,Dp}
  Dc == Dp-1 || error("STL must be a surface")
  v_coords = get_vertex_coordinates(topo)
  polytope = only(get_polytopes(topo))
  facedims = get_facedims(topo)
  offsets = Int32.(get_offsets(topo))
  T = Table{Int32,Vector{Int32},Vector{Int32}}
  n_m_to_nf_to_mf = Matrix{T}(undef,Dc+1,Dc+1)
  for n in 0:Dc, m in 0:Dc
    n_m_to_nf_to_mf[n+1,m+1] = get_faces(topo,n,m)
  end
  STL(
    v_coords,
    n_m_to_nf_to_mf,
    polytope,
    facedims,
    offsets)
end

num_dims(stl::STL{Dc}) where Dc = Dc

num_point_dims(stl::STL{Dc,Dp}) where {Dc,Dp} = Dp

get_faces(stl::STL,n::Integer,m::Integer) = stl.n_m_to_nface_to_mfaces[n+1,m+1]

get_vertex_coordinates(stl::STL) = stl.vertex_to_coordinates

get_polytope(stl::STL) = stl.polytope

get_polytopes(stl::STL) = Fill(get_polytope(stl),1)

get_offsets(stl::STL) = stl.offsets

get_offset(stl::STL,d::Integer) = get_offsets(stl)[d+1]

get_facedims(stl::STL) = stl.facedims

get_face_vertices(stl::STL,d::Integer) = get_faces(stl,d,0)

get_cell_vertices(stl::STL{Dc}) where Dc = get_face_vertices(stl,Dc)

num_faces(stl::STL,d::Integer) = length(get_faces(stl,d,d))

num_faces(stl::STL) = length(get_facedims(stl))

num_vertices(stl::STL) = num_faces(stl,0)

num_edges(stl::STL) = num_faces(stl,1)

num_facets(stl::STL{D}) where D = num_faces(stl,D-1)

num_cells(stl::STL{Dc}) where Dc = num_faces(stl,Dc)

function get_face_vertices(stl::STL{D}) where D
  @notimplementedif D ≤ 1
  f_to_v = lazy_append(get_face_vertices(stl,0),get_face_vertices(stl,1))
  for d in 2:D
    f_to_v = lazy_append(f_to_v,get_face_vertices(stl,d))
  end
  f_to_v
end

"""
    get_cell!(cache,stl::STL,i::Integer)

  Get a cell as a [`Face`](@ref).
  It requires [`get_cell_cache`](@ref) to be allocate the cache.
"""
function get_cell!(c,stl::STL{Dc},i::Integer) where Dc
  get_dface!(c,stl,i,Val{Dc}())
end

"""
    get_dface!(cache,stl::STL,i::Integer,::Val{d})

  Get a face as a [`Face`](@ref)
"""
function get_dface!(c,stl::STL{D},i::Integer,::Val{d}) where {D,d}
  T = get_face_vertices(stl,d)
  X = get_vertex_coordinates(stl)
  p = get_polytope(stl)::ExtrusionPolytope{D}
  get_dface!(c,X,T,p,i,Val{d}())
end

"""
    get_cell(stl::STL,i::Integer)

  Get a cell as a [`Face`](@ref).
"""
function get_cell(stl::STL,i::Integer)
  c = get_cell_cache(stl)
  get_cell!(c,stl,i)
end

"""
    get_cell_cache(stl::STL)

  Allocate cache for [`get_cell!`](@ref).
"""
function get_cell_cache(stl::STL{Dc}) where Dc
  get_dface_cache(stl,Dc)
end

"""
    get_dface_cache(stl::STL,d::Integer)

  Allocate cache for [`get_dface!`](@ref).
"""
function get_dface_cache(stl::STL,d::Integer)
  T = get_face_vertices(stl,d)
  array_cache(T)
end

function get_cell!(cache,X,T,p::Polytope{D},i::Integer) where D
  get_dface!(cache,X,T,p,i,Val{D}())
end

function get_dface!(cache,X,T,p::Polytope,i::Integer,::Val{d}) where d
  @notimplementedif !is_simplex(p)
  get_simplex_dface!(cache,X,T,i,Val{d}())
end

function get_simplex_dface!(cache,X,T,i::Integer,::Val{d}) where d
  nodes = getindex!(cache,T,i)
  vertices = ntuple( i -> X[nodes[i]], Val{d+1}() )
  simplex_face( vertices )
end

"""
    is_open_surface(topo::GridTopology)

  Predicate to check if a surface is water tight.
"""
function is_open_surface(stl::GridTopology)
  Dc = num_dims(stl)
  e_to_f = get_faces(stl,Dc-1,Dc)
  1 ≤ maximum(length,e_to_f) ≤ 2 || return false
  1 ≤ minimum(length,e_to_f) ≤ 2 || return false
  true
end
