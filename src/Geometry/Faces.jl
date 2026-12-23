# Simplices as values (`Segment`, `Triangle`, `Tetrahedron`, all `Face{Df,Dp}`): a few points
# on the stack, with their sub-faces, centres, normals, measures and bounding boxes. They
# are what the predicates and distances of this folder dispatch on.

"""
   abstract type Face{Df,Dp}

  Face type used to compute intersections with multiple dispatching.
"""
abstract type Face{Df,Dp} end

"""
    struct Segment{D,T}<:Face{1,D}

  1-dimensional Face defined by two points.
"""
struct Segment{D,T}<:Face{1,D}
  vertices::Tuple{Point{D,T},Point{D,T}}
end

"""
    struct Triangle{D,T}<:Face{2,D}

  2-dimensional simplex Face defined by three points.
"""
struct Triangle{D,T}<:Face{2,D}
  vertices::Tuple{Point{D,T},Point{D,T},Point{D,T}}
end

"""
    struct Tetrahedron{D,T}<:Face{3,D}

  3-dimensional simplex Face defined by four points.
"""
struct Tetrahedron{D,T}<:Face{3,D}
  vertices::Tuple{Point{D,T},Point{D,T},Point{D,T},Point{D,T}}
end

Segment(a::Point...) = Segment(a)

Triangle(a::Point...) = Triangle(a)

Tetrahedron(a::Point...) = Tetrahedron(a)

function Base.getindex(::Face)
  @abstractmethod
end

Base.getindex(a::Segment,i::Integer) = a.vertices[i]

Base.getindex(a::Triangle,i::Integer) = a.vertices[i]

Base.getindex(a::Tetrahedron,i::Integer) = a.vertices[i]

Base.lastindex(a::Face) = num_vertices(a)

"""
    get_polytope(f::Face)

  It returns the Gridap Polytope that defines the Face `f`.
"""
function get_polytope(::Face)
  @abstractmethod
end

get_polytope(::Segment) = SEGMENT

get_polytope(::Triangle) = TRI

get_polytope(::Tetrahedron) = TET

num_dims(::Face{Df}) where Df = Df

num_point_dims(::Face{Df,Dp}) where {Df,Dp} = Dp

function num_vertices(a::Face)
  p = get_polytope(a)
  num_vertices(p)
end

function num_edges(a::Face)
  p = get_polytope(a)
  num_edges(p)
end

function num_facets(a::Face)
  p = get_polytope(a)
  num_facets(p)
end

function num_faces(a::Face,d::Integer)
  p = get_polytope(a)
  num_faces(p,d)
end

function num_faces(a::Face)
  p = get_polytope(a)
  num_faces(p)
end

get_vertex(a::Face,vertex::Integer) = get_dface(a,vertex,Val{0}())

get_edge(a::Face,edge::Integer) = get_dface(a,edge,Val{1}())

get_facet(a::Face{D},facet::Integer) where D = get_dface(a,facet,Val{D-1}())

get_cell(a::Face) = a

"""
    get_dface(f::Face,i::Integer,::Val{d})

  It returns the `i`th d-face of a face `f`. E.g., vertex, edge, facet, cell.
"""
@inline function get_dface(a::Face,dface::Integer,::Val{d}) where d
  @notimplementedif !is_simplex(a)
  p = get_polytope(a)
  dface_to_nodes = get_face_vertices(p,d)[dface]
  dface_vertices = ntuple( i -> a[dface_to_nodes[i]], Val{d+1}() )
  simplex_face( dface_vertices )
end

function get_dface(a::Face,dface::Integer,::Val{0})
  a[dface]
end

is_simplex(a::Face) = is_simplex(get_polytope(a))

is_n_cube(a::Face) = is_n_cube(get_polytope(a))

"""
    simplex_face(x::Point...)

  It returns a simplex face from a list (or a tuple) of points. The dimension of
  the simplex is N+1, where N is the number of points.
"""
simplex_face(v::Point...) = simplex_face(v)

function simplex_face(coords::AbstractVector{<:Point{D}}) where D
  tcoords = ntuple( i -> coords[i], Val{D+1}() )
  simplex_face(tcoords)
end

@inline function simplex_face(v::NTuple{N,<:Point}) where N
  if N == 1
    v[1]
  elseif N == 2
    Segment(v)
  elseif N == 3
    Triangle(v)
  elseif N == 4
    Tetrahedron(v)
  else
    @notimplemented
  end
end

"""
    center(a::Face)

  It returns the centroid of a face as the average of its vertices.
"""
function center(a::Face)
  c = zero( typeof(a[1]) )
  for i in 1:num_vertices(a)
    c += a[i] / num_vertices(a)
  end
  c
end

center(a::Point) = a

"""
    normal(a::Face[,i])

  It returns the normal vector of a face (or its i-th facet). Note, that the
  normal is only defined for D-1 faces.
"""
function normal(::Face)
  @notimplemented
end

function normal(a::Face{1,2})
  v = a[2] - a[1]
  n = orthogonal(v)
  n / norm(n)
end

function normal(a::Face{2,3})
  @notimplementedif !is_simplex(a)
  v1 = a[2]-a[1]
  v2 = a[3]-a[1]
  n = orthogonal(v1,v2)
  _norm = norm(n)
  @assert _norm > 0
  n / _norm
end

function normal(::Face,::Integer)
  @abstractmethod
end

# Outward normal of a facet of a cell, whatever the orientation of the cell (a simplex
# with its vertices in any order): the one that points away from its centre
function normal(f::Face{D,D},facet::Integer) where D
  lf = get_facet(f,facet)
  n = normal(lf)
  (center(lf)-center(f))⋅n < 0 ? -n : n
end

function normal(f::Face{1,D},facet::Integer) where D
  if facet == 1
    n = f[1]-f[2]
  elseif facet == 2
    n = f[2]-f[1]
  else
    @unreachable
  end
  n / norm(n)
end

function normal(f::Face{2,3},facet::Integer)
  p = get_polytope(f)
  n = normal(f)
  e = get_facet(f,facet)
  v = e[2]-e[1]
  v /= norm(v)
  v *= get_facet_orientations(p)[facet]
  n × v
end

"""
    measure(f::Face)

  It returns the measure of a face. E.g., the length, the area or the volume.
"""
function measure(f::Face)
  @notimplementedif !is_simplex(f)
  simplex_measure(f)
end

function measure(f::Face{1})
  norm( f[2] -f[1] )
end

function measure(pmin::Point,pmax::Point)
  v = pmax - pmin
  prod(Tuple(v))
end

function simplex_measure(f::Face{Df,Dp}) where {Df,Dp}
  @notimplementedif Df ≠ Dp-1
  @notimplementedif !is_simplex(f)
  factor = 1/factorial(Df)
  v = ntuple( i -> f[i+1]-f[1], Val{Df}() )
  norm( orthogonal(v...) ) * factor
end

function simplex_measure(f::Face{2,2})
  @notimplementedif !is_simplex(f)
  factor = 1 / 2
  v1 = f[2] - f[1]
  v2 = f[3] - f[1]
  abs( v1 × v2 ) * factor
end

function simplex_measure(f::Face{3,3})
  @notimplementedif !is_simplex(f)
  factor = 1 / 6
  v1 = f[2] - f[1]
  v2 = f[3] - f[1]
  v3 = f[4] - f[1]
  abs( (v1×v2) ⋅ v3 ) * factor
end

simplex_measure(f::Face{1}) = measure(f)

Base.length(f::Face{1}) = measure(f)

function surface(f::Face{Df,Dp}) where {Df,Dp}
  @notimplementedif Df ≠ Dp-1
  measure(f)
end

volume(f::Face{D,D}) where D = measure(f)

"""
    min_height(f::Face)

  It returns the minimum height of a face, i.e., the minimum distance between
  two opposite entities of the face.
"""
function min_height(e::Face{1})
  length(e)
end

function min_height(f::Face{Df}) where Df
  @notimplementedif !is_simplex(f)
  min_dist = Inf
  for i in 1:num_vertices(f)
    max_dist = 0.0
    vertex = f[i]
    for j in 1:num_facets(f)
      facet = get_facet(f,j)
      dist = distance(facet,vertex)
      max_dist = max(dist,max_dist)
    end
    min_dist = min(max_dist,min_dist)
  end
  min_dist
end

function max_length(f::Face{Df}) where Df
  max_len = 0.0
  for e in 1:num_edges(f)
    edge = get_edge(f,e)
    max_len = max(max_len,length(edge))
  end
  max_len
end

get_bounding_box(p::Point) = p,p

function get_bounding_box(f::Face)
  pmin = pmax = f[1]
  for i in 1:num_vertices(f)
    pmin = min.(pmin,f[i])
    pmax = max.(pmax,f[i])
  end
  pmin,pmax
end

"""
    expand_face(f::Face,dist)

  Move the vertices of the face `f` a distance `dist` from the center of `f`
"""
function expand_face(f::Face,dist::Real)
  Dc = num_dims(f)
  if is_simplex(f)
    verts = ntuple(i->_pull_vertex(f,i,dist),Val{Dc+1}())
    simplex_face( verts )
  else
    @notimplemented
  end
end

function _pull_vertex(f::Face,v::Integer,d::Real)
  dir = _vertex_direction(f,v)
  f[v] + dir*d
end

function _vertex_direction(f::Face,v::Integer)
  p = get_polytope(f)
  v_to_e = get_faces(p,0,1)
  e_to_v = get_faces(p,1,0)
  dir = zero(f[1])
  n = length(v_to_e[v])
  for e in v_to_e[v]
    for vneig in e_to_v[e]
      if vneig != v
        dv = f[v] - f[vneig]
        dir += dv / n
      end
    end
  end
  @assert norm(dir) > 0
  dir / norm(dir)
end

function _visualization_grid(face::Face)
  X = collect(face.vertices)
  T = Table( [1:length(X)] )
  ctype = [1]
  reffes = [LagrangianRefFE(get_polytope(face))]
  UnstructuredGrid(X,T,reffes,ctype)
end

function writevtk(face::Face,filename;kwargs...)
  grid = _visualization_grid(face)
  writevtk(grid,filename;kwargs...)
end

n_cube(::Val{0}) = VERTEX

n_cube(::Val{1}) = SEGMENT

n_cube(::Val{2}) = QUAD

n_cube(::Val{3}) = HEX
