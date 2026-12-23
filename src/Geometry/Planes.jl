# Planes (`Plane`: a point and a normal; `CartesianPlane`: an axis and a coordinate), the
# signed distance and the projection of a point, and the planes built from other things:
# the facets of a background cell, the bisector of two planes through an edge, a plane
# displaced along its normal.

"""
    abstract type AbstractPlane

  Plane type used to compute intersections. It can be accessed by
  [`normal`](@ref) and [`origin`](@ref).
"""
abstract type AbstractPlane{D,T} end

"""
    struct Plane{D,T}<:AbstractPlane{D,T}

  Plane defined by an origin point and a normal vector.
"""
struct Plane{D,T} <: AbstractPlane{D,T}
  origin::Point{D,T}
  normal::VectorValue{D,T}
end

"""
    struct CartesianPlane{D,T}<:AbstractPlane{D,T}

  Plane defined by a Cartesian axis and one single Cartesian coordinate.
"""
struct CartesianPlane{D,T} <: AbstractPlane{D,T}
  d::Int8
  value::T
  positive::Bool
end

function Plane(a::Face{Df,Dp}) where {Df,Dp}
  o = center(a)
  n = normal(a)
  Plane(o,n)
end

function CartesianPlane(p::Point{D},d::Integer,orientation::Integer) where D
  @notimplementedif abs( orientation ) ≠ 1
  T = eltype(p)
  CartesianPlane{D,T}(Int8(d),p[d],orientation>0)
end

"""
    origin(a::Plane)

  It returns the origin point of a plane
"""
function origin(::AbstractPlane)
  @abstractmethod
end

"""
    normal(a::Plane)

  It returns the normal vector of a plane
"""
function normal(::AbstractPlane)
  @abstractmethod
end

origin(a::Plane) = a.origin

function normal(a::CartesianPlane{D,T}) where {D,T}
  n = zero( VectorValue{D,T} )
  data = Tuple(n)
  v = a.positive ? one(T) : -one(T)
  data = Base.setindex(data,v,a.d)
  VectorValue( data )
end

function Base.zero(::Type{<:Plane{D,T}}) where {D,T}
  Plane(zero(Point{D,T}),zero(Point{D,T}))
end

function origin(p::CartesianPlane{D,T}) where {D,T}
  o = zero( Point{D,T} )
  Point( Base.setindex(o.data,p.value,p.d) )
end

center(a::Plane) = origin(a)

normal(a::Plane) = a.normal

"""
    signed_distance(p::Point,Π::AbstractPlane)

  It returns the signed distance between a point and a plane.
"""
function signed_distance(p::Point,Π::Plane)
  o = origin( Π )
  n = normal( Π )
  (p-o) ⋅ n
end

function signed_distance(point::Point{D},Π::CartesianPlane{D}) where D
  Π.positive ? point[Π.d] - Π.value : Π.value - point[Π.d]
end

function projection(p::Point,Π::Plane)
  n = normal(Π)
  c = origin(Π)
  p + ( ( c - p ) ⋅ n ) * n
end

function projection(p::Point,Π::CartesianPlane)
  Point( Base.setindex(Tuple(p),Π.value,Π.d) )
end

"""
    bisector_plane(e::Face,Π1::AbstractPlane,Π2::AbstractPlane)

  It returns the bisector plane between two planes. The bisector contains the
  edge `e`.
"""
function bisector_plane(edge::Face{1,3},Π1::AbstractPlane,Π2::AbstractPlane)
  n1 = normal(Π1)
  n2 = normal(Π2)
  n1 ⋅ n2 ≉ -1 || error("Edge too sharp")
  n = n1-n2
  if norm(n) < 1
    v = edge[2]-edge[1]
    v /= norm(v)
    _n = n1+n2
    @assert norm(_n) > 1
    _n /= norm(_n)
    n = _n × v
    @assert norm(n) ≈ 1
  end
  n /= norm(n)
  @assert norm(n) ≈ 1
  c = center(edge)
  Plane(c,n)
end

function get_cell_planes(p::Polytope,pmin::Point,pmax::Point)
  @notimplementedif !is_n_cube(p)
  D = num_dims(p)
  N = 2*D
  @assert num_facets(p) == N
  Π_cell = lazy_map(
    i -> CartesianPlane(isodd(i)*pmin+iseven(i)*pmax,D-((i-1)÷2),1),
    1:N )
  Π_ids = - ( 1:N )
  Π_inout = lazy_map( iseven, 1:N )
  Π_cell, Π_ids, Π_inout
end

"""
    get_cell_planes(p::Polytope,coords::AbstractVector{<:Point})

  It returns a list of planes bounding a cell. The cell is defind by
  a Polytope and a list of coordinates.  If the cell is a voxel, the
  bounding planes are [`CartesianPlane`](@ref).
"""
function get_cell_planes(p::Polytope,coords)
  if is_simplex(p)
    f = simplex_face(coords)
    get_cell_planes(f)
  elseif is_n_cube(p)
    pmin,pmax = coords[1],coords[end]
    get_cell_planes(p,pmin,pmax)
  end
end

# The plane of each facet goes through its centre. Its normal is the outward one or its
# opposite, the one that is larger as a tuple, so that the two cells of a facet see the
# same plane; `interior_is_negative` says which of the two it is.
function get_cell_planes(face::Face)
  n_facets = num_facets(face)
  normals = map( i -> normal(face,i), 1:n_facets )
  interior_is_negative = map( n -> n > -n, normals )
  planes = map(1:n_facets) do i
    Plane(center(get_facet(face,i)), interior_is_negative[i] ? normals[i] : -normals[i])
  end
  ids = -(1:n_facets)
  planes,ids,interior_is_negative
end

"""
    displace(plane::AbstractPlane,dist[,oriented=true])

  Move a plane a distance `dist` along its normal vector.
  If `oriented` is `false`, move a distance `-dist`.
"""
function displace(plane::Plane,dist,oriented=true)
  c0 = center(plane)
  n0 = normal(plane)
  n = oriented ? n0 : -n0
  c = c0 + n*dist
  Plane(c,n0)
end

function displace(plane::CartesianPlane,dist,oriented=true)
  c0 = origin(plane)
  d = plane.d
  or = plane.positive
  diff = or == oriented ? dist : -dist
  c = c0 + diff
  dir = or ? 1 : -1
  CartesianPlane(c,d,dir)
end

"""
    explan_planes(planes::AbstractVector{<:AbstractPlane},mask,dist)

  Move a list of planes a distance `dist` along their normal vectors. If the
  mask entries are `false`, the planes are moved a distance `-dist`.
"""
function expand_planes(
  planes::AbstractVector{<:AbstractPlane},
  inout::AbstractVector,
  dist)

  [ displace(Π,dist,io) for (Π,io) in zip(planes,inout) ]
end

"""
    orthogonal(a::VectorValue{D}...)

  It returns the orthogonal vector to a list of D-1 vectors.
"""
function orthogonal(a::VectorValue{2})
  VectorValue( -a[2], a[1] )
end

@generated function orthogonal(a::NTuple{N,VectorValue{D}}) where {N,D}
  entries = ""
  for i in 1:D
    data = ""
    for j in 1:D-1
      for k in 1:D
        if k != i
          data *= "a[$j][$k],"
        end
      end
    end
    if iseven(D+i)
      entries *= " + "
    else
      entries *= " - "
    end
    entries *= "det(TensorValue($data)),\n"
  end
  str = "VectorValue(\n$entries)"
  Meta.parse(str)
end

function orthogonal(a::VectorValue{D}...) where D
  length(a) == D-1 || error(
      "orthogonal(::VectorValue{D}...) only defined for D-1 VectorValues{D}'s")
  orthogonal(a,)
end
