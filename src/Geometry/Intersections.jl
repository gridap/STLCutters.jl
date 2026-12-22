# Predicates and intersection points between faces, and between a face and an axis-aligned
# box ("voxel"): what the candidate search and the exact filter of candidates use.

"""
    intersection_point(a,b)

  It returns the intersection point of two faces, or a face and a plane. The
  intersection point is only well defined if `num_dims(a)+num_dims(b)-D=0`,
  where `D` is the dimension of the space.
"""
function intersection_point(f::Face{1,D},p::AbstractPlane{D}) where D
  v1 = f[1]
  v2 = f[2]
  d1 = signed_distance(v1,p)
  d2 = signed_distance(v2,p)
  if d1-d2 == 0
    d1,d2 = 1,10
  end
  (v1*d2-v2*d1)/(d2-d1)
end

intersection_point(a::Face{1},b::Face) = _intersection_point(a,b)

intersection_point(a::Face{1},b::Face{1}) = _intersection_point(a,b)

intersection_point(a::Face,b::Face{1}) = _intersection_point(b,a)

function _intersection_point(e::Face{1},f::Face)
  @notimplementedif num_dims(f) + 1 != num_point_dims(f)
  n = normal(f)
  c = center(f)
  plane = Plane(c,n)
  intersection_point(e,plane)
end

"""
    has_intersection(a::Face,b::Face)

  Predicate that checks if two faces intersect.
"""
function has_intersection(a::Face,b::Face)
  bounding_boxes_intersect(a,b) || return false
  Dp = num_point_dims(a)
  pa = get_polytope(a)
  pb = get_polytope(b)
  for da in 0:num_dims(a)
    db = Dp-da
    if num_dims(b) ≥ db
      for fa in 1:num_faces(pa,da), fb in 1:num_faces(pb,db)
        if has_intersection_point(a,da,fa,b,db,fb)
          return true
        end
      end
    end
  end
  false
end

"""
  bounding_boxes_intersect(a::Face,b::Face)

  Predicate that checks if the bounding boxes of two Face intersect.
"""
function bounding_boxes_intersect(a::Face,b::Face)
  amin,amax = get_bounding_box(a)
  bmin,bmax = get_bounding_box(b)
  voxel_intersection(amin,amax,bmin,bmax)
end

function bounding_boxes_intersect(a::Point,b::Face)
  bmin,bmax = get_bounding_box(b)
  voxel_intersection(a,bmin,bmax)
end

function bounding_boxes_intersect(a::Face,b::Point)
  bounding_boxes_intersect(b,a)
end

"""
    has_intersection(a::Face,b::Face)

  Predicate that checks if two faces intersect in a point.
"""
function has_intersection_point(p::Point,f::Face{D,D}) where D
  bounding_boxes_intersect(p,f) || return false
  contains_projection(f,p)
end

has_intersection_point(f::Face,p::Point) = has_intersection_point(p,f)

function has_intersection_point(a::Face,b::Face)
  bounding_boxes_intersect(a,b) || return false
  p = intersection_point(a,b)
  contains_projection(a,p) && contains_projection(b,p)
end

function has_intersection_point(
  f::Face,
  d::Integer,
  df::Integer,
  args::Vararg{<:Any,N}) where N

  if d == 0
    f0 = get_dface(f,df,Val{0}())
    has_intersection_point(args...,f0)
  elseif d == 1
    f1 = get_dface(f,df,Val{1}())
    has_intersection_point(args...,f1)
  elseif d == 2
    f2 = get_dface(f,df,Val{2}())
    has_intersection_point(args...,f2)
  elseif d == 3
    f3 = get_dface(f,df,Val{3}())
    has_intersection_point(args...,f3)
  else
    @notimplemented
  end
end

"""
    voxel_intersection(f::Face,pmin::Point,pmax::Point,p::Polytope)

  Predicate that checks if a face intersects by a voxel. Here, a voxel is a
  hypercube defined by its extrema (`pmin` and `pmax`).

!!! note
      This function can return **false positives.**

"""
function voxel_intersection(f::Face{1,2},pmin::Point,pmax::Point,p::Polytope)
  D = num_point_dims(f)
  for i in 1:num_vertices(f)
    v = f[i]
    voxel_intersection(v,pmin,pmax) && return true
  end
  voxel_intersection(f,pmin,pmax)
end

function voxel_intersection(f::Face{2,3},pmin::Point,pmax::Point,p::Polytope)
  D = num_point_dims(f)
  for i in 1:num_vertices(f)
    v = f[i]
    voxel_intersection(v,pmin,pmax) && return true
  end
  for i in 1:num_edges(f)
    e = get_edge(f,i)
    voxel_intersection(e,pmin,pmax) && return true
  end
  measure(f) == 0 && return false
  n = normal(f)
  c = center(f)
  plane = Plane(c,n)
  v_to_dists = _compute_distances(plane,pmin,pmax,p)
  all( d -> d > 0, v_to_dists ) && return false
  all( d -> d < 0, v_to_dists ) && return false
  for e in 1:num_edges(p)
    if _is_edge_cut(p,v_to_dists,e)
      i = _intersection_point(p,pmin,pmax,v_to_dists,e)
      if contains_projection(f,i)
        return true
      end
    end
  end
  false
end

function voxel_intersection(f::Face,pmin::Point{D},pmax::Point{D}) where D
  voxel_intersection(f,pmin,pmax,n_cube(Val{D}()))
end

function voxel_intersection(amin::Point,amax::Point,bmin::Point,bmax::Point)
  @check all( amin .≤ amax ) "pmin  > pmax"
  @check all( bmin .≤ bmax ) "pmin  > pmax"
  pmin = max.(amin,bmin)
  pmax = min.(amax,bmax)
  all( pmin .≤ pmax )
end

function voxel_intersection(p::Point,pmin::Point,pmax::Point)
  @check all( pmin .≤ pmax ) "pmin  > pmax"
  all( p .> pmin ) && all( p .< pmax )
end

function voxel_intersection(e::Face{1,D},pmin::Point{D},pmax::Point{D}) where D
  @check all( pmin .≤ pmax ) "pmin  > pmax"
  t_min,t_max = 0.0,1.0
  for d in 1:D
    p_d = e[1][d]
    v_d = e[2][d] - e[1][d]
    if v_d < 0
      v_d = -v_d
      p_d = - p_d + pmin[d] + pmax[d]
    end
    if v_d != 0
      t = ( pmin[d] - p_d ) / v_d
      if t > t_min
        t_min = t
      end
      t = ( pmax[d] - p_d ) / v_d
      if t < t_max
        t_max = t
      end
    else
      if p_d < pmin[d]
        return false
      end
      if p_d > pmax[d]
        return false
      end
    end
  end
  t_min < t_max
end

function voxel_intersection(
  c::Face{D,D},
  pmin::Point{D},
  pmax::Point{D},
  p::Polytope) where D

  @check all( pmin .≤ pmax ) "pmin  > pmax"
  cmin,cmax = get_bounding_box(c)
  voxel_intersection(cmin,cmax,pmin,pmax) || return false
  for i in 1:num_facets(c)
    f = get_facet(c,i)
    voxel_intersection(f,pmin,pmax,p) && return true
  end
  for i in 1:num_facets(c)
    f = get_facet(c,i)
    plane = Plane( center(f), normal(c,i) )
    v_to_dists = _compute_distances(plane,pmin,pmax,p)
    all( d -> d < 0, v_to_dists) || return false
  end
  true
end

function _compute_distances(
  Π::Plane,
  pmin::Point,
  pmax::Point,
  p::Polytope{D}) where D

  @assert is_n_cube(p)
  ntuple(i->signed_distance(_get_vertex(p,pmin,pmax,i),Π),Val{2^D}())
end

function _get_vertex(p::Polytope{D},pmin::Point,pmax::Point,i::Integer) where D
  Point(ntuple(d-> (i-1) & (1<<(d-1)) == 0 ? pmin[d] : pmax[d], Val{D}()))
end

function _is_edge_cut(p::Polytope,v_to_dists::Tuple,e::Integer)
  e_to_v = get_face_vertices(p,1)[e]
  sign(v_to_dists[e_to_v[1]]) ≠ sign(v_to_dists[e_to_v[2]])
end

function _intersection_point(
  p::Polytope,
  pmin::Point,
  pmax::Point,
  v_to_dists::Tuple,
  e::Integer)

  e_to_v = get_face_vertices(p,1)[e]
  d1 = v_to_dists[e_to_v[1]]
  d2 = v_to_dists[e_to_v[2]]
  v1 = _get_vertex(p,pmin,pmax,e_to_v[1])
  v2 = _get_vertex(p,pmin,pmax,e_to_v[2])
  (v1*d2-v2*d1)/(d2-d1)
end
