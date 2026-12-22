# Distance from a point to a face, closest point and projection.

"""
    distance(a,b)

  It returns the minimum absolute distance between two entities (Face or Point).
"""
distance(a::Point,b::Point) =  norm( a - b )

distance(s::Face{1},p::Point) = distance(p,s)

function distance(p::Point{D},s::Face{1,D}) where D
  s1_s2 = s[2] - s[1]
  l = norm(s1_s2)
  v = s1_s2 / l
  s1_p = p - s[1]
  s1_projection = ( s1_p ⋅ v ) * v
  s2_projection = s1_projection - s1_s2
  p_projection = s1_projection - s1_p
  if norm( s1_projection ) ≤ l && norm( s2_projection) ≤ l
    norm(p_projection)
  else
    min( distance(s[1],p), distance(s[2],p) )
  end
end

function distance(p::Point{Dp},f::Face{Df,Dp}) where {Df,Dp}
  if contains_projection(f,p)
    distance_to_infinite_face(f,p)
  else
    distance_to_boundary(f,p)
  end
end

distance(f::Face,p::Point) = distance(p,f)

"""
    distance_to_infinite_face(f::Face,p::Point)

  It returns the minimum distance between a point and the space
  where the face belongs.
"""
function distance_to_infinite_face(a::Point{D},b::Point{D}) where D
  distance(a,b)
end

function distance_to_infinite_face(s::Face{1,3},p::Point{3})
  p′ = projection(p,s)
  distance(p,p′)
end

function distance_to_infinite_face(f::Face{Df,Dp},p::Point{Dp}) where {Df,Dp}
  @notimplementedif Df ≠ Dp-1
  n = normal(f)
  c = center(f)
  abs( (p-c) ⋅ n )
end

distance_to_infinite_face(a::Face{D,D},b::Point{D}) where D = 0.0

"""
    distance_to_infinite_face(f::Face,p::Point)

  It returns the minimum distance between a point and the boundary of a face.
"""
function distance_to_boundary(a::Face,b::Point)
  min_dist = Inf
  for i in 1:num_facets(a)
    facet = get_facet(a,i)
    if isa(facet,Point) || measure(facet) ≠ 0
      dist = distance(facet,b)
      if dist < min_dist
        min_dist = dist
      end
    end
  end
  min_dist
end

"""
    closest_point(p::Point,f::Face)

  It returns the closest point in a face to a point. It returns the projection
  if it is inside the face, otherwise it returns the projection to the boundary.
"""
function closest_point(p::Point{Dp},f::Face{Df,Dp}) where {Df,Dp}
  if contains_projection(f,p)
    projection(p,f)
  else
    closest_point_to_boundary(f,p)
  end
end

closest_point(p::Point,f::Point) = f

"""
closest_point_to_boundary(p::Point,f::Face)

  It returns the closest point in in the boundary of `f` to a point `p`.
"""
function closest_point_to_boundary(a::Face,b::Point)
  min_dist = Inf
  closest_p = b
  for i in 1:num_facets(a)
    facet = get_facet(a,i)
    if isa(facet,Point) || measure(facet) ≠ 0
      p = closest_point(b,facet)
      dist = distance(b,p)
      if dist < min_dist
        min_dist = dist
        closest_p = p
      end
    end
  end
  closest_p
end

"""
    projection(p::Point,f::Face)

  It returns the projection of a point `p` to the infinite space of `f`.
"""
function projection(p::Point{D},q::Point{D}) where D
  q
end

function projection(p::Point{D},s::Face{1,D}) where D
  c = center(s)
  v = s[2] - s[1]
  v = v / norm(v)
  c + ( ( p - c ) ⋅ v ) * v
end

function projection(p::Point{Dp},f::Face{Df,Dp}) where {Df,Dp}
  @notimplementedif Df ≠ Dp-1
  n = normal(f)
  c = center(f)
  p + ( ( c - p ) ⋅ n ) * n
end

"""
    contains_projection(f::Face,p::Point)

  Check is the [`projection`](@ref) of a point `p` is inside a face `f`.
"""
function contains_projection(f::Face,p::Point)
  for i in 1:num_facets(f)
    facet = get_facet(f,i)
    if isa(facet,Point) || measure(facet) ≠ 0
      c = center(facet)
      n = normal(f,i)
      if (p-c) ⋅ n > 0
        return false
      end
    end
  end
  true
end
