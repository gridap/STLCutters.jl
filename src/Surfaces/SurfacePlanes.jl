# The planes of a surface used to cut the background cells: one per facet (corrected where
# the facet is degenerate) and one per edge (the bisector of its two facets, the "reflex"
# planes of the convex decomposition).

function bisector_plane!(
   cache,
   stl::STL{Dc,Dp},
   d::Integer,
   dface::Integer,
   Πf::AbstractArray) where {Dc,Dp}

  @notimplementedif Dc ≠ Dp-1
  @notimplementedif d ≠ Dc-1
  c,fc = cache
  e_to_f = get_faces(stl,d,Dc)
  facets = getindex!(c,e_to_f,dface)
  length(facets) == 2 || return Πf[ only(facets) ]
  edge = get_dface!(fc,stl,dface,Val{Dc-1}())
  Π1 = Πf[ facets[1] ]
  Π2 = Πf[ facets[2] ]
  bisector_plane(edge,Π1,Π2)
end

"""
    bisector_plane(stl::STL,d::Integer,dface::Integer,Πf::AbstractArray)

  Compute the bisector plane of two facets in a `STL` model. The two facets
  must be connected by a `STL` edge (`dface`).

  # Arguments
  - `stl::STL`: The surface model.
  - `d::Integer`: The dimension of the edge (0 for 2D, 1 for 3D).
  - `dface::Integer`: The index of the edge.
  - `Πf::AbstractArray`: The array of planes of the facets of the STL
"""
function bisector_plane(
   stl::STL,
   d::Integer,
   dface::Integer,
   Πf::AbstractArray)

  c = bisector_plane_cache(stl,d)
  bisector_plane!(c,stl,d,dface,Πf)
end

function bisector_plane_cache(stl::STL,d::Integer)
  Dc = num_dims(stl)
  e_to_f = get_faces(stl,d,Dc)
  c = array_cache(e_to_f)
  fc = get_dface_cache(stl,d)
  c,fc
end

function get_facet_to_isempty(stl::STL;atol)
  f_to_isempty = falses(num_cells(stl))
  c = get_cell_cache(stl)
  for f in 1:num_cells(stl)
    facet = get_cell!(c,stl,f)
    if min_height(facet) < atol
      f_to_isempty[f] = true
    end
  end
  f_to_isempty
end

function get_facet_planes(stl::STL)
  c = get_cell_cache(stl)
  [ get_facet_plane!(c,stl,i) for i in 1:num_cells(stl) ]
end

function get_facet_plane!(c,stl::STL,i)
  f = get_cell!(c,stl,i)
  Plane(f)
end

function correct_small_facets_planes!(stl::STL,Πf,f_to_isempty;atol)
  D = num_dims(stl)
  e_to_f = get_faces(stl,D-1,D)
  f_to_e = get_faces(stl,D,D-1)
  full_facets = Int32[]
  queue = Int32[]
  num_new_planes = 0
  Πnew = empty(Πf)
  f_to_new_plane = fill(UNSET,num_cells(stl))
  ec = array_cache(f_to_e)
  fc = array_cache(e_to_f)
  for f in 1:num_cells(stl)
    f_to_isempty[f] || continue
    f_to_new_plane[f] == UNSET || continue
    num_new_planes += 1
    f_to_new_plane[f] = num_new_planes
    empty!(full_facets)
    empty!(queue)
    push!(queue,f)
    head = 1
    while length(queue) ≥ head
      f_curr = queue[head]
      head += 1
      for e in getindex!(ec,f_to_e,f_curr)
        for f_neig in getindex!(fc,e_to_f,e)
          f_neig ≠ f_curr || continue
          if f_to_isempty[f_neig]
            f_to_new_plane[f_neig] == UNSET || continue
            f_to_new_plane[f_neig] = num_new_planes
            push!(queue,f_neig)
          elseif f_to_new_plane[f_neig] ≠ num_new_planes
            f_to_new_plane[f_neig] == num_new_planes
            push!(full_facets,f_neig)
          end
        end
      end
    end
    empty_facets = queue
    Π = _get_mean_plane(Πf,empty_facets,full_facets)
    push!(Πnew,Π)
  end
  for f in 1:num_cells(stl)
    f_to_isempty[f] || continue
    Πf[f] = Πnew[ f_to_new_plane[f] ]
  end
  _check_planes(Πf,f_to_isempty,stl;atol)
  Πf
end

function _get_mean_plane(Πf,empty_facets,full_facets)
  !isempty(full_facets) || @unreachable
  n = zero( normal(first(Πf)) )
  c = zero( center(first(Πf)) )
  for full_f in full_facets
    n += normal(Πf[full_f]) / length(full_facets)
  end
  for empty_f in empty_facets
    c += center(Πf[empty_f]) / length(empty_facets)
  end
  Plane(c,n)
end

function _check_planes(Πf,f_to_isempty,stl;atol)
  D = num_dims(stl)
  v_coords = get_vertex_coordinates(stl)
  f_to_v = get_face_vertices(stl,D)
  c = array_cache(f_to_v)
  for f in 1:num_cells(stl)
    f_to_isempty[f] || continue
    for i in getindex!(c,f_to_v,f)
      v = v_coords[i]
      @assert abs(signed_distance(v,Πf[f])) < atol
    end
  end
end

function get_reflex_planes(stl::STL,Πf)
  Dc = num_dims(stl)
  Dp = num_point_dims(stl)
  c = bisector_plane_cache(stl,Dc-1)
  T_Π = typeof( bisector_plane!(c,stl,Dc-1,1,Πf) )
  Π_r = Vector{T_Π}(undef,num_faces(stl,Dc-1))
  for f in 1:num_faces(stl,Dc-1)
    Π_r[f] = bisector_plane!(c,stl,Dc-1,f,Πf)
  end
  Π_r
end

"""
    surface_plane(stl::STL,reflex_planes,facet_planes,id)

  The plane of the face `id` of the surface (in its numbering over all dimensions): the
  plane of a facet, or the bisector plane of an edge.
"""
function surface_plane(stl::STL,reflex_planes,facet_planes,id::Integer)
  D = num_dims(stl)
  if get_facedims(stl)[id] == D
    facet_planes[id-get_offset(stl,D)]
  else
    reflex_planes[id-get_offset(stl,D-1)]
  end
end
