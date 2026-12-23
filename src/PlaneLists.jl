# The planes that cut polyhedra, and the ids they are known by.
#
# A polyhedron does not store planes: it stores, for each plane *id*, the distances of its
# vertices to that plane, and for each vertex the ids of the planes it lies on. The id says
# where the plane comes from:
#
#   -1, …, -nf              the facets of the background cell (nf of them), `cell_facet_id`
#   -(nf+1), …, -2nf        the same planes moved outwards by the tolerance, `expanded_id`
#   below -2nf              auxiliary planes (the k-d tree splits)
#   positive                a face of the surface in its numbering over all dimensions
#                           (`get_offset(stl,d)` + index): its facets (their planes) and its
#                           edges (the bisector, "reflex", plane of the two facets around)
#
# For a polytope on its own (`facet_planes`, `reflex_planes`) and for the cells of an
# immersed model, the positive ids are faces of the polytope or of the model instead.
#
# A `PlaneList` carries planes together with their ids, which is how the cell cut hands them
# to the polyhedra (`compute_distances!`, `clip`).

"""
    struct PlaneList{P<:AbstractPlane}

  Planes with the ids they are known by in the polyhedra, and the side each one keeps when
  it is used to clip: `interior_is_negative[i]` says that what is kept (the interior of the
  background cell, for its facets) lies on the negative side of plane `i`. Only `clip`
  reads it; `split` keeps both sides.
"""
struct PlaneList{P<:AbstractPlane}
  ids::Vector{Int32}
  planes::Vector{P}
  interior_is_negative::Vector{Bool}
  function PlaneList(ids::Vector{Int32},planes::Vector{P},interior_is_negative::Vector{Bool}) where P<:AbstractPlane
    @check length(ids) == length(planes) == length(interior_is_negative)
    new{P}(ids,planes,interior_is_negative)
  end
end

"Planes that keep their negative side (outward normals), with the given ids."
PlaneList(ids,planes::Vector{<:AbstractPlane}) = PlaneList(collect(Int32,ids),planes,fill(true,length(planes)))

get_plane_ids(a::PlaneList) = a.ids

num_planes(a::PlaneList) = length(a.ids)

"Position of the plane with this `id` in the list (an error if it is not there)."
function plane_index(a::PlaneList,id::Integer)
  i = findfirst(isequal(id),a.ids)
  @check !isnothing(i) "Plane $id is not in the list"
  i
end

get_plane(a::PlaneList,id::Integer) = a.planes[plane_index(a,id)]

# Ids of the planes of a background cell

"Id of the plane of facet `f` of the background cell."
cell_facet_id(f::Integer) = -f

"Whether `id` is the plane of a facet of a background cell with `nf` facets."
is_cell_facet(id::Integer,nf::Integer) = -nf ≤ id < 0

"Facet of the background cell whose plane has this `id`."
cell_facet(id::Integer) = -id

"Id of the plane `id` of a cell with `nf` facets once moved outwards by the tolerance."
expanded_id(id::Integer,nf::Integer) = id - nf

"""
    cell_plane_list(p::Polytope,coords) -> PlaneList

  The planes of the facets of a background cell, with ids `cell_facet_id(f)`.
"""
function cell_plane_list(p::Polytope,coords)
  planes,ids,interior_is_negative = get_cell_planes(p,coords)
  PlaneList(collect(Int32,ids),identity.(planes),collect(Bool,interior_is_negative))
end

# A cell that is a general polytope carries its coordinates. It must be convex: the
# normals point away from its centre. Its facets are those of Gridap's face tables
# (`get_faces(p,D-1,0)`, the numbering of the topology), not those of the walk on its
# graph, which starts anywhere.
function cell_plane_list(p::GeneralPolytope{D},coords=get_vertex_coordinates(p)) where D
  X = get_vertex_coordinates(p)
  centre = sum(X)/length(X)
  planes = map(get_faces(p,D-1,0)) do facet
    n = normalize(facet_direction(X,facet))
    Plane(X[first(facet)], (X[first(facet)]-centre)⋅n < 0 ? -n : n)
  end
  PlaneList(Int32[cell_facet_id(f) for f in eachindex(planes)],planes)
end

facet_direction(X::AbstractVector{<:Point{2}},facet) = orthogonal(X[facet[2]]-X[facet[1]])
facet_direction(X::AbstractVector{<:Point{3}},facet) = signed_area(X,facet)

"""
    expand(a::PlaneList,dist) -> PlaneList

  The planes of a cell moved outwards by `dist`, with ids `expanded_id`.
"""
function expand(a::PlaneList,dist)
  nf = num_planes(a)
  planes = expand_planes(a.planes,a.interior_is_negative,dist)
  PlaneList(Int32[expanded_id(id,nf) for id in a.ids],planes,a.interior_is_negative)
end
