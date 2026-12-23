# The cut of an immersed polytopal model by the cells of a background model (the two-level
# method): for every face of the immersed model (iface), of every dimension, the pieces of
# it in each background cell (cutfaces), as simplices glued to the background. The result is
# GridapEmbedded's `ImmersedDiscreteModel`.
#
# Every immersed cell is a polytope whose vertices carry the ifaces they lie on
# (`metadata=tracking`). It is clipped by the planes of each background cell near it
# (`clip`), and so are its convex pieces (`convex_decomposition`) if it is not convex. The
# cutfaces of a d-iface are the d-faces of the clipped polytopes whose vertices all lie on
# it, as simplices; those of a cell are the cones that fill its clipped convex pieces
# (`foreach_cone_simplex`). Geometry decides only the side of each vertex with respect to
# each plane: which iface a point lies on, and whether two points are the same, is read
# from the data of the vertices.
#
# Ids: an iface is known in the polytopes by its id over all dimensions,
# `get_offset(topo,d) + face` (as the faces of the surface are in the STL cut).

"""
    PolytopalCutter(;dims=nothing,atol=nothing)

  Cutter of an immersed model of general polytopes (convex or not) by a background model
  of strictly convex cells with planar facets (no two facets of a cell on the same plane):

      cut(PolytopalCutter(),bgmodel,imodel) -> ImmersedDiscreteModel

  The background can be Cartesian, simplicial or polytopal (any other model with planar
  facets as `PolytopalDiscreteModel(bgmodel)`). In a polytopal background the reference
  coordinates of a point are its coordinates, as in Gridap.

  * `dims`: the dimensions of the ifaces to cut (default: all, `0:D`).
  * `atol`: vertices closer than `atol` to a plane are on it (default: `1e-10` times the
    smallest side of the bounding boxes of the background cells).

  The reference coordinates of the cutfaces in their ifaces (`point_to_ircoords`) are left
  empty: general polytopes have no reference space.
"""
struct PolytopalCutter{A,B} <: Interfaces.Cutter
  dims::A
  atol::B
end

PolytopalCutter(;dims=nothing,atol=nothing) = PolytopalCutter(dims,atol)

function cut(
  cutter::PolytopalCutter,
  bgmodel::DiscreteModel{D,D},
  imodel::PolytopalDiscreteModel{D,D}) where D

  @notimplementedif !has_convex_cells(get_grid(bgmodel)) "The background cells must be boxes along the axes, simplices or strictly convex polytopes (no two facets of a cell on the same plane); other cells with planar facets as PolytopalDiscreteModel(bgmodel)"
  dims = something(cutter.dims,0:D)
  atol = something(cutter.atol,1e-10*min_box_side(get_grid(bgmodel)))
  topo = get_grid_topology(imodel)
  bg_topo = get_grid_topology(bgmodel)
  bg_polytopes = get_cell_polytopes(get_grid(bgmodel))
  bg_coords = get_cell_coordinates(get_grid(bgmodel))
  bg_inverse_maps = inverse_cell_maps(get_grid(bgmodel))
  bgcell_to_icells = compute_cell_to_facets(bgmodel,get_grid(imodel);bounding_box=true)
  icell_to_bgcells = inverse_index_map(bgcell_to_icells,num_cells(imodel))

  lists = ntuple( k -> CutFaceList{k-1}(topo), Val{D+1}() )
  for icell in 1:num_cells(imodel)
    p = tracked_polytope(topo,icell)
    pieces = convex_decomposition(p,reflex_iface_planes(topo,icell,p);atol)
    for bgcell in icell_to_bgcells[icell]
      bg_polytope = bg_polytopes[bgcell]
      planes = cell_plane_list(bg_polytope,bg_coords[bgcell])
      bg = BackgroundCell(bgcell,planes,bg_inverse_maps[bgcell],bg_topo,bg_polytope)
      q = clip_by_cell(p,planes;atol)
      !isnothing(q) || continue
      convex = length(pieces) == 1 ? [q] : clip_by_cell(pieces,planes;atol)
      foreach(lists) do list
        d = num_dims(list)
        d ∈ dims || return
        # faces are filled with simplices in the convex pieces; the vertices and the edges
        # are those of the cell itself
        for qi in (d ≥ 2 ? convex : (q,))
          add_cutfaces!(list,qi,icell,bg;atol)
        end
      end
    end
  end

  iface_to_cutfaces = Vector{Table{Int32,Vector{Int32},Vector{Int32}}}(undef,D+1)
  cutfaces = map(lists) do list
    num_dims(list) ∈ dims || return nothing
    data,table = immersed_face_data(list)
    iface_to_cutfaces[num_dims(list)+1] = table
    data
  end
  metadata = (;atol,dims=collect(dims),candidates=:bounding_boxes,clipper=:stlcutters)
  ImmersedDiscreteModel(imodel,bgmodel,cutfaces,iface_to_cutfaces,metadata)
end

# The immersed polytopes

# The polytope of an immersed cell with the ifaces each vertex lies on (the faces of the
# cell that contain it) as original faces
function tracked_polytope(topo::GridTopology{D},icell::Integer) where D
  p = get_polytopes(topo)[icell]
  q = GeneralPolytope{D}(get_vertex_coordinates(p),get_graph(p),false,tracking)
  vertex_to_ifaces = get_metadata(q).vertex_to_original_faces
  cell_vertices = view(get_faces(topo,D,0),icell)
  for d in 0:D-1
    face_to_vertices = get_faces(topo,d,0)
    for face in view(get_faces(topo,D,d),icell), vertex in view(face_to_vertices,face)
      lvertex = findfirst(isequal(vertex),cell_vertices)
      push!(vertex_to_ifaces[lvertex],get_offset(topo,d)+face)
    end
  end
  q
end

# The planes that bisect the reflex (D-2)-faces of the immersed cell of polytope `p`, with
# the ids of those faces as ifaces
function reflex_iface_planes(topo::GridTopology{D},icell::Integer,p::GeneralPolytope{D}) where D
  planes = reflex_planes(p)
  cell_vertices = view(get_faces(topo,D,0),icell)
  cell_faces = view(get_faces(topo,D,D-2),icell)
  face_to_vertices = get_faces(topo,D-2,0)
  ids = map(get_plane_ids(planes)) do lface
    vertices = view(cell_vertices,get_faces(p,D-2,0)[lface])
    i = findfirst( face -> issetequal(view(face_to_vertices,face),vertices), cell_faces )
    get_offset(topo,D-2) + cell_faces[i]
  end
  PlaneList(ids,planes.planes)
end

# The background cells

# A background cell as the cut needs it: the planes of its facets, the map to its
# reference space and, to decide who keeps what lies on its boundary, its place in the
# background
struct BackgroundCell{D,P<:AbstractPlane,M,T<:GridTopology{D},R<:Polytope{D}}
  id::Int32
  planes::PlaneList{P}
  inverse_map::M
  topo::T
  polytope::R
end

# Whether the cells of the background are what the cut can clip with: boxes with their
# sides along the axes, simplices or strictly convex polytopes
function has_convex_cells(grid::Grid)
  all( t -> is_strictly_convex(t...), zip(get_cell_polytopes(grid),get_cell_coordinates(grid)) )
end

function is_strictly_convex(p::Polytope{D},coords) where D
  pmin,pmax = first(coords),last(coords)
  is_simplex(p) || ( is_n_cube(p) &&
    all( x -> all( i -> x[i] == pmin[i] || x[i] == pmax[i], 1:D ), coords ) )
end

# No reflex faces and no two facets on the same plane (in a convex polytope, those with
# the same normal): what lies on the planes of several facets is then on the face where
# they meet, which `is_kept` relies on
function is_strictly_convex(p::GeneralPolytope,coords;tol=1e-10)
  num_planes(reflex_planes(p;tol)) == 0 || return false
  normals = map(normal,cell_plane_list(p).planes)
  all( i -> all( j -> norm(normals[i]-normals[j]) > tol, 1:i-1 ), eachindex(normals) )
end

# For each cell, the map from the physical space to its reference space; in a polytopal
# grid both are the same
inverse_cell_maps(grid::Grid) = lazy_map(inverse_map,get_cell_map(grid))
inverse_cell_maps(grid::PolytopalGrid) = get_cell_map(grid)

# `q` inside the background cell of these `planes`, or nothing. The vertices on the
# planes are kept (`boundary=true`), as the STL cut does with the surface.
function clip_by_cell(q::GeneralPolytope,planes::PlaneList;atol)
  q = copy_for_clipping(q)
  compute_distances!(q,planes;atol)
  clip(q,planes;boundary=true)
end

function clip_by_cell(pieces::Vector{P},planes::PlaneList;atol) where P<:GeneralPolytope
  clipped = P[]
  for piece in pieces
    q = clip_by_cell(piece,planes;atol)
    isnothing(q) || push!(clipped,q)
  end
  clipped
end

# Whether the background cell keeps the face of `q` with these vertices. A face on the
# boundary of the cell (all its vertices at distance exactly zero of some facets, so on the
# background face where those facets meet: the largest face of the cell on all of them,
# found without coordinates) is kept only by the first of the cells around that background
# face.
function is_kept(bg::BackgroundCell{D},q::GeneralPolytope,face) where D
  data = get_metadata(q)
  lfacets = Int[]
  for id in get_plane_ids(bg.planes)
    distances = get_plane_distances(data,id)
    all( v -> iszero(distances[v]), face ) && push!(lfacets,cell_facet(id))
  end
  !isempty(lfacets) || return true
  for d in D-1:-1:0
    lfaces = mapreduce( lfacet -> get_faces(bg.polytope,D-1,d)[lfacet], intersect, lfacets )
    !isempty(lfaces) || continue
    bgface = get_faces(bg.topo,D,d)[bg.id][only(lfaces)]
    return bg.id == minimum(get_faces(bg.topo,d,D)[bgface])
  end
  @unreachable "The facets of a convex cell that meet have a face in common"
end

# The cutfaces

# The cutfaces of the d-ifaces while they are found: the simplices (d+1 points each), the
# background cell and the iface of each of them, and the points. `ifaces` are the ids of
# the d-ifaces over all dimensions; each iface is cut in one of the cells around it only,
# its owner.
struct CutFaceList{d,D}
  ifaces::UnitRange{Int}
  iface_to_owner::Vector{Int32}
  points::Vector{Int32}
  cutface_to_bgcell::Vector{Int32}
  cutface_to_iface::Vector{Int32}
  coords::Vector{Point{D,Float64}}
  rcoords::Vector{Point{D,Float64}}
end

function CutFaceList{d}(topo::GridTopology{D}) where {d,D}
  ifaces = get_offset(topo,d) .+ (1:num_faces(topo,d))
  iface_to_owner = collect(Int32,lazy_map(first,get_faces(topo,d,D)))
  P = Point{D,Float64}
  CutFaceList{d,D}(ifaces,iface_to_owner,Int32[],Int32[],Int32[],P[],P[])
end

num_dims(::CutFaceList{d}) where d = d

# The cutfaces in `q`, a clipped polytope of the cell `icell` (convex, for `d ≥ 2`): of
# the cell itself,
function add_cutfaces!(list::CutFaceList{D,D},q::GeneralPolytope{D},icell::Integer,bg::BackgroundCell;atol) where D
  points = zeros(Int32,num_vertices(q))
  foreach_cone_simplex(q) do simplex
    add_cutface!(list,q,simplex,icell,bg,points;atol)
  end
end

# and of the d-ifaces of the cell that it owns: the d-faces of `q` whose vertices all lie
# on one
function add_cutfaces!(list::CutFaceList{d,D},q::GeneralPolytope{D},icell::Integer,bg::BackgroundCell;atol) where {d,D}
  parent = get_metadata(q).vertex_to_parent_vertex
  points = zeros(Int32,num_vertices(q))
  for face in cut_faces(q,Val{d}())
    iface = common_iface(q,face,list.ifaces)
    (iface ≠ 0 && list.iface_to_owner[iface] == icell && is_kept(bg,q,face)) || continue
    foreach_fan_simplex(face,parent) do simplex
      add_cutface!(list,q,simplex,iface,bg,points;atol)
    end
  end
end

# One cutface: a simplex on vertices of `q`. `points` are the points of the vertices of
# `q` already in the list (0 if not yet). Flat simplices, which come from the straight
# angles of the immersed polytopes, are left out.
function add_cutface!(list::CutFaceList{d},q::GeneralPolytope,simplex::NTuple,iface,bg::BackgroundCell,points;atol) where d
  X = get_vertex_coordinates(q)
  parent = get_metadata(q).vertex_to_parent_vertex
  d == 0 || measure(simplex_face(map( v -> X[v], simplex ))) > atol^d || return
  for v in simplex
    v = parent[v]
    if points[v] == 0
      push!(list.coords,X[v])
      push!(list.rcoords,evaluate(bg.inverse_map,X[v]))
      points[v] = length(list.coords)
    end
    push!(list.points,points[v])
  end
  push!(list.cutface_to_bgcell,bg.id)
  push!(list.cutface_to_iface,iface)
end

# The d-faces of `q`, each as the tuple or list of its vertices. Vertices at the same place
# are one vertex (their parent); faces that collapse are left out.
function cut_faces(q::GeneralPolytope,::Val{0})
  parent = get_metadata(q).vertex_to_parent_vertex
  [ (Int32(v),) for v in 1:num_vertices(q) if parent[v] == v ]
end

function cut_faces(q::GeneralPolytope,::Val{1})
  parent = get_metadata(q).vertex_to_parent_vertex
  edges = NTuple{2,Int32}[]
  foreach_edge(q) do v,w
    parent[v] ≠ parent[w] && push!(edges,minmax(parent[v],parent[w]))
  end
  unique!(sort!(edges))
end

function cut_faces(q::GeneralPolytope{3},::Val{2})
  parent = get_metadata(q).vertex_to_parent_vertex
  faces = Vector{Int32}[]
  foreach_face(q) do cycle
    face = Int32[]
    for v in cycle
      if isempty(face) || parent[v] ∉ (first(face),last(face))
        push!(face,parent[v])
      end
    end
    length(face) ≥ 3 && push!(faces,face)
  end
  # where the cell only touches the background cell, the clip is flat and its faces come
  # twice, one per side
  unique(sort,faces)
end

# The iface among `ifaces` (ids over all dimensions) that contains all the vertices of a
# face of `q`, as its index in `ifaces`; 0 if there is none
function common_iface(q::GeneralPolytope,face,ifaces::UnitRange)
  vertex_to_ifaces = get_metadata(q).vertex_to_original_faces
  for id in vertex_to_ifaces[first(face)]
    if id ∈ ifaces && all( v -> id ∈ vertex_to_ifaces[v], face )
      return Int32(id - first(ifaces) + 1)
    end
  end
  Int32(0)
end

# The cutfaces as GridapEmbedded stores them, sorted by iface, and the table iface →
# cutfaces
function immersed_face_data(list::CutFaceList{d}) where d
  order = sortperm(list.cutface_to_iface)
  points = vec(reshape(list.points,d+1,:)[:,order])
  cell_to_points = Table(points,collect(Int32,1:d+1:length(points)+1))
  subfaces = SubFaceData{d}(cell_to_points,list.cutface_to_bgcell[order],list.coords,list.rcoords)
  ptrs = zeros(Int32,length(list.ifaces)+1)
  for iface in list.cutface_to_iface
    ptrs[iface+1] += 1
  end
  length_to_ptrs!(ptrs)
  ImmersedFaceData(subfaces,Point{d,Float64}[]), Table(collect(Int32,1:length(order)),ptrs)
end
