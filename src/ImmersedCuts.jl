# The cut of an immersed polytopal model by the cells of a background model (the two-level
# method): for every face of the immersed model (iface), of every dimension, the pieces of
# it in each background cell (cutfaces), as simplices glued to the background. The result is
# GridapEmbedded's `ImmersedDiscreteModel`.
#
# Every immersed cell is a polytope whose vertices carry the ifaces they lie on
# (`metadata=tracking`). It is clipped by the planes of each background cell near it
# (`clip`), and so are its convex pieces (`convex_decomposition`) if it is not convex. The
# cutfaces of a d-iface are the d-faces of the clipped polytopes whose vertices all lie on
# it. Geometry decides only the side of each vertex with respect to each plane: which iface
# a point lies on, and whether two points are the same, is read from the data of the
# vertices.

"""
    PolytopalCutter(;dims=nothing,atol=nothing)

  Cutter of an immersed model of general polytopes (convex or not) by a Cartesian
  background model:

      cut(PolytopalCutter(),bgmodel,imodel) -> ImmersedDiscreteModel

  * `dims`: the dimensions of the ifaces to cut (default: all, `0:D`).
  * `atol`: vertices closer than `atol` to a plane are on it (default: `1e-10` times the
    smallest size of the background cells).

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
  bgmodel::CartesianDiscreteModel{D},
  imodel::PolytopalDiscreteModel{D,D}) where D

  dims = something(cutter.dims,0:D)
  atol = something(cutter.atol,1e-10*minimum(get_cartesian_descriptor(bgmodel).sizes))
  topo = get_grid_topology(imodel)
  offsets = iface_offsets(topo)
  iface_to_owner = [ map(first,get_faces(topo,d,D)) for d in 0:D ]
  bg_polytope = only(get_polytopes(bgmodel))
  bg_coords = get_cell_coordinates(get_grid(bgmodel))
  bg_owners = BackgroundOwners(bgmodel)
  icell_to_bgcells = candidate_bgcells(bgmodel,get_grid(imodel))

  pieces = [ d in dims ? [ CutPiece{D}[] for _ in 1:num_faces(topo,d) ] : Vector{CutPiece{D}}[] for d in 0:D ]
  for icell in 1:num_cells(imodel)
    P = tracked_polytope(topo,icell,offsets)
    planes,ids = reflex_iface_planes(topo,icell,offsets)
    convex_pieces = isempty(ids) ? nothing : convex_decomposition(P,planes,ids;atol)
    for bgcell in icell_to_bgcells[icell]
      Πk = cell_plane_list(bg_polytope,bg_coords[bgcell])
      Q = clip_by_cell(P,Πk;atol)
      !isnothing(Q) || continue
      Qs = isnothing(convex_pieces) ? [Q] :
        filter(!isnothing,[ clip_by_cell(q,Πk;atol) for q in convex_pieces ])
      for d in dims
        # faces need convex polytopes to be filled with simplices; edges and vertices do not
        for q in (d ≥ 2 ? Qs : (Q,)), face in cut_faces(q,Val{d}())
          iface = iface_of(q,face,d,offsets)
          !isnothing(iface) || continue
          d == D || iface_to_owner[d+1][iface] == icell || continue
          d == D || is_owner(bg_owners,bgcell,cell_facets_through(q,face,Πk)) || continue
          X = get_vertex_coordinates(q)
          simplices = face_simplices(q,face,Val{d}())
          # flat simplices come from the straight angles of the immersed polytopes
          d == 0 || filter!( s -> simplex_measure(X,s) > atol^d, simplices )
          !isempty(simplices) || continue
          push!(pieces[d+1][iface],CutPiece(Int32(bgcell),simplices,X))
        end
      end
    end
  end

  bg_inverse_maps = lazy_map(inverse_map,get_cell_map(get_grid(bgmodel)))
  iface_to_cutfaces = Vector{Table{Int32,Vector{Int32},Vector{Int32}}}(undef,D+1)
  cutfaces = ntuple(Val{D+1}()) do k
    k-1 in dims || return nothing
    data,table = immersed_face_data(Val{k-1}(),pieces[k],bg_inverse_maps)
    iface_to_cutfaces[k] = table
    data
  end
  metadata = (;atol,dims=collect(dims),candidates=:bounding_boxes,clipper=:stlcutters)
  ImmersedDiscreteModel(imodel,bgmodel,cutfaces,iface_to_cutfaces,metadata)
end

# The piece of an iface in a background cell: simplices on the vertices of a clipped polytope
struct CutPiece{D}
  bgcell::Int32
  simplices::Vector{Vector{Int32}}
  coords::Vector{Point{D,Float64}}
end

# Candidates

# For each immersed cell, the background cells whose (slightly expanded) box meets its
# bounding box
function candidate_bgcells(bgmodel::CartesianDiscreteModel,igrid::Grid)
  expansion = 1e-3
  desc = get_cartesian_descriptor(bgmodel)
  @notimplementedif desc.map !== identity
  cell_ids = LinearIndices(desc.partition)
  bg_coords = get_cell_coordinates(get_grid(bgmodel))
  icell_to_bgcells = map(get_cell_coordinates(igrid)) do X
    pmin,pmax = reduce((a,b)->min.(a,b),X),reduce((a,b)->max.(a,b),X)
    bgcells = Int32[]
    for index in get_cells_around(desc,pmin,pmax)
      bgcell = cell_ids[index]
      cmin,cmax = bg_coords[bgcell][1],bg_coords[bgcell][end]
      Δ = (cmax-cmin)*expansion
      if all(Tuple(pmin) .≤ Tuple(cmax+Δ)) && all(Tuple(cmin-Δ) .≤ Tuple(pmax))
        push!(bgcells,bgcell)
      end
    end
    bgcells
  end
  Table(icell_to_bgcells)
end

# The immersed polytopes

# The ifaces of all dimensions in one numbering: the d-face f is `offsets[d+1] + f`
iface_offsets(topo::GridTopology{D}) where D = cumsum([0;[ num_faces(topo,d) for d in 0:D-1 ]])

iface_dim(offsets,id) = findlast(<(id),offsets) - 1

# The polytope of an immersed cell with the ifaces each vertex lies on (those of the cell
# that contain it, the cell included) as original faces
function tracked_polytope(topo::GridTopology{D},icell::Integer,offsets) where D
  p = get_polytopes(topo)[icell]
  q = GeneralPolytope{D}(get_vertex_coordinates(p),get_graph(p),false,tracking)
  vertex_to_ifaces = get_metadata(q).vertex_to_original_faces
  for (lvertex,vertex) in enumerate(get_faces(topo,D,0)[icell])
    for d in 0:D, face in get_faces(topo,D,d)[icell]
      if vertex ∈ get_faces(topo,d,0)[face]
        push!(vertex_to_ifaces[lvertex],offsets[d+1]+face)
      end
    end
  end
  q
end

# The bisector planes of the reflex (D-2)-faces of an immersed cell, with the ids of those
# faces as ifaces
function reflex_iface_planes(topo::GridTopology{D},icell::Integer,offsets) where D
  p = get_polytopes(topo)[icell]
  lfaces,planes = reflex_faces(p)
  cell_vertices = get_faces(topo,D,0)[icell]
  cell_faces = get_faces(topo,D,D-2)[icell]
  face_to_vertices = get_faces(topo,D-2,0)
  ids = map(lfaces) do lface
    vertices = cell_vertices[get_faces(p,D-2,0)[lface]]
    i = findfirst( face -> issetequal(face_to_vertices[face],vertices), cell_faces )
    Int32(offsets[D-1]+cell_faces[i])
  end
  planes,ids
end

# `q` inside the background cell of planes `Πk`, or nothing. The vertices on the planes
# are kept (`boundary=true`), as the STL cut does with the surface.
function clip_by_cell(q::GeneralPolytope,Πk::PlaneList;atol)
  q = copy_for_clipping(q)
  compute_distances!(q,Πk;atol)
  clip(q,Πk;boundary=true)
end

# The faces of a clipped polytope

# The d-faces of `q`, each as the list of its vertices. Vertices at the same place are one
# vertex (their parent); faces that collapse are left out.
function cut_faces(q::GeneralPolytope,::Val{0})
  parent = get_metadata(q).vertex_to_parent_vertex
  [ Int32[v] for v in 1:num_vertices(q) if parent[v] == v ]
end

function cut_faces(q::GeneralPolytope,::Val{1})
  parent = get_metadata(q).vertex_to_parent_vertex
  edges = Set{Tuple{Int32,Int32}}()
  for v in 1:num_vertices(q), w in get_graph(q)[v]
    if w ∉ (UNSET,OPEN) && parent[v] ≠ parent[w]
      push!(edges,minmax(parent[v],parent[w]))
    end
  end
  [ Int32[a,b] for (a,b) in edges ]
end

function cut_faces(q::GeneralPolytope,::Val{2})
  parent = get_metadata(q).vertex_to_parent_vertex
  faces = Vector{Int32}[]
  foreach_cycle(q) do cycle
    face = collapse(cycle,parent)
    isempty(face) || push!(faces,face)
  end
  # where the polytope only touches the background cell, the clip is flat and its faces
  # come twice, one per side
  unique(sort,faces)
end

function cut_faces(q::GeneralPolytope{3},::Val{3})
  parent = get_metadata(q).vertex_to_parent_vertex
  first_vertex = component_first_vertices(q)
  [ unique(parent[findall(isequal(v),first_vertex)]) for v in unique(first_vertex) if v ≠ 0 ]
end

# `f(cycle)` for the 2-faces of `q` as cycles of vertices: the components of a polygon,
# the faces of a polyhedron
function foreach_cycle(f,q::GeneralPolytope{2})
  graph = get_graph(q)
  seen = falses(num_vertices(q))
  cycle = Int32[]
  for v in 1:num_vertices(q)
    (isactive(q,v) && !seen[v]) || continue
    empty!(cycle)
    while !seen[v]
      seen[v] = true
      push!(cycle,v)
      v = graph[v][2]
    end
    f(cycle)
  end
end

foreach_cycle(f,q::GeneralPolytope{3}) = foreach_face(f,q)

# The parents of the vertices of a cycle without repetitions; empty with fewer than three
function collapse(cycle,parent)
  face = Int32[]
  for v in cycle
    p = parent[v]
    if isempty(face) || (face[end] ≠ p && face[1] ≠ p)
      push!(face,p)
    end
  end
  length(face) ≥ 3 ? face : empty!(face)
end

# The simplices of a convex d-face
face_simplices(q,face,::Val{0}) = [ Int32.(face) ]
face_simplices(q,face,::Val{1}) = [ Int32.(face) ]
face_simplices(q,face,::Val{2}) = fan(face)

# a cone from the first vertex of the component over its faces that do not contain it
function face_simplices(q::GeneralPolytope{3},face,::Val{3})
  apex = first(face)
  simplices = Vector{Int32}[]
  for cycle in cut_faces(q,Val{2}())
    (first(cycle) ∈ face && apex ∉ cycle) || continue
    for triangle in fan(cycle)
      push!(simplices,Int32[apex;triangle])
    end
  end
  simplices
end

fan(cycle) = [ Int32[cycle[1],cycle[i],cycle[i+1]] for i in 2:length(cycle)-1 ]

# Measure of the simplex `s` (ids in `X`), of any dimension up to that of the space
function simplex_measure(X,s)
  d = length(s)-1
  edges = ntuple( i -> X[s[i+1]]-X[s[1]], d )
  gram = [ edges[i]⋅edges[j] for i in 1:d, j in 1:d ]
  sqrt(max(det(gram),0)) / factorial(d)
end

# The d-iface that contains all the vertices of a face (nothing if there is none)
function iface_of(q::GeneralPolytope,face,d::Integer,offsets)
  vertex_to_ifaces = get_metadata(q).vertex_to_original_faces
  for id in vertex_to_ifaces[first(face)]
    if iface_dim(offsets,id) == d && all( v -> id ∈ vertex_to_ifaces[v], face )
      return id - offsets[d+1]
    end
  end
  nothing
end

# Which background cell keeps a cutface

# The facets of the background cell (planes `Πk`) that contain all the vertices of a face:
# their distances are exactly zero
function cell_facets_through(q::GeneralPolytope,face,Πk::PlaneList)
  data = get_metadata(q)
  [ cell_facet(id) for id in get_plane_ids(Πk)
    if all( v -> iszero(get_plane_distances(data,id)[v]), face ) ]
end

"""
    BackgroundOwners(bgmodel)

  A cutface lying on a face of the background shared by several cells (the intersection of
  some facets of the cell) is kept only in the first of those cells. The background face
  is found from the polytope of the cell, without coordinates.
"""
struct BackgroundOwners{D,T<:GridTopology{D},P<:Polytope{D}}
  topo::T
  polytope::P
end

function BackgroundOwners(bgmodel::DiscreteModel)
  BackgroundOwners(get_grid_topology(bgmodel),only(get_polytopes(bgmodel)))
end

function is_owner(owners::BackgroundOwners{D},bgcell::Integer,lfacets) where D
  !isempty(lfacets) || return true
  d = D - length(lfacets)
  lfaces = mapreduce( lfacet -> get_faces(owners.polytope,D-1,d)[lfacet], intersect, lfacets )
  bgface = get_faces(owners.topo,D,d)[bgcell][only(lfaces)]
  bgcell == minimum(get_faces(owners.topo,d,D)[bgface])
end

# Storage

# The `ImmersedFaceData` of the d-ifaces from their pieces, and the table iface → cutfaces
function immersed_face_data(::Val{d},iface_to_pieces::Vector{Vector{CutPiece{D}}},bg_inverse_maps) where {d,D}
  cell_to_points = Vector{Int32}[]
  cell_to_bgcell = Int32[]
  coords,rcoords = Point{D,Float64}[],Point{D,Float64}[]
  ptrs = zeros(Int32,length(iface_to_pieces)+1)
  for (iface,pieces) in enumerate(iface_to_pieces), piece in pieces
    vertices = unique(reduce(vcat,piece.simplices))
    point = Dict( v => Int32(length(coords)+i) for (i,v) in enumerate(vertices) )
    for v in vertices
      push!(coords,piece.coords[v])
      push!(rcoords,evaluate(bg_inverse_maps[piece.bgcell],piece.coords[v]))
    end
    for simplex in piece.simplices
      push!(cell_to_points,[ point[v] for v in simplex ])
      push!(cell_to_bgcell,piece.bgcell)
    end
    ptrs[iface+1] += length(piece.simplices)
  end
  length_to_ptrs!(ptrs)
  subfaces = SubFaceData{d}(Table(cell_to_points),cell_to_bgcell,coords,rcoords)
  ImmersedFaceData(subfaces,Point{d,Float64}[]), Table(collect(Int32,1:length(cell_to_bgcell)),ptrs)
end
