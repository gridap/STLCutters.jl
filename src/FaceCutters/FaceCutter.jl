# The conforming cut of a Cartesian background by a closed triangulated surface
# (`FaceCutter`): instead of clipping every background cell by planes (which is local to
# the cell, so the cut cells of neighbouring cells do not match), the background *faces*
# are cut, once, and each cut cell is assembled from its faces with Gridap's
# `polyhedron_from_faces`. The result is a conforming `PolytopalDiscreteModel` of general
# (non-convex) polyhedra.
#
# * Every entity of the cut is a pair (background entity, surface entity) with a global
#   key, and incidences follow from membership, not from geometry: neighbouring cells use
#   the same vertices and faces by construction.
# * Geometry enters only through a few predicates, evaluated exactly (floating-point
#   filter, rational fallback). Degenerate positions are resolved by Simulation of
#   Simplicity: the background is translated by the infinitesimal vector (ε,ε²,ε³).
#
# Files: this one (`FaceCutter`, `face_cut`, the assembly of the model), and for its
# parts `ExactPredicates.jl`, `TriSurfaces.jl` (`TriSurface`), `CutComplexes.jl` (the
# vertices of the cut and what they lie on), `FaceSubdivisions.jl` (the background faces
# cut into regions), `CellPolytopes.jl` (the polytopes of each cell); `Diagnostics.jl` (is
# the background fine enough: `resolution_report`, `topology_report`) and
# `GenusRemoval.jl` (`face_cut_genus_free`).
#
# Brought from EmbeddedPolytopal.jl (`reports/01_face_cutter`, where the design notes, the
# report and the proofs are). Limitations: Cartesian backgrounds, 3D, closed surfaces.
# Cut cells can have more than 127 faces: Gridap's preference `local_integer_type` must
# then be `"Int16"`.

"""
    FaceCutter(;genus_free=false,options...)

  Cutter that returns a conforming polytopal model:

      cut(FaceCutter(),bgmodel,geo::STLGeometry) -> FaceCutResult

  `result.model` is a `PolytopalDiscreteModel` with the uncut cells of the Cartesian
  `bgmodel` and, for every cut cell, its polytopes inside and outside the surface;
  `result.cell_to_bgcell`, `result.cell_to_inout` (`IN` / `OUT`) and
  `result.cell_is_cut` describe its cells.

  With `genus_free=true` the cells with tunnels are split ([`face_cut_genus_free`](@ref)).
  The `options` are those of [`face_cut`](@ref) (`merge_tol`, `collapse_tol`, ...).
"""
struct FaceCutter{T} <: Interfaces.Cutter
  genus_free::Bool
  options::T
end

FaceCutter(;genus_free=false,options...) = FaceCutter(genus_free,options)

function cut(cutter::FaceCutter,bgmodel::DiscreteModel,geo::STLGeometry)
  cut(cutter,bgmodel,TriSurface(geo))
end

function cut(cutter::FaceCutter,bgmodel::DiscreteModel,S::TriSurface)
  cutting = cutter.genus_free ? face_cut_genus_free : face_cut
  cutting(bgmodel,S;cutter.options...)
end

# The model

"""
    populate_topology!(topo::PolytopalGridTopology)

Fills the cell-to-face and cell-to-edge connectivities of a 3D polytopal topology by
hashing the (sorted) global vertex sets of the local faces of every cell. This is the
same identification rule as Gridap's (faces are matched by their vertex sets) but linear
in the number of faces, instead of quadratic in the number of faces per cell.
"""
function populate_topology!(topo::PolytopalGridTopology{3})
  c2v = get_faces(topo,3,0)
  polys = get_polytopes(topo)
  nv = length(get_vertex_coordinates(topo))
  for d in (1,2)
    key_to_face = Dict{Vector{Int32},Int32}()
    face_vertices = Vector{Int32}[]
    cell_faces = Vector{Int32}[]
    for (c,p) in enumerate(polys)
      gv = c2v[c]
      cf = Int32[]
      for lf in get_faces(p,d,0)
        verts = gv[lf]
        f = get!(key_to_face,sort(verts)) do
          push!(face_vertices,verts); Int32(length(face_vertices))
        end
        push!(cf,f)
      end
      push!(cell_faces,cf)
    end
    f2v = Table(face_vertices)
    c2f = Table(cell_faces)
    topo.n_m_to_nface_to_mfaces[d+1,1] = f2v
    topo.n_m_to_nface_to_mfaces[1,d+1] = generate_cells_around(f2v,nv)
    topo.n_m_to_nface_to_mfaces[4,d+1] = c2f
    topo.n_m_to_nface_to_mfaces[d+1,4] = generate_cells_around(c2f,length(face_vertices))
  end
  return topo
end

struct FaceCutResult
  model          :: PolytopalDiscreteModel
  cell_to_bgcell :: Vector{Int32}
  cell_to_inout  :: Vector{Int8}
  cell_is_cut    :: Vector{Bool}
  cc             :: CutComplex
end

"""
    face_cut(bgmodel, S; collapse_tol=0, merge_tol=0, fast_topology=true) -> FaceCutResult

Conforming polytopal mesh of the Cartesian `bgmodel` cut by the closed surface `S`.
Uncut cells are kept as hexahedra (as `Polyhedron`s), cut cells are split into their
IN/OUT polytopes.

Optional post-processing of degenerate entities (both preserve conformity):
- `merge_tol > 0`: polytopes with volume below `merge_tol*|K|` are agglomerated with a
  face-neighbour in the same background cell (`agglomerate_small!`).
- `collapse_tol > 0`: vertices closer than `collapse_tol*diam` are merged globally and
  the faces/polytopes are cleaned up (`collapse_coincident!`).

Cells may have genus > 0 or voids (valid polytopes, reported by `topology_report`). See
`resolution_report` to assess the background before cutting, and `face_cut_genus_free`
(GenusRemoval.jl, optional add-on) to remove genus without changing the background.
"""
function face_cut(bgmodel::DiscreteModel{3,3},S::TriSurface;collapse_tol=0.0,merge_tol=0.0,fast_topology=true)
  bg = CartesianBG(bgmodel)
  cc, cell_polys, cell_label = cut_cells(bg,S;merge_tol,collapse_tol)
  return assemble_model(bgmodel,cc,cell_polys,cell_label,cc.coords;fast_topology)
end

"""
    cut_cells(bg::CartesianBG, S; merge_tol, collapse_tol) -> (cc, cell_polys, cell_label)

Polytopes of every cell: `cell_polys[cid]` is `nothing` for uncut cells (label in
`cell_label[cid]`) or a vector of `CellPolytope`s. Vertex ids refer to `cc.coords`, with the
background vertices first.
"""
function cut_cells(bg::CartesianBG,S::TriSurface;merge_tol=0.0,collapse_tol=0.0,allow_ambiguous_voids=false)
  cc = CutComplex(bg,S)
  ncells = prod(bg.n)
  cell_polys = Vector{Union{Nothing,Vector{CellPolytope}}}(undef,ncells)
  cell_label = zeros(Int8,ncells)
  for k in 0:bg.n[3]-1, j in 0:bg.n[2]-1, i in 0:bg.n[1]-1
    I = (i,j,k); cid = cell_id(bg,I)
    if !is_cut_cell(cc,I)
      labs = [vertex_label(cc,J) for J in vcat(face_corners(3,I),face_corners(3,set_axis(I,3,I[3]+1)))]
      all(isequal(labs[1]),labs) || error("Uncut cell $I with mixed labels")
      cell_polys[cid] = nothing; cell_label[cid] = labs[1]
    else
      cell_polys[cid] = cell_polytopes(cc,I)
    end
  end
  if !allow_ambiguous_voids && !isempty(cc.ambiguous_voids)
    I, _ = first(cc.ambiguous_voids)
    error("Cell $I: void inside a cell with several components of the enclosing label. "*
          "Use `face_cut_genus_free` (its refinement resolves the containment) or refine the background.")
  end
  # Zero-volume polytopes are merged first (they are still manifold), then the
  # coincident vertices are collapsed.
  if merge_tol > 0
    for k in 0:bg.n[3]-1, j in 0:bg.n[2]-1, i in 0:bg.n[1]-1
      I = (i,j,k); cid = cell_id(bg,I)
      isnothing(cell_polys[cid]) && continue
      cellvol = prod(ntuple(a -> bg.X[a][I[a]+2] - bg.X[a][I[a]+1], 3))
      agglomerate_small!(cell_polys[cid],cc.coords,cellvol;tol=merge_tol)
    end
  end
  if collapse_tol > 0
    diam = norm(vertex_coords(bg,bg.n) - vertex_coords(bg,(0,0,0)))
    collapse_coincident!(cell_polys,cc.coords,prod(bg.n .+ 1);tol=collapse_tol*diam)
  end
  return cc, cell_polys, cell_label
end

"""
    assemble_model(bgmodel, cc, cell_polys, cell_label, coords; fast_topology) -> FaceCutResult

Builds the Gridap model. `coords[1:nbg]` must be the vertices of `bgmodel` (Gridap
numbering); only the used vertices are kept.
"""
function assemble_model(bgmodel,cc,cell_polys,cell_label,coords;fast_topology=true)
  hex_nodes = get_cell_node_ids(bgmodel)
  cell_nodes = Vector{Int32}[]
  polys = Polyhedron{3,Float64,Nothing}[]
  c2bg = Int32[]; c2io = Int8[]; iscut = Bool[]
  for cid in eachindex(cell_polys)
    if isnothing(cell_polys[cid])
      nodes = collect(Int32,hex_nodes[cid])
      push!(cell_nodes,nodes); push!(polys,Polyhedron(HEX,coords[nodes]))
      push!(c2bg,cid); push!(c2io,cell_label[cid]); push!(iscut,false)
    else
      for (faces,io) in cell_polys[cid]
        nodes = unique(reduce(vcat,faces))
        g2l = Dict(v => Int32(l) for (l,v) in enumerate(nodes))
        lfaces = [map(v -> g2l[v], f) for f in faces]
        p, _ = polyhedron_from_faces(coords[nodes],lfaces)
        push!(cell_nodes,nodes); push!(polys,p)
        push!(c2bg,cid); push!(c2io,io); push!(iscut,true)
      end
    end
  end
  used = sort!(unique(reduce(vcat,cell_nodes)))
  old2new = zeros(Int32,length(coords)); old2new[used] .= 1:length(used)
  X = coords[used]
  c2n = Table([old2new[nodes] for nodes in cell_nodes])
  topo = PolytopalGridTopology(X,c2n,polys)
  fast_topology && populate_topology!(topo)
  grid = PolytopalGrid(X,c2n,polys)
  model = PolytopalDiscreteModel(grid,topo,FaceLabeling(topo))
  return FaceCutResult(model,c2bg,c2io,iscut,cc)
end

"""
    collapse_coincident!(cell_polys, coords, nbg; tol)

Merges (globally) the vertices closer than `tol`, the background vertices `1:nbg` being
the representatives, and cleans up every polytope: repeated consecutive vertices are
removed from the face cycles, cycles that touch themselves are split, faces with less
than 3 vertices are dropped, and pairs of opposite faces inside a polytope (flat parts)
cancel. All operations are functions of the face cycles only, and commute with reversing
a cycle, so the two copies of a shared face are transformed identically: conformity is
preserved. Polytopes left without faces (flat) disappear.

Merges are tentative (closest pairs first) and accepted only if every polytope containing
the merged vertices remains a closed 2-manifold. A rejected merge is rejected globally,
so this does not affect conformity. Rejections are genuine: e.g. where the surface is
tangent to a background plane the region is pinched at a point, which no manifold
polytope can represent, and the (infinitesimal) gap left by the perturbation is kept.
"""
function collapse_coincident!(cell_polys,coords,nbg;tol)
  # All polytopes, and the polytopes around each vertex
  polys = [(c,k) for c in eachindex(cell_polys) if !isnothing(cell_polys[c]) for k in eachindex(cell_polys[c])]
  vert_polys = Dict{Int32,Vector{Int}}()
  for (i,(c,k)) in enumerate(polys), f in cell_polys[c][k][1], v in f
    l = get!(vert_polys,v,Int[]); (isempty(l) || l[end] != i) && push!(l,i)
  end
  # Union-find of vertices (representative: smallest id, so background vertices win)
  parent = Dict{Int32,Int32}(v => v for v in keys(vert_polys))
  members = Dict{Int32,Vector{Int32}}(v => [v] for v in keys(vert_polys))
  # No path compression: merges are tentative and may be reverted
  find(v) = (p = parent[v]; p == v ? v : find(p))
  cleaned(i) = clean_polytope(cell_polys[polys[i][1]][polys[i][2]],find)

  # Candidate pairs (spatial hashing), closest first
  h = 4*tol
  key(x) = ntuple(a -> floor(Int,x[a]/h), 3)
  buckets = Dict{NTuple{3,Int},Vector{Int32}}()
  for v in keys(vert_polys); push!(get!(buckets,key(coords[v]),Int32[]),v); end
  pairs = Tuple{Float64,Int32,Int32}[]
  for v in keys(vert_polys), d in Iterators.product(-1:1,-1:1,-1:1)
    for w in get(buckets,key(coords[v]) .+ d,Int32[])
      dist = norm(coords[v]-coords[w])
      (w > v && dist <= tol) && push!(pairs,(dist,v,w))
    end
  end
  sort!(pairs)

  # Tentative merges: accepted only if every affected polytope stays a closed 2-manifold
  # (a merge may be impossible, e.g. at a tangency the region is genuinely pinched).
  for (_,v,w) in pairs
    rv, rw = find(v), find(w)
    rv == rw && continue
    (rv <= nbg && rw <= nbg) && error("Two background vertices closer than $tol")
    lo, hi = minmax(rv,rw)
    parent[hi] = lo
    affected = unique(i for u in (members[lo]...,members[hi]...) for i in vert_polys[u])
    if all(i -> (q = cleaned(i); isempty(q[1]) || is_closed_manifold(q[1])), affected)
      append!(members[lo],members[hi])
    else
      parent[hi] = hi
    end
  end

  # Apply the merges
  for ps in cell_polys
    isnothing(ps) && continue
    for k in eachindex(ps)
      ps[k] = clean_polytope(ps[k],find)
    end
    filter!(p -> !isempty(p[1]),ps)
  end
  return cell_polys
end

# Relabels the vertices of a polytope with `find` and cleans it up: repeated consecutive
# vertices are removed, self-touching cycles split, faces with < 3 vertices dropped, and
# pairs of opposite faces (flat parts) cancelled.
function clean_polytope(p::CellPolytope,find)
  fs, io = p
  canon(f) = (k = argmin(f); Tuple(circshift(f,1-k)))
  new_fs = Vector{Int32}[]
  for f in fs
    append!(new_fs,clean_cycle(Int32[find(v) for v in f]))
  end
  count = Dict{Any,Int}()
  for f in new_fs; c = canon(f); count[c] = get(count,c,0) + 1; end
  keep = Vector{Int32}[]
  for f in new_fs
    c, r = canon(f), canon(reverse(f))
    if get(count,r,0) > 0 && get(count,c,0) > 0
      count[r] -= 1; count[c] -= 1   # drop the pair (f, reverse(f))
      continue
    end
    get(count,c,0) > 0 && (push!(keep,f); count[c] -= 1)
  end
  return (keep,io)
end

# Removes repeated consecutive vertices and splits a cycle that touches itself
function clean_cycle(f::Vector{Int32})
  g = Int32[]
  for v in f
    (isempty(g) || g[end] != v) && push!(g,v)
  end
  while length(g) > 1 && g[end] == g[1]; pop!(g); end
  length(g) < 3 && return Vector{Int32}[]
  for i in eachindex(g), j in i+1:length(g)
    if g[i] == g[j]
      return vcat(clean_cycle(g[i:j-1]), clean_cycle(vcat(g[j:end],g[1:i-1])))
    end
  end
  return [g]
end
