#
# Diagnostics: is the background fine enough for the surface?
#
#   resolution_report(bgmodel, S)  — before cutting (no polytope is built)
#   topology_report(result)        — after cutting
#
# Both return the background cells to refine, per kind of issue, so that a user can tune the
# background (e.g. refine those cells) and re-run the core cutter.
#
# Exact criterion used by both. A cut cell K is a ball and S ∩ K a properly embedded surface.
# Every region of K \ S is a ball (no genus, no voids, no islands) iff every connected
# component of S ∩ K is a disk: a properly embedded disk splits a ball into two balls
# (Alexander's theorem), whereas an annulus (a tube), a component with genus or a closed
# component forces a region that is not a ball. A component of the surface pieces (K,t) is a
# disk iff its Euler characteristic V - E + F is 1 (χ = 2 - 2g - b); a closed one has b = 0.
#

"""
    polytope_euler(faces) -> (χ, ncomponents, genus)

Euler characteristic V - E + F of the closed boundary described by the face cycles, its
number of connected components and the total genus (χ = Σ_i (2 - 2g_i)).
"""
function polytope_euler(faces)
  V = Set{Int32}(); E = Set{Tuple{Int32,Int32}}()
  adj = Dict{Int32,Vector{Int32}}()
  for f in faces, i in eachindex(f)
    u, w = f[i], f[mod1(i+1,length(f))]
    push!(V,u); push!(E,minmax(u,w))
    push!(get!(adj,u,Int32[]),w); push!(get!(adj,w,Int32[]),u)
  end
  χ = length(V) - length(E) + length(faces)
  ncomp = length(connected_vertex_sets(adj,V))
  return χ, ncomp, ncomp - χ ÷ 2
end

function connected_vertex_sets(adj,V)
  seen = Set{Int32}(); comps = Vector{Int32}[]
  for v0 in V
    v0 ∈ seen && continue
    comp = Int32[]; stack = [v0]; push!(seen,v0)
    while !isempty(stack)
      v = pop!(stack); push!(comp,v)
      for w in adj[v]
        w ∉ seen && (push!(seen,w); push!(stack,w))
      end
    end
    push!(comps,comp)
  end
  return comps
end

struct DiagnosticsReport
  kind   :: Symbol                       # :resolution or :topology
  cells  :: Dict{Symbol,Vector{Int}}     # issue -> background cells (Gridap ids)
  notes  :: Dict{Symbol,String}          # issue -> explanation
end

"""
    marked_cells(report; issues=keys(report.cells)) -> Vector{Int}

Background cells flagged for the given issues (sorted, unique).
"""
marked_cells(r::DiagnosticsReport; issues=keys(r.cells)) =
  sort!(unique!(reduce(vcat,(r.cells[k] for k in issues); init=Int[])))

function print_diagnostics(io::IO,r::DiagnosticsReport)
  println(io,"$(r.kind) report: $(length(marked_cells(r))) background cells flagged")
  for k in sort!(collect(keys(r.cells)))
    println(io,"  $(rpad(k,20)) $(lpad(length(r.cells[k]),6)) cells   ($(r.notes[k]))")
  end
end
print_diagnostics(r::DiagnosticsReport) = print_diagnostics(stdout,r)

# Background cells adjacent to face (a,F)
function face_cells(bg::CartesianBG,a,F)
  [cell_id(bg,set_axis(F,a,F[a]-o)) for o in (0,1) if 0 <= F[a]-o < bg.n[a]]
end

"""
    resolution_report(bgmodel, S; max_normal_angle=π/2, topology=true) -> DiagnosticsReport

Assesses the background *before* the polytopes are built. Issues:

- `:face_holes`: the surface pokes through a face without touching its edges (closed loop of
  S ∩ F); the cutter handles it with auxiliary lines, but it means features smaller than h.
- `:enclosed_components`: a whole connected component of S lies inside one cell (island or
  void; with several candidates the plain cut cannot decide containment).
- `:normal_spread`: within the cell, some triangle normal deviates more than
  `max_normal_angle` from the mean normal (strong curvature / sharp features in one cell).
- `:surface_not_disk` (if `topology`, exact): a component of S ∩ K is not a disk, i.e. the
  cut of K will have polytopes of genus > 0, voids or islands (see the header).

The cheap indicators use only the first stages of the cut (vertex location, crossings,
loops); `:surface_not_disk` also computes the face subdivisions and surface pieces.
"""
function resolution_report(bgmodel::DiscreteModel{3,3},S::TriSurface;max_normal_angle=π/2,topology=true)
  bg = CartesianBG(bgmodel)
  cc = CutComplex(bg,S)
  cells = Dict{Symbol,Vector{Int}}(); notes = Dict{Symbol,String}()

  cells[:face_holes] = sort!(unique!(reduce(vcat,(face_cells(bg,a,F) for (a,F) in keys(cc.aux_lines)); init=Int[])))
  notes[:face_holes] = "surface pokes through a face without touching its edges"

  # Connected components of S without any edge crossing a background plane
  ncomp, tri_comp = surface_components(S)
  crossing = falses(ncomp)
  for (e,cr) in enumerate(cc.edge_cross)
    isempty(cr) || (crossing[tri_comp[S.edge_tris[e][1]]] = true)
  end
  enclosed = Int[]
  for t in 1:num_triangles(S)
    crossing[tri_comp[t]] && continue
    push!(enclosed,cell_id(bg,cc.vert_cell[S.tri[t][1]]))
  end
  cells[:enclosed_components] = sort!(unique!(enclosed))
  notes[:enclosed_components] = "a whole surface component inside one cell"

  # Triangles meeting each cell, and the spread of their normals
  cell_tris = Dict{Int,Set{Int32}}()
  for (v,I) in enumerate(cc.vert_cell), t in S.vert_tris[v]
    push!(get!(cell_tris,cell_id(bg,I),Set{Int32}()),t)
  end
  for (e,cr) in enumerate(cc.edge_cross), (_,a,F) in cr, c in face_cells(bg,a,F), t in S.edge_tris[e]
    push!(get!(cell_tris,c,Set{Int32}()),t)
  end
  spread = Int[]
  for (c,ts) in cell_tris
    N = [normalize(cross(tri_coords(S,t)[2]-tri_coords(S,t)[1],tri_coords(S,t)[3]-tri_coords(S,t)[1])) for t in ts]
    m = sum(N); norm(m) == 0 && (push!(spread,c); continue)
    m = normalize(m)
    maximum(n -> acos(clamp(dot(n,m),-1,1)), N) > max_normal_angle && push!(spread,c)
  end
  cells[:normal_spread] = sort!(spread)
  notes[:normal_spread] = "normals deviate > $(round(rad2deg(max_normal_angle),digits=1))° from the mean in one cell"

  if topology
    bad = Int[]
    for k in 0:bg.n[3]-1, j in 0:bg.n[2]-1, i in 0:bg.n[1]-1
      I = (i,j,k)
      is_cut_cell(cc,I) || continue
      pieces = [surface_piece(cc,I,t) for t in cell_triangles(cc,I)]
      all(==(1), surface_component_euler(pieces)) || push!(bad,cell_id(bg,I))
    end
    cells[:surface_not_disk] = bad
    notes[:surface_not_disk] = "exact: S ∩ K not a union of disks (genus, voids or islands)"
  end
  return DiagnosticsReport(:resolution,cells,notes)
end

# Connected components of the triangles of S (through shared edges)
function surface_components(S::TriSurface)
  comp = zeros(Int,num_triangles(S)); nc = 0
  for t0 in 1:num_triangles(S)
    comp[t0] == 0 || continue
    nc += 1; comp[t0] = nc; stack = [t0]
    while !isempty(stack)
      t = pop!(stack)
      for e in S.tri_edges[t], u in S.edge_tris[e]
        comp[u] == 0 && (comp[u] = nc; push!(stack,u))
      end
    end
  end
  return nc, comp
end

# Euler characteristic V - E + F of each connected component of a set of polygons
function surface_component_euler(pieces)
  isempty(pieces) && return Int[]
  comps = connected_faces(pieces)
  map(comps) do comp
    V = Set{Int32}(); E = Set{Tuple{Int32,Int32}}()
    for f in pieces[comp], i in eachindex(f)
      push!(V,f[i]); push!(E,minmax(f[i],f[mod1(i+1,length(f))]))
    end
    length(V) - length(E) + length(comp)
  end
end

"""
    topology_report(result::FaceCutResult) -> DiagnosticsReport

Assesses a cut *after* the fact. Issues (background cells):

- `:genus`: a polytope of genus > 0 (solid-torus-like cell);
- `:voids`: a polytope whose boundary has several components (a cell with a void);
- `:face_holes`: faces split by auxiliary lines (features smaller than h).
"""
function topology_report(res::FaceCutResult)
  topo = get_grid_topology(res.model)
  polys = get_polytopes(topo)
  genus = Int[]; voids = Int[]
  for c in findall(res.cell_is_cut)
    χ, nc, g = polytope_euler(get_faces(polys[c],2,0))
    g > 0 && push!(genus,res.cell_to_bgcell[c])
    nc > 1 && push!(voids,res.cell_to_bgcell[c])
  end
  bg = res.cc.bg
  holes = reduce(vcat,(face_cells(bg,a,F) for (a,F) in keys(res.cc.aux_lines)); init=Int[])
  cells = Dict(:genus => sort!(unique!(genus)), :voids => sort!(unique!(voids)),
               :face_holes => sort!(unique!(holes)))
  notes = Dict(:genus => "polytope of genus > 0", :voids => "polytope with a void",
               :face_holes => "face split by auxiliary lines")
  return DiagnosticsReport(:topology,cells,notes)
end
