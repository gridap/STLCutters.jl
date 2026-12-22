#
# Add-on: removal of genus > 0 cells (refine with auxiliary planes, then coarsen).
#
# Entry point: `face_cut_genus_free(bgmodel, S; ...)`. It only uses the public pieces of the
# core (`cut_cells`, `assemble_model`, `CartesianBG`, the vertex keys and
# `CutComplex.ambiguous_voids`); the core cutter `face_cut` is not aware of it.
#
# A cut cell K whose IN (or OUT) part is a solid torus has a tunnel through it. A plane that
# contains the tunnel axis splits the torus into genus-0 pieces. We
#
#   1. insert such planes {x_b = β} in the *background* (it stays Cartesian, non-uniform,
#      and all predicates stay exact: β becomes a background coordinate, perturbed by ε^b),
#   2. cut the refined background with the core cutter (conforming by construction),
#   3. coarsen back to the original background wherever the planes are not needed.
#
# Coarsening only uses three operations, each mapping a conforming complex to a conforming
# complex because it acts on *global* entities:
#
#   (i)   union of two face-adjacent cells of the same original cell and label (their common
#         faces cancel), except across the planes kept by that cell;
#   (ii)  union of two adjacent faces with the same support (background plane or triangle)
#         and the same pair of cells (their common edges cancel);
#   (iii) removal of a vertex of degree 2 in every cell containing it and collinear with its
#         two neighbours (it splits a straight edge).
#
# Planes per round: the auxiliary lines of the cell's faces extended to planes (they go
# through the loops where a tunnel enters the cell), and the bisection planes of the bounding
# box of the polytope that still has genus. Each cell keeps an inclusion-minimal set of them.
# Planes through ambiguous voids (see `cut_cells`) are inserted but never kept: coarsening
# merges across them along shared faces, so the void ends up in the right component.
#

const FaceSupport = Tuple{Int,Float64}   # (a, x): background plane {x_a = x}; (0, t): triangle t
const SupportedPolytope = Tuple{Vector{Vector{Int32}},Int8,Vector{FaceSupport}} # polytope + face supports
const GridPlane = Tuple{Int,Float64}     # {x_a = x}

"""
    face_cut_genus_free(bgmodel, S; merge_tol=0, collapse_tol=0, max_iters=16, patience=3,
                        fast_topology=true) -> FaceCutResult

Like `face_cut`, but without polytopes of genus > 0 (if achievable, see below), on the same
background. Refines the background with auxiliary planes through the tunnels, cuts it with
the core cutter, and coarsens back elsewhere. Rounds stop when no genus remains, no new plane
can be proposed, after `patience` rounds without improvement, or after `max_iters` rounds;
the best state is returned. Genus created by an exact tangency (a tunnel of size O(ε³))
cannot be removed by background planes.
"""
function face_cut_genus_free(bgmodel::DiscreteModel{3,3},S::TriSurface;
  merge_tol=0.0,collapse_tol=0.0,max_iters=16,patience=3,fast_topology=true,minimal=true)
  bg = CartesianBG(bgmodel)
  cc, cell_polys, cell_label, coords = cut_cells_genus_free(bg,S;merge_tol,collapse_tol,max_iters,patience,minimal)
  return assemble_model(bgmodel,cc,cell_polys,cell_label,coords;fast_topology)
end

# `polytope_euler` is defined in Diagnostics.jl
has_genus(p) = polytope_euler(p[1])[3] > 0

function cut_cells_genus_free(bg::CartesianBG,S::TriSurface;merge_tol=0.0,collapse_tol=0.0,
  max_iters=16,patience=3,minimal=true)
  count_genus(polys) = count(has_genus, (p for ps in polys if !isnothing(ps) for p in ps))
  # A state is admissible if no void containment is ambiguous (see `cut_cells`)
  cut(b) = cut_cells(b,S;merge_tol,collapse_tol,allow_ambiguous_voids=true)
  admissible(cc) = isempty(cc.ambiguous_voids)
  cc, cell_polys, cell_label = cut(bg)
  coords = cc.coords
  best = admissible(cc) ? (count_genus(cell_polys), (cc, cell_polys, cell_label, coords)) : nothing
  protect = Dict{Int,Set{GridPlane}}() # coarse cell -> planes kept inside it (genus)
  extra = Set{GridPlane}()             # planes through ambiguous voids (never kept)
  stalled = 0
  for it in 1:max_iters
    gcells = [cid for cid in eachindex(cell_polys) if !isnothing(cell_polys[cid]) && any(has_genus,cell_polys[cid])]
    (isempty(gcells) && admissible(cc)) && break
    added = false
    for cid in gcells
      taken = get!(protect,cid,Set{GridPlane}())
      for p in cell_polys[cid]
        has_genus(p) || continue
        new = choose_planes(bg,cc,cid,p,coords,taken)
        union!(taken,new); added |= !isempty(new)
      end
    end
    for (_,ts) in cc.ambiguous_voids
      for q in void_planes(S,ts,cc.bg)
        q ∈ extra || (push!(extra,q); added = true)
      end
    end
    added || break # no new candidate plane
    fbg = refine_background(bg,union(extra,values(protect)...))
    cc, fpolys, flabel = cut(fbg)
    cell_polys, cell_label, coords = coarsen_polytopes(bg,fbg,cc,fpolys,flabel,protect;minimal)
    # Keep the best admissible state; stop when the genus does not decrease.
    admissible(cc) || continue
    g = count_genus(cell_polys)
    if isnothing(best) || g < best[1]
      best = (g, (cc, cell_polys, cell_label, coords)); stalled = 0
    else
      stalled += 1
      stalled >= patience && break
    end
  end
  isnothing(best) && error("Could not resolve the containment of a void by refinement")
  return best[2]
end

function refine_background(bg::CartesianBG,planes)
  X = ntuple(3) do a
    sort!(unique!(vcat(bg.X[a],[x for (b,x) in planes if b == a])))
  end
  CartesianBG(map(x -> length(x)-1, X), X)
end

# Planes for a polytope `p` of genus > 0 in coarse cell `cid` (one round):
#  1. the first new auxiliary line of the (fine) faces of the cell, extended to a plane: it
#     goes through a loop where a tunnel enters the cell, hence along the tunnel;
#  2. the bisection planes of the bounding box of `p` along the three axes: the box of the
#     defect is split in eight, so a tunnel of positive thickness is eventually cut lengthwise.
function choose_planes(bg::CartesianBG,cc::CutComplex,cid,p,coords,taken)
  I = Tuple(CartesianIndices(bg.n)[cid]) .- 1
  lo = ntuple(a -> bg.X[a][I[a]+1], 3); hi = ntuple(a -> bg.X[a][I[a]+2], 3)
  inside(a,x) = lo[a] < x < hi[a]
  new = GridPlane[]
  for ((a,F),βs) in cc.aux_lines
    b = in_plane_axes(a)[1]
    x = vertex_coords(cc.bg,F)               # a point of the (fine) face
    all(k -> k == b || lo[k] <= x[k] <= hi[k], 1:3) || continue
    xs = [Float64(β.x) for β in βs]          # the planes {x_b = β₀} (candidates)
    k = findfirst(x -> inside(b,x) && (b,x) ∉ taken, xs)
    isnothing(k) || (push!(new,(b,xs[k])); break)
  end
  X = [coords[v] for f in p[1] for v in f]
  for a in 1:3
    β = (minimum(x -> x[a], X) + maximum(x -> x[a], X))/2
    (inside(a,β) && (a,β) ∉ taken) && push!(new,(a,β))
  end
  return new
end

# Bisection planes of the bounding box of a closed surface component (a void), strictly
# between the background planes of the (fine) background `fbg`.
function void_planes(S::TriSurface,ts,fbg::CartesianBG)
  X = [S.X[v] for t in ts for v in S.tri[t]]
  planes = GridPlane[]
  for a in 1:3
    β = (minimum(x -> x[a], X) + maximum(x -> x[a], X))/2
    β ∉ fbg.X[a] && push!(planes,(a,β))
  end
  return planes
end

############################################################################################
# What a vertex lies on, derived from its key (see the key table in FaceCutter.jl):
# background planes (a,i), 1D entities ((1,e,0) surface edge, (2,a,l) background line,
# (3,f,k) auxiliary line) and surface triangles.

struct CutVertexIncidences
  planes    :: Vector{Vector{Tuple{Int,Int}}}
  lines     :: Vector{Vector{NTuple{3,Int}}}
  triangles :: Vector{Vector{Int32}}
end

function decode_face_id(bg::CartesianBG,fid)
  a = mod1(fid,3); m = (fid - a) ÷ 3
  n1, n2 = bg.n[1]+1, bg.n[2]+1
  return a, (m % n1, (m ÷ n1) % n2, m ÷ (n1*n2))
end

function decode_line_id(bg::CartesianBG,a,l)
  b, c = in_plane_axes(a)
  r = l - 1
  return b => r % (bg.n[b]+1), c => r ÷ (bg.n[b]+1)
end

function CutVertexIncidences(cc::CutComplex)
  bg, S = cc.bg, cc.S
  nv = length(cc.coords); nbg = prod(bg.n .+ 1)
  planes = [Tuple{Int,Int}[] for _ in 1:nv]
  lines = [NTuple{3,Int}[] for _ in 1:nv]
  tris = [Int32[] for _ in 1:nv]
  n1, n2 = bg.n[1]+1, bg.n[2]+1
  for vid in 1:nbg
    i = vid - 1; J = (i % n1, (i ÷ n1) % n2, i ÷ (n1*n2))
    planes[vid] = [(a,J[a]) for a in 1:3]
    lines[vid] = [(2,a,line_id(bg,a,J)) for a in 1:3]
  end
  for (key,vid) in cc.key_to_vid
    kind = key[1]
    if kind == 1      # surface vertex v
      v = key[2]
      tris[vid] = copy(S.vert_tris[v])
      lines[vid] = unique([(1,Int(e),0) for t in S.vert_tris[v] for e in S.tri_edges[t] if v ∈ S.edges[e]])
    elseif kind == 2  # surface edge e ∩ plane (a,i)
      e, a, i = key[2], key[3], key[4]
      planes[vid] = [(a,i)]; lines[vid] = [(1,e,0)]; tris[vid] = collect(S.edge_tris[e])
    elseif kind == 3  # background line (a,l) ∩ triangle t
      t, a, l = key[2], key[3], key[4]
      (b,ib), (c,ic) = decode_line_id(bg,a,l)
      planes[vid] = [(b,ib),(c,ic)]; lines[vid] = [(2,a,l)]; tris[vid] = [t]
    elseif kind == 4  # endpoint s of auxiliary line k of face f (on the edge along b)
      fid, k, s = key[2], key[3], key[4]
      a, F = decode_face_id(bg,fid); b, c = in_plane_axes(a)
      E = set_axis(F,c,F[c]+s)
      planes[vid] = [(a,F[a]),(c,E[c])]; lines[vid] = [(2,b,line_id(bg,b,E)),(3,fid,k)]
    elseif kind == 5  # auxiliary line k of face f ∩ triangle t
      t, fid, k = key[2], key[3], key[4]
      a, F = decode_face_id(bg,fid)
      planes[vid] = [(a,F[a])]; lines[vid] = [(3,fid,k)]; tris[vid] = [t]
    end
  end
  return CutVertexIncidences(planes,lines,tris)
end

# Support of a face: the background plane of all its vertices, else their common triangle;
# otherwise (possible after a vertex collapse) "unknown" (-1,0): the face is never merged.
function face_support(vi::CutVertexIncidences,bg::CartesianBG,f)
  P = reduce(intersect,(vi.planes[v] for v in f))
  isempty(P) || return (first(P)[1], bg.X[first(P)[1]][first(P)[2]+1])
  T = reduce(intersect,(vi.triangles[v] for v in f))
  isempty(T) || return (0, Float64(minimum(T)))
  return (-1, 0.0)
end

function with_supports(vi,bg,p)
  fs, io = p
  sp = FaceSupport[face_support(vi,bg,f) for f in fs]
  return (fs,io,sp)
end

############################################################################################
# Coarsening

"""
    coarsen_polytopes(bg, fbg, cc, fpolys, flabel, protect; minimal=true) -> (cell_polys, cell_label, coords)

Coarsens the cut of the refined background `fbg` back to `bg` with the operations (i)-(iii)
(see the header), keeping (an inclusion-minimal subset of) the planes `protect[cid]` inside
the coarse cells `cid`. Returns core polytopes `(faces, label)` with the vertices of `bg`
first (Gridap numbering).
"""
function coarsen_polytopes(bg::CartesianBG,fbg::CartesianBG,cc::CutComplex,fpolys,flabel,protect;minimal=true)
  vi = CutVertexIncidences(cc)
  # Fine cell -> coarse cell
  slab(a,s) = searchsortedlast(bg.X[a],fbg.X[a][s+1]) - 1
  ncoarse = prod(bg.n)
  groups = [SupportedPolytope[] for _ in 1:ncoarse]
  for k in 0:fbg.n[3]-1, j in 0:fbg.n[2]-1, i in 0:fbg.n[1]-1
    J = (i,j,k); fid = cell_id(fbg,J)
    cid = cell_id(bg,(slab(1,i),slab(2,j),slab(3,k)))
    if isnothing(fpolys[fid])
      push!(groups[cid],hex_polytope(fbg,J,flabel[fid]))
    else
      append!(groups[cid],[with_supports(vi,fbg,p) for p in fpolys[fid]])
    end
  end

  # (i) Union of face-adjacent polytopes of the same coarse cell and label, except across
  #     the protected planes of that cell.
  polys = SupportedPolytope[]; owner = Int[]
  for cid in 1:ncoarse
    ps = groups[cid]
    keep = get(protect,cid,Set{GridPlane}())
    minimal && (keep = minimal_protection(ps,keep))
    for comp in face_adjacent_classes(ps,keep)
      push!(polys,union_polytopes(ps[comp])); push!(owner,cid)
    end
  end

  # (ii) Union of adjacent faces with the same support and the same pair of cells
  merge_coplanar_faces!(polys)

  # (iii) Removal of collinear degree-2 vertices (never the coarse background vertices)
  corner = falses(length(cc.coords))
  for J in Iterators.product((0:n for n in bg.n)...)
    corner[vertex_id(fbg,fine_index(bg,fbg,J))] = true
  end
  remove_collinear_vertices!(polys,vi,corner)

  # Back to the coarse cells; a single polytope with exactly the 8 corners is an uncut hex
  cell_polys = Vector{Union{Nothing,Vector{CellPolytope}}}([CellPolytope[] for _ in 1:ncoarse])
  cell_label = zeros(Int8,ncoarse)
  for (p,cid) in zip(polys,owner)
    push!(cell_polys[cid],(p[1],p[2]))
  end
  for k in 0:bg.n[3]-1, j in 0:bg.n[2]-1, i in 0:bg.n[1]-1
    I = (i,j,k); cid = cell_id(bg,I)
    ps = cell_polys[cid]
    corners = Set(vertex_id(fbg,fine_index(bg,fbg,J)) for J in Iterators.product((I[a]:I[a]+1 for a in 1:3)...))
    if length(ps) == 1 && length(ps[1][1]) == 6 && Set(v for f in ps[1][1] for v in f) == corners
      cell_label[cid] = ps[1][2]; cell_polys[cid] = nothing
    end
  end

  # Renumber: coarse background vertices first (Gridap numbering of `bg`)
  nbg = prod(bg.n .+ 1)
  old2new = zeros(Int32,length(cc.coords))
  for J in Iterators.product((0:n for n in bg.n)...)
    old2new[vertex_id(fbg,fine_index(bg,fbg,J))] = vertex_id(bg,J)
  end
  coords = Vector{Point{3,Float64}}(undef,nbg)
  for J in Iterators.product((0:n for n in bg.n)...)
    coords[vertex_id(bg,J)] = vertex_coords(bg,J)
  end
  for ps in cell_polys, (fs,_) in something(ps,CellPolytope[]), f in fs, v in f
    if iszero(old2new[v])
      push!(coords,cc.coords[v]); old2new[v] = length(coords)
    end
  end
  for ps in cell_polys
    isnothing(ps) && continue
    for k in eachindex(ps)
      fs, io = ps[k]
      ps[k] = ([old2new[f] for f in fs], io)  # new vectors (some faces are cached regions)
    end
  end
  return cell_polys, cell_label, coords
end

"""
    minimal_protection(ps, planes) -> Set{GridPlane}

An inclusion-minimal subset of `planes` such that the unions (i) of the polytopes `ps` of a
coarse cell have genus 0 (if `planes` achieves it). Greedy: a plane is dropped if the cell
stays genus-free without it. Only (i) matters: the face unions (ii) and vertex removals
(iii) preserve the Euler characteristic.
"""
function minimal_protection(ps,planes)
  isempty(planes) && return planes
  function genus_free(keep)
    all(face_adjacent_classes(ps,keep)) do c
      u = try_union_polytopes(ps[c])
      !isnothing(u) && !has_genus(u)
    end
  end
  keep = Set(planes)
  genus_free(keep) || return keep
  for p in sort!(collect(planes))
    trial = setdiff(keep,(p,))
    genus_free(trial) && (keep = trial)
  end
  return keep
end

# Fine index of a coarse background vertex
fine_index(bg,fbg,J) = ntuple(a -> searchsortedfirst(fbg.X[a],bg.X[a][J[a]+1]) - 1, 3)

# A hexahedral cell with its face supports (faces outward, CCW seen from outside)
function hex_polytope(bg::CartesianBG,I,label)
  faces = Vector{Int32}[]; supp = FaceSupport[]
  for (a,F,side) in cell_faces(I)
    f = Int32[vertex_id(bg,J) for J in face_corners(a,F)]
    push!(faces, side < 0 ? f : reverse(f)); push!(supp,(a,bg.X[a][F[a]+1]))
  end
  return (faces,label,supp)
end

_canon(f) = (k = argmin(f); Tuple(circshift(f,1-k)))

# Classes of polytopes connected through shared faces (same label), not across `keep` planes
function face_adjacent_classes(ps,keep)
  n = length(ps)
  face_owner = Dict{Any,Int}()
  for (i,p) in enumerate(ps), f in p[1]
    face_owner[_canon(f)] = i
  end
  parent = collect(1:n)
  find(i) = parent[i] == i ? i : (parent[i] = find(parent[i]))
  for (i,p) in enumerate(ps), (f,s) in zip(p[1],p[3])
    j = get(face_owner,_canon(reverse(f)),0)
    (j == 0 || ps[j][2] != p[2] || s ∈ keep) && continue
    parent[find(i)] = find(j)
  end
  roots = unique(find(i) for i in 1:n)
  return [findall(i -> find(i) == r, 1:n) for r in roots]
end

# (i) Union of face-adjacent polytopes: the common faces cancel
function union_polytopes(ps)
  u = try_union_polytopes(ps)
  isnothing(u) && error("Coarsening produced a non-manifold polytope")
  return u
end

# Union, or `nothing` if it is not a closed 2-manifold
function try_union_polytopes(ps)
  length(ps) == 1 && return ps[1]
  keys = Dict{Any,Int}()
  for p in ps, f in p[1]
    keys[_canon(f)] = get(keys,_canon(f),0) + 1
  end
  faces = Vector{Int32}[]; supp = FaceSupport[]
  for p in ps, (f,s) in zip(p[1],p[3])
    haskey(keys,_canon(reverse(f))) && continue
    push!(faces,f); push!(supp,s)
  end
  is_closed_manifold(faces) || return nothing
  return (faces,ps[1][2],supp)
end

# (ii) Union of two faces sharing at least one edge: the union of their darts minus the
# pairs (u,w),(w,u); accepted only if the result is a single simple cycle.
function merge_two_faces(f,g)
  darts = Set{Tuple{Int32,Int32}}()
  for c in (f,g), i in eachindex(c)
    push!(darts,(c[i],c[mod1(i+1,length(c))]))
  end
  shared = [(u,w) for (u,w) in darts if (w,u) ∈ darts]
  isempty(shared) && return nothing
  for d in shared; delete!(darts,d); end
  next = Dict{Int32,Int32}()
  for (u,w) in darts
    haskey(next,u) && return nothing # pinched
    next[u] = w
  end
  isempty(next) && return nothing
  v0 = first(keys(next)); in_plane_axes = Int32[v0]; v = next[v0]
  while v != v0
    push!(in_plane_axes,v); v = next[v]
    length(in_plane_axes) > length(next) && return nothing
  end
  length(in_plane_axes) == length(next) || return nothing # several cycles (a hole)
  return in_plane_axes
end

function merge_coplanar_faces!(polys)
  # Owner of every face (faces are referred to by their canonical cycle)
  where = Dict{Any,Int}()
  for (i,p) in enumerate(polys), f in p[1]
    where[_canon(f)] = i
  end
  # Groups (cell, neighbour, support) are disjoint, so replacing the faces of one group does
  # not affect the others.
  groups = Dict{Tuple{Int,Int,FaceSupport},Vector{Vector{Int32}}}()
  for (i,p) in enumerate(polys), (f,s) in zip(p[1],p[3])
    s[1] < 0 && continue                     # unknown support: never merged
    j = get(where,_canon(reverse(f)),0)
    (j == 0 || i < j) || continue            # each shared face handled from its first cell
    push!(get!(groups,(i,j,s),Vector{Int32}[]),f)
  end
  for ((i,j,s),ks) in groups
    length(ks) < 2 && continue
    fs = copy(ks)
    merged = true
    while merged
      merged = false
      for a in eachindex(fs), b in a+1:length(fs)
        m = merge_two_faces(fs[a],fs[b])
        isnothing(m) && continue
        fs[a] = m; deleteat!(fs,b); merged = true; break
      end
    end
    length(fs) == length(ks) && continue
    # Replace in cell i, and the reversed faces in its neighbour j
    old = Set(_canon(f) for f in ks)
    replace_faces!(polys,i,old,fs,s)
    if j != 0
      replace_faces!(polys,j,Set(_canon(reverse(collect(c))) for c in old),map(reverse,fs),s)
    end
  end
  return polys
end

function replace_faces!(polys,i,old,new,s)
  fs, io, sp = polys[i]
  keep = [k for k in eachindex(fs) if _canon(fs[k]) ∉ old]
  polys[i] = (vcat(fs[keep],new), io, vcat(sp[keep],fill(s,length(new))))
end

# (iii) A vertex of degree 2 in every polytope containing it, collinear with its two
# neighbours, splits a straight edge; remove it from all face cycles. Collinearity is decided
# symbolically: the three vertices lie on a common 1D entity (surface edge, background line
# or auxiliary line). A degree-2 vertex with non-collinear neighbours is a corner between two
# coplanar faces (e.g. along the trace of a plane kept by a neighbouring cell) and is kept.
function remove_collinear_vertices!(polys,vi::CutVertexIncidences,protected)
  nbrs = Dict{Int32,Set{Int32}}()   # neighbours over all polytopes (union)
  deg2 = Dict{Int32,Bool}()
  for (fs,_,_) in polys, f in fs, v in f
    length(f) <= 3 && (deg2[v] = false) # never turn a face into a 2-gon
  end
  for (fs,_,_) in polys
    local_nbrs = Dict{Int32,Set{Int32}}()
    for f in fs, i in eachindex(f)
      v = f[i]
      s = get!(local_nbrs,v,Set{Int32}())
      push!(s,f[mod1(i-1,length(f))]); push!(s,f[mod1(i+1,length(f))])
    end
    for (v,s) in local_nbrs
      deg2[v] = get(deg2,v,true) && length(s) == 2
      union!(get!(nbrs,v,Set{Int32}()),s)
    end
  end
  removable = Set{Int32}()
  for (v,ok) in deg2
    (ok && !protected[v] && length(nbrs[v]) == 2) || continue
    a, b = collect(nbrs[v])
    isempty(intersect(vi.lines[v],vi.lines[a],vi.lines[b])) || push!(removable,v)
  end
  isempty(removable) && return polys
  for i in eachindex(polys)
    fs, io, sp = polys[i]
    polys[i] = ([filter(v -> v ∉ removable, f) for f in fs], io, sp)
  end
  return polys
end
