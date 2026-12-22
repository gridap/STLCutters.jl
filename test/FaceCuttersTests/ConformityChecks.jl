#
# Conformity checks for 3D polytopal meshes.
#
# Standalone file: it only depends on Gridap, so that it can be included both by
# EmbeddedPolytopal and by prototypes (see reports/). Entry point:
#
#   report = check_polytopal_mesh(model; box, cell_to_parent, parent_volume, ...)
#   passed(report)  # true iff no errors
#   print_report(report)
#
# The checks are organised in three levels:
#
#  1. Local (per polytope): the rotation system is a valid closed oriented 2-manifold,
#     faces are simple cycles, Euler characteristic, positive volume, planar faces,
#     closed boundary (sum of area vectors = 0), simple (non self-intersecting) faces.
#  2. Global topology: every face has 1 or 2 cells, faces with 1 cell lie on the
#     domain boundary, matching faces are traversed in opposite directions by their
#     two cells, every edge is surrounded by a closed (interior) or open (boundary) fan,
#     Euler characteristic of the complex V - E + F - C = 1 (the mesh of a box).
#  3. Global geometry: volumes add up (globally and per parent background cell).
#
# Gridap identifies the faces of neighbouring polytopes by their vertex sets. A
# non-conforming pair of faces is therefore *not* detected by Gridap: it silently
# becomes two boundary faces. Check (2) "boundary faces lie on the box" is the master
# conformity test; the others help diagnose what went wrong.
#
# Errors make the check fail. Warnings flag degenerate (but conforming) entities, e.g.
# zero-volume cells or coincident vertices, which are FE-quality issues.
#

using Gridap
using Gridap.Geometry, Gridap.ReferenceFEs, Gridap.Arrays
using LinearAlgebra

struct MeshCheckReport
  errors   :: Dict{Symbol,Int}             # issue kind -> number of occurrences
  warnings :: Dict{Symbol,Int}
  messages :: Dict{Symbol,Vector{String}}  # issue kind -> first few messages
  stats    :: Dict{Symbol,Any}
end

MeshCheckReport() = MeshCheckReport(Dict{Symbol,Int}(),Dict{Symbol,Int}(),Dict{Symbol,Vector{String}}(),Dict{Symbol,Any}())

function _issue!(counts,r::MeshCheckReport,k::Symbol,msg::String;nmax=20)
  counts[k] = get(counts,k,0) + 1
  msgs = get!(r.messages,k,String[])
  length(msgs) < nmax && push!(msgs,msg)
  return r
end
error!(r::MeshCheckReport,k::Symbol,msg::String) = _issue!(r.errors,r,k,msg)
warning!(r::MeshCheckReport,k::Symbol,msg::String) = _issue!(r.warnings,r,k,msg)

passed(r::MeshCheckReport) = isempty(r.errors)

function print_report(io::IO,r::MeshCheckReport;nmax=5)
  println(io,"Mesh check: ", passed(r) ? "PASSED" : "FAILED")
  for k in sort(collect(keys(r.stats)))
    println(io,"  $k = $(r.stats[k])")
  end
  for (name,d) in (("ERROR",r.errors),("WARNING",r.warnings))
    for k in sort(collect(keys(d)))
      println(io,"  $name $k: $(d[k])")
      for msg in r.messages[k][1:min(nmax,end)]
        println(io,"      ",msg)
      end
    end
  end
end
print_report(r::MeshCheckReport;kwargs...) = print_report(stdout,r;kwargs...)

############################################################################################
# Geometric helpers

# Un-normalised Newell area vector of a (planar or not) polygon. Coordinates are taken
# relative to the first vertex: with absolute coordinates the sum of cross products cancels
# catastrophically for small faces far from the origin.
function area_vector(X::AbstractVector{<:Point{3}},f::AbstractVector{<:Integer})
  n = length(f)
  o = X[f[1]]
  a = zero(eltype(X))
  for i in 2:n-1
    a += cross(X[f[i]]-o,X[f[i+1]]-o)
  end
  return 0.5*a
end

# Volume enclosed by oriented faces, relative to a vertex of the polytope (same reason)
function signed_volume_from_faces(X,faces)
  o = X[first(first(faces))]
  vol = 0.0
  for f in faces
    x0 = X[f[1]] - o
    for i in 2:length(f)-1
      vol += dot(x0, cross(X[f[i]]-o,X[f[i+1]]-o))
    end
  end
  return vol/6
end

# Max distance of the vertices of face f to the plane through a well-shaped triple of its
# vertices (far pair + farthest from that line). Unlike a Newell/least-squares normal, this
# is well conditioned for needle-like faces: all vertices interpolate the triple.
function off_plane_distance(X,f)
  length(f) <= 3 && return 0.0
  i = f[argmax([norm(X[v]-X[f[1]]) for v in f])]
  j = f[argmax([norm(X[v]-X[i]) for v in f])]
  u = X[j] - X[i]
  k = f[argmax([norm(cross(u,X[v]-X[i])) for v in f])]
  n = cross(u,X[k]-X[i])
  nn = norm(n)
  nn == 0 && return 0.0
  n = n/nn
  return maximum(abs(dot(n,X[v]-X[i])) for v in f)
end

# 2D segment intersection (proper or touching) between [p1,p2] and [q1,q2]
function _segments_intersect(p1,p2,q1,q2,tol)
  o(a,b,c) = (b[1]-a[1])*(c[2]-a[2]) - (b[2]-a[2])*(c[1]-a[1])
  d1, d2 = o(q1,q2,p1), o(q1,q2,p2)
  d3, d4 = o(p1,p2,q1), o(p1,p2,q2)
  if ((d1 > tol && d2 < -tol) || (d1 < -tol && d2 > tol)) &&
     ((d3 > tol && d4 < -tol) || (d3 < -tol && d4 > tol))
    return true
  end
  return false
end

function is_simple_polygon(X::AbstractVector{<:Point{3}},f,tol)
  n = length(f)
  n <= 3 && return true
  a = area_vector(X,f)
  k = argmax(abs.(Tuple(a)))
  i1, i2 = mod1(k+1,3), mod1(k+2,3)
  P = [ (X[v][i1],X[v][i2]) for v in f ]
  for i in 1:n, j in i+2:n
    (i == 1 && j == n) && continue
    if _segments_intersect(P[i],P[mod1(i+1,n)],P[j],P[mod1(j+1,n)],tol)
      return false
    end
  end
  return true
end

############################################################################################
# Local checks

"""
    check_polytope!(report, p::Polyhedron, cell; htol, vtol)

Checks that the rotation system of `p` describes a closed, oriented, simply-connected
(genus 0) polyhedron with simple planar faces and positive volume.
"""
function check_polytope!(r::MeshCheckReport,p::Polyhedron,cell::Integer;htol=1e-10,vtol=1e-12,lscale=nothing)
  G = ReferenceFEs.get_graph(p)
  X = get_vertex_coordinates(p)
  nv = length(G)

  # Graph: symmetric, no self loops, no repeated neighbours
  isopen = false
  for v in 1:nv
    nbs = G[v]
    isempty(nbs) && (error!(r,:isolated_vertex,"cell $cell: vertex $v has no neighbours"); continue)
    length(nbs) < 2 && error!(r,:low_degree,"cell $cell: vertex $v has degree $(length(nbs))")
    length(nbs) == 2 && warning!(r,:degree2_vertex,"cell $cell: vertex $v has degree 2 (collinear vertex, or corner between coplanar faces)")
    allunique(nbs) || error!(r,:repeated_neighbour,"cell $cell: vertex $v has repeated neighbours $nbs")
    for w in nbs
      if w < 1 || w > nv
        error!(r,:open_graph,"cell $cell: vertex $v has neighbour $w"); isopen = true; continue
      end
      w == v && error!(r,:self_loop,"cell $cell: vertex $v")
      v ∈ G[w] || error!(r,:asymmetric_graph,"cell $cell: $v -> $w but not $w -> $v")
    end
  end
  isopen && return 2

  # Faces: every dart (v -> w) is used by exactly one face, faces are simple cycles
  faces = get_faces(p,2,0)
  ndarts = sum(length,G)
  darts = Dict{Tuple{Int32,Int32},Int}()
  for (k,f) in enumerate(faces)
    length(f) < 3 && error!(r,:small_face,"cell $cell: face $k = $f")
    allunique(f) || error!(r,:nonsimple_face_cycle,"cell $cell: face $k = $f")
    for i in eachindex(f)
      d = (Int32(f[i]),Int32(f[mod1(i+1,length(f))]))
      haskey(darts,d) && error!(r,:dart_reused,"cell $cell: dart $d in faces $(darts[d]) and $k")
      darts[d] = k
    end
  end
  length(darts) == ndarts || error!(r,:dart_unused,"cell $cell: $(ndarts - length(darts)) darts not in any face")

  # Euler characteristic of the boundary: χ = Σ_i (2 - 2 g_i) over its connected
  # components. Genus > 0 (solid-torus-like cells) and several components (cells with
  # voids) are valid but reported.
  ne = ndarts ÷ 2
  χ = nv - ne + length(faces)
  ncomp = _num_graph_components(G)
  genus = ncomp - χ ÷ 2
  if isodd(χ) || genus < 0
    error!(r,:polytope_euler,"cell $cell: V-E+F = $χ with $ncomp boundary components")
  else
    genus > 0 && warning!(r,:polytope_genus,"cell $cell: genus $genus")
    ncomp > 1 && warning!(r,:polytope_voids,"cell $cell: $(ncomp-1) void(s)")
  end

  # Geometry. Degeneracy (zero volume/area/length) is measured relative to the cell size
  # `h`; coordinate round-off (planarity, closure) relative to the global length `L`.
  h = maximum(norm(x - X[1]) for x in X)
  L = isnothing(lscale) ? h : lscale
  vol = signed_volume_from_faces(X,faces)
  if vol < -vtol*h^3
    error!(r,:negative_volume,"cell $cell: volume $vol")
  elseif vol <= vtol*h^3
    warning!(r,:zero_volume,"cell $cell: volume $vol")
  end

  closure = zero(eltype(X))
  for (k,f) in enumerate(faces)
    a = area_vector(X,f)
    closure += a
    na = norm(a)
    if na <= htol*h^2
      warning!(r,:zero_area_face,"cell $cell: face $k = $f has area $na")
      continue
    end
    dmax = off_plane_distance(X,f)
    dmax > htol*L && error!(r,:nonplanar_face,"cell $cell: face $k off-plane distance $dmax")
    is_simple_polygon(X,f,htol*h*L) || error!(r,:self_intersecting_face,"cell $cell: face $k = $f")
  end
  norm(closure) > htol*h*L && error!(r,:open_boundary,"cell $cell: |sum of area vectors| = $(norm(closure))")

  for v in 1:nv, w in G[v]
    (w > v && norm(X[v]-X[w]) <= htol*h) && warning!(r,:zero_length_edge,"cell $cell: edge ($v,$w)")
  end
  return χ
end

function _num_graph_components(G)
  seen = falses(length(G)); n = 0
  for v0 in eachindex(G)
    (seen[v0] || isempty(G[v0])) && continue
    n += 1; seen[v0] = true; stack = [v0]
    while !isempty(stack)
      v = pop!(stack)
      for w in G[v]
        (1 <= w <= length(G) && !seen[w]) && (seen[w] = true; push!(stack,w))
      end
    end
  end
  return n
end

############################################################################################
# Global checks

_on_box_boundary(x,box,tol) = any(a -> abs(x[a]-box[1][a]) <= tol || abs(x[a]-box[2][a]) <= tol, 1:3)
function _face_on_box_boundary(X,f,box,tol)
  for a in 1:3, side in 1:2
    all(v -> abs(X[v][a]-box[side][a]) <= tol, f) && return true
  end
  return false
end

# Is the sequence `g` equal to the reversed cycle `f` (up to cyclic shift)?
function _is_reversed_cycle(f,g)
  n = length(f)
  length(g) == n || return false
  k = findfirst(isequal(f[1]),g)
  isnothing(k) && return false
  return all(i -> f[i] == g[mod1(k-i+1,n)], 1:n)
end

"""
    check_polytopal_mesh(model; box=nothing, cell_to_parent=nothing, parent_volume=nothing,
                         htol=1e-10, check_cells=true) -> MeshCheckReport

Runs the full battery of conformity checks on a 3D `PolytopalDiscreteModel`.

- `box = (pmin,pmax)`: the domain bounding box. Faces with a single neighbour must lie on it.
  Defaults to the bounding box of the vertices.
- `cell_to_parent`, `parent_volume`: if given, the volumes of all the cells with the same
  parent must add up to `parent_volume[parent]`.
- `htol`: relative geometric tolerance (scaled with the box diameter).
"""
function check_polytopal_mesh(
  model::DiscreteModel{3};
  box = nothing,
  cell_to_parent = nothing,
  parent_volume = nothing,
  htol = 1e-10,
  check_cells = true,
)
  r = MeshCheckReport()
  topo = get_grid_topology(model)
  X = get_vertex_coordinates(topo)
  polys = get_polytopes(topo)
  c2v = get_faces(topo,3,0)
  ncells = num_faces(topo,3)

  if isnothing(box)
    box = (Point(ntuple(a->minimum(x->x[a],X),3)), Point(ntuple(a->maximum(x->x[a],X),3)))
  end
  diam = norm(box[2]-box[1])
  gtol = htol*diam

  # 1. Local checks
  vols = zeros(ncells)
  sum_χ = 0 # Σ χ(∂K)
  for c in 1:ncells
    p = polys[c]
    sum_χ += check_cells ? check_polytope!(r,p,c;htol,lscale=diam) : 2
    lX = get_vertex_coordinates(p)
    vols[c] = signed_volume_from_faces(lX,get_faces(p,2,0))
    # Polytope coordinates must coincide with the mesh vertex coordinates
    gX = X[c2v[c]]
    maximum(norm.(lX .- gX)) > gtol && error!(r,:vertex_mismatch,"cell $c: polytope vertices differ from mesh vertices")
    allunique(c2v[c]) || error!(r,:repeated_cell_vertex,"cell $c: repeated global vertices")
  end

  # 2. Global topology
  f2c = get_faces(topo,2,3)
  c2f = get_faces(topo,3,2)
  f2v = get_faces(topo,2,0)
  nfaces = length(f2c)
  isbface = falses(nfaces)
  for f in 1:nfaces
    nc = length(f2c[f])
    if nc > 2
      error!(r,:face_many_cells,"face $f ($(f2v[f])) shared by cells $(f2c[f])")
    elseif nc == 1
      isbface[f] = true
      if !_face_on_box_boundary(X,f2v[f],box,gtol)
        error!(r,:nonconforming_face,"face $f of cell $(f2c[f][1]) (vertices $(f2v[f])) is a boundary face inside the domain")
      end
    end
  end

  # Matching faces must be traversed in opposite directions
  face_cycles = [Vector{Int32}[] for _ in 1:nfaces]
  for c in 1:ncells
    lfaces = get_faces(polys[c],2,0)
    gv = c2v[c]
    for (lf,f) in enumerate(c2f[c])
      push!(face_cycles[f],gv[lfaces[lf]])
    end
  end
  for f in 1:nfaces
    cyc = face_cycles[f]
    if length(cyc) == 2 && !_is_reversed_cycle(cyc[1],cyc[2])
      error!(r,:face_orientation_mismatch,"face $f: cycles $(cyc[1]) and $(cyc[2])")
    end
  end

  # Edge fans
  e2f = get_faces(topo,1,2)
  e2c = get_faces(topo,1,3)
  isbedge = falses(length(e2f))
  for f in findall(isbface), e in get_faces(topo,2,1)[f]
    isbedge[e] = true
  end
  for e in eachindex(e2f)
    nf, nc = length(e2f[e]), length(e2c[e])
    expected = isbedge[e] ? nc + 1 : nc
    nf == expected || error!(r,:edge_fan,"edge $e ($(get_faces(topo,1,0)[e])): $nf faces, $nc cells, boundary=$(isbedge[e])")
  end

  # Euler characteristic of the complex. The box is contractible (χ = 1). Faces are discs
  # (+1 each); for a 3-manifold cell χ(K) = χ(∂K)/2, so the open cell contributes
  # χ(K) - χ(∂K) = -χ(∂K)/2 (-1 for a ball, 0 for a solid torus, -2 with one void).
  nv = num_faces(topo,0); ne = num_faces(topo,1)
  nv_used = length(unique(c2v.data))
  χ = nv_used - ne + nfaces - sum_χ ÷ 2
  χ == 1 || error!(r,:mesh_euler,"V-E+F-Σχ(∂K)/2 = $χ (expected 1)")

  # Unused / coincident vertices
  used = falses(nv); used[c2v.data] .= true
  any(!,used) && warning!(r,:unused_vertices,"$(count(!,used)) vertices are not used by any cell")
  ndup = _count_coincident_vertices(X,gtol)
  ndup > 0 && warning!(r,:coincident_vertices,"$ndup pairs of vertices closer than $gtol")

  # 3. Global geometry
  boxvol = prod(Tuple(box[2]-box[1]))
  total = sum(vols)
  abs(total - boxvol) > htol*boxvol*10 && error!(r,:total_volume,"sum of volumes $total != box volume $boxvol")
  if !isnothing(cell_to_parent)
    pvols = Dict{Int,Float64}()
    for c in 1:ncells
      pvols[cell_to_parent[c]] = get(pvols,cell_to_parent[c],0.0) + vols[c]
    end
    for (pc,v) in pvols
      if !isnothing(parent_volume)
        abs(v - parent_volume[pc]) > htol*10*diam^3 && error!(r,:parent_volume,"parent $pc: sum of volumes $v != $(parent_volume[pc])")
      end
    end
  end

  r.stats[:num_cells] = ncells
  r.stats[:num_faces] = nfaces
  r.stats[:num_edges] = ne
  r.stats[:num_vertices] = nv
  r.stats[:num_boundary_faces] = count(isbface)
  r.stats[:euler] = χ
  r.stats[:min_volume] = minimum(vols)
  r.stats[:total_volume] = total
  return r
end

# Counts pairs of vertices closer than tol (hashing on a grid of size tol)
function _count_coincident_vertices(X,tol)
  tol <= 0 && return 0
  cellsize = max(tol*1e3,eps())
  key(x) = ntuple(a -> floor(Int,x[a]/cellsize),3)
  buckets = Dict{NTuple{3,Int},Vector{Int}}()
  for (i,x) in enumerate(X)
    push!(get!(buckets,key(x),Int[]),i)
  end
  n = 0
  for (i,x) in enumerate(X)
    k = key(x)
    for d in Iterators.product(-1:1,-1:1,-1:1)
      b = get(buckets,k .+ d,nothing)
      isnothing(b) && continue
      for j in b
        (j > i && norm(X[j]-x) <= tol) && (n += 1)
      end
    end
  end
  return n
end

"""
    check_inout(model, cell_to_inout, surface_volume, surface_area; IN=1, OUT=2, htol)

Checks that the volume of the IN cells equals the volume enclosed by the surface and
that the area of the IN/OUT interface equals the surface area.
"""
function check_inout!(r::MeshCheckReport,model::DiscreteModel{3},cell_to_inout,
  surface_volume::Real,surface_area::Real;IN=1,OUT=2,htol=1e-10)
  topo = get_grid_topology(model)
  polys = get_polytopes(topo)
  X = get_vertex_coordinates(topo)
  vin = 0.0
  for c in findall(isequal(IN),cell_to_inout)
    p = polys[c]
    vin += signed_volume_from_faces(get_vertex_coordinates(p),get_faces(p,2,0))
  end
  f2c = get_faces(topo,2,3)
  f2v = get_faces(topo,2,0)
  area = 0.0
  for f in eachindex(f2c)
    length(f2c[f]) == 2 || continue
    io = cell_to_inout[f2c[f]]
    (IN ∈ io && OUT ∈ io) || continue
    area += norm(area_vector(X,f2v[f]))
  end
  scale = max(abs(surface_volume),1.0)
  abs(vin - surface_volume) > 1e3*htol*scale && error!(r,:inside_volume,"IN volume $vin != enclosed volume $surface_volume")
  abs(area - surface_area) > 1e3*htol*max(surface_area,1.0) && error!(r,:interface_area,"interface area $area != surface area $surface_area")
  r.stats[:inside_volume] = vin
  r.stats[:interface_area] = area
  return r
end

"""
    check_quadratures!(report, model; degree=1, htol=1e-10)

FE-readiness (not conformity): Gridap's polygon quadrature (`Quadrature(face,degree)`,
which convexifies the face) must reproduce the area of every face, and the signed cone
decomposition of `simplexify_interior` the volume of every cell. Failures are errors of
kind `:face_quadrature` / `:cell_quadrature`.
"""
function check_quadratures!(r::MeshCheckReport,model::DiscreteModel{3};degree=1,htol=1e-10)
  topo = get_grid_topology(model)
  X = get_vertex_coordinates(topo)
  f2v = get_faces(topo,2,0)
  fpolys = Geometry.get_reffaces(Polytope{2},topo)
  diam = norm(Point(ntuple(a -> maximum(x -> x[a], X) - minimum(x -> x[a], X), 3)))
  for (f,p) in enumerate(fpolys)
    A = norm(area_vector(X,f2v[f]))
    q = try
      sum(get_weights(Quadrature(p,degree)))
    catch e
      error!(r,:face_quadrature,"face $f: quadrature failed ($(typeof(e)))"); continue
    end
    abs(q - A) > htol*diam^2 && error!(r,:face_quadrature,"face $f ($(length(f2v[f])) vertices): quadrature area $q != area $A")
  end
  for (c,p) in enumerate(get_polytopes(topo))
    Xc = get_vertex_coordinates(p)
    T, _ = ReferenceFEs.simplexify(p)
    v = sum(dot(Xc[t[2]]-Xc[t[1]], cross(Xc[t[3]]-Xc[t[1]], Xc[t[4]]-Xc[t[1]]))/6 for t in T; init=0.0)
    V = signed_volume_from_faces(Xc,get_faces(p,2,0))
    abs(v - V) > htol*diam^3 && error!(r,:cell_quadrature,"cell $c: signed cone volume $v != volume $V")
  end
  return r
end
