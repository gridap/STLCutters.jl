# Stages F and G of the face cut: the pieces of the surface in each cell (`surface_piece`)
# and the polytopes of a cut cell, assembled from its subdivided faces and those pieces
# (`cell_polytopes`); the agglomeration of the small ones.

# Stage F: surface pieces (K,t)

# Surface triangles intersecting cell I
function cell_triangles(cc::CutComplex,I)
  S = cc.S
  ts = Set{Int32}()
  for v in get(cc.cell_verts,I,Int32[])
    union!(ts,S.vert_tris[v])
  end
  for (a,F,side) in cell_faces(I)
    union!(ts,keys(face_subdivision(cc,a,F).segments))
  end
  return sort!(collect(ts))
end

function surface_piece(cc::CutComplex,I,t)
  S = cc.S
  next = Dict{Int32,Int32}()
  function add!(u,w)
    haskey(next,u) && error("Cell $I, triangle $t: vertex $u has two successors")
    next[u] = w
  end
  faces = cell_faces(I)
  # (F,t) segment pieces, oriented with t:
  # IN-on-the-left w.r.t. +e_a  <=>  oriented with t for the cell on the + side of F
  for (a,F,side) in faces
    for (u,w) in get(face_subdivision(cc,a,F).segments,Int32(t),())
      side > 0 ? add!(u,w) : add!(w,u)
    end
  end
  # (K,e) pieces, oriented with t
  for e in S.tri_edges[t]
    p, q = directed_edge(S,t,e)
    vin = vout = Int32(0)
    cc.vert_cell[p] == I && (vin = cc.key_to_vid[CutVertexKey((1,p,0,0))])
    cc.vert_cell[q] == I && (vout = cc.key_to_vid[CutVertexKey((1,q,0,0))])
    σ = S.X[q] - S.X[p]
    for (vid,a,F) in cc.edge_cross[e]
      k = findfirst(f -> f[1] == a && f[2] == F, faces)
      isnothing(k) && continue
      if (faces[k][3] > 0) == (σ[a] > 0) # entering the cell
        iszero(vin) || error("Cell $I: edge $e enters twice"); vin = vid
      else
        iszero(vout) || error("Cell $I: edge $e exits twice"); vout = vid
      end
    end
    iszero(vin) && iszero(vout) && continue
    (iszero(vin) || iszero(vout)) && error("Cell $I, edge $e: unpaired endpoint")
    add!(vin,vout)
  end
  # Chain into a cycle
  start = first(keys(next))
  cycle = Int32[start]
  v = next[start]
  while v != start
    push!(cycle,v)
    v = next[v]
    length(cycle) > length(next) && error("Cell $I, triangle $t: not a single cycle")
  end
  length(cycle) == length(next) || error("Cell $I, triangle $t: more than one cycle")
  return cycle
end

############################################################################################
# Stage G: polytopes of a cut cell

# A cell is polytopal if the surface touches it or one of its edges carries points
function is_cut_cell(cc::CutComplex,I)
  haskey(cc.cell_verts,I) && return true
  for (a,F,side) in cell_faces(I)
    haskey(cc.face_points,(a,F)) && return true
    for (eb,E,dir) in face_edges(a,F)
      haskey(cc.edge_points,(eb,E)) && return true
    end
  end
  return false
end

function cell_polytopes(cc::CutComplex,I)
  pieces = Vector{Int32}[]; labels = Int8[]
  for (a,F,side) in cell_faces(I)
    fs = face_subdivision(cc,a,F)
    for (r,l) in zip(fs.regions,fs.labels)
      push!(pieces, side < 0 ? r : reverse(r)) # outward w.r.t. the cell
      push!(labels,l)
    end
  end
  tris = cell_triangles(cc,I)
  surf = [surface_piece(cc,I,t) for t in tris]
  polys = CellPolytope[]
  for io in (IN,OUT)
    ids = findall(isequal(io),labels)
    nb = length(ids)
    fs = vcat(pieces[ids], io == IN ? surf : map(reverse,surf))
    comps = connected_faces(fs)
    # A component made only of surface pieces is a closed component of S inside the
    # cell. With the orientation used for `io` it either encloses an `io` region
    # (island polytope) or it is the inner boundary (void) of an `io` polytope.
    isvoid = map(comps) do comp
      all(>(nb),comp) || return false
      vol = surface_component_orientation(cc.S,tris[comp .- nb])
      return (io == IN ? vol : -vol) < 0
    end
    outer = findall(k -> !isvoid[k], eachindex(comps))
    for k in findall(isvoid)
      # With several candidates the void is recorded (and provisionally attached to the
      # first one): `cut_cells` rejects it unless the caller resolves it by refinement.
      length(outer) == 1 || push!(cc.ambiguous_voids,(I,tris[comps[k] .- nb]))
      append!(comps[outer[1]],comps[k])
    end
    for k in outer
      push!(polys,(fs[comps[k]],io))
    end
  end
  return polys
end

"""
    agglomerate_small!(polys, coords, cellvol; tol)

Merges every polytope of a cut cell whose volume is below `tol*cellvol` into a
neighbour of the same cell with which it shares a face (the one with the largest volume).
The union of two face-adjacent polytopes is obtained by removing their common faces,
so this never breaks conformity, whatever the tolerance: degenerate entities created by
exact degeneracies (zero-volume slivers) disappear. The label of the larger polytope is kept.
"""
function agglomerate_small!(polys,coords,cellvol;tol)
  tol > 0 || return polys
  vol(fs) = sum(dot(coords[f[1]],cross(coords[f[i]],coords[f[i+1]])) for f in fs for i in 2:length(f)-1)/6
  canon(f) = (k = argmin(f); Tuple(circshift(f,1-k)))
  skip = Set{Int}() # small polytopes that cannot be merged
  while length(polys) > 1
    vols = [vol(p[1]) for p in polys]
    k = findfirst(i -> vols[i] < tol*cellvol && i ∉ skip, eachindex(polys))
    isnothing(k) && break
    rk = Set(canon(reverse(f)) for f in polys[k][1]) # k's faces, as seen from a neighbour
    nbrs = [j for j in eachindex(polys) if j != k && any(f -> canon(f) ∈ rk, polys[j][1])]
    merged = nothing
    for j in nbrs[sortperm(vols[nbrs];rev=true)]
      fj = Set(canon(f) for f in polys[j][1])
      kj = [i for (i,f) in enumerate(polys[j][1]) if canon(f) ∉ rk]
      kk = [i for (i,f) in enumerate(polys[k][1]) if canon(reverse(f)) ∉ fj]
      m = vcat(polys[j][1][kj], polys[k][1][kk])
      if is_closed_manifold(m)
        merged = (j, m); break
      end
    end
    if isnothing(merged)
      push!(skip,k); continue
    end
    j, m = merged
    polys[j] = (m, polys[j][2])
    deleteat!(polys,k)
    skip = Set(i > k ? i-1 : i for i in skip)
  end
  return polys
end

# Every oriented edge appears once and the faces around each vertex form a single cycle
function is_closed_manifold(faces)
  next = Dict{Tuple{Int32,Int32},Int32}() # (v, vprev) -> vnext around v
  for f in faces, i in eachindex(f)
    v, vp, vn = f[i], f[mod1(i-1,length(f))], f[mod1(i+1,length(f))]
    haskey(next,(v,vp)) && return false
    next[(v,vp)] = vn
  end
  deg = Dict{Int32,Int}()
  for (v,_) in keys(next); deg[v] = get(deg,v,0) + 1; end
  for (v,u) in keys(next) # key (v,u) encodes the dart u -> v; its opposite is (u,v)
    haskey(next,(u,v)) || return false
  end
  # single cycle around each vertex
  for v in keys(deg)
    u0 = first(u for (x,u) in keys(next) if x == v)
    u = next[(v,u0)]; n = 1
    while u != u0
      u = next[(v,u)]; n += 1
      n > deg[v] && return false
    end
    n == deg[v] || return false
  end
  return true
end

# Sign of the volume enclosed by a closed component of S (whole triangles), oriented as S:
# +1 if S points away from the bounded region (divergence theorem: 6 vol = Σ_t p1⋅(p2×p3)).
# Exact (rational) sum: the sign decides island vs void.
function surface_component_orientation(S::TriSurface,ts)
  v = sum(ts; init=zero(RBig)) do t
    P1, P2, P3 = map(_ex3,tri_coords(S,t))
    sum(P1 .* _normal((0,0,0),P2,P3))
  end
  return _sgn(v)
end

# Connected components of a set of faces (cycles) sharing edges
function connected_faces(faces)
  edge_faces = Dict{Tuple{Int32,Int32},Vector{Int}}()
  for (k,f) in enumerate(faces), i in eachindex(f)
    push!(get!(edge_faces,minmax(f[i],f[mod1(i+1,length(f))]),Int[]),k)
  end
  comp = zeros(Int,length(faces)); ncomp = 0
  for k0 in eachindex(faces)
    comp[k0] == 0 || continue
    ncomp += 1; comp[k0] = ncomp; stack = [k0]
    while !isempty(stack)
      k = pop!(stack); f = faces[k]
      for i in eachindex(f), j in edge_faces[minmax(f[i],f[mod1(i+1,length(f))])]
        comp[j] == 0 && (comp[j] = ncomp; push!(stack,j))
      end
    end
  end
  return [findall(isequal(c),comp) for c in 1:ncomp]
end
