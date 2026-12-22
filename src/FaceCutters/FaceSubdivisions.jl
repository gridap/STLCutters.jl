# Stage E of the face cut: the subdivision of a background face into the regions the
# surface cuts it in (`face_subdivision`), each with its IN / OUT label, computed once per
# face and shared by the two cells around it.

function face_subdivision(cc::CutComplex,a,F)
  get!(cc.face_subdivisions,(a,F)) do
    _face_subdivision(cc,a,F)
  end
end

# Labels of the sub-edges of a line starting with label l0 (opposite at triangle crossings)
function sublabels(pts::Vector{LinePoint},l0::Int8)
  labs = [l0]
  for p in pts
    push!(labs, p.tri != 0 ? opposite(labs[end]) : labs[end])
  end
  return labs
end

function _face_subdivision(cc::CutComplex,a,F)
  bg, S = cc.bg, cc.S
  b, c = in_plane_axes(a)
  βs = get(cc.aux_lines,(a,F),PerturbedCoordinate[])
  nstrips = length(βs) + 1
  fid = face_id(bg,a,F)
  corners = face_corners(a,F)
  cvid = [vertex_id(bg,I) for I in corners]
  xa = bg.X[a][F[a]+1]
  Pxa = PerturbedCoordinate(xa,a)

  # Points on the 4 edges (sorted increasingly along each edge)
  bottom = get(cc.edge_points,(b,F),LinePoint[])
  right  = get(cc.edge_points,(c,set_axis(F,b,F[b]+1)),LinePoint[])
  top    = get(cc.edge_points,(b,set_axis(F,c,F[c]+1)),LinePoint[])
  left   = get(cc.edge_points,(c,F),LinePoint[])
  lab_bottom = sublabels(bottom,vertex_label(cc,corners[1]))
  lab_right  = sublabels(right, vertex_label(cc,corners[2]))
  lab_top    = sublabels(top,   vertex_label(cc,corners[4]))
  lab_left   = sublabels(left,  vertex_label(cc,corners[1]))
  @assert lab_bottom[end] == vertex_label(cc,corners[2])
  @assert lab_top[end] == vertex_label(cc,corners[3])

  # Auxiliary lines: points sorted along c, from the bottom endpoint to the top endpoint
  tris = face_triangles(cc,a,F)
  aux = Vector{LinePoint}[]       # interior points of each auxiliary line
  aux_lab = Vector{Int8}[]
  aux_ends = Tuple{Int32,Int32}[]
  for (k,β) in enumerate(βs)
    L = ntuple(i -> i == a ? Pxa : (i == b ? β : PerturbedCoordinate(0,c)), 3) # the line {x_a = xa, x_b = β}
    l = Point(ntuple(i -> i == a ? xa : (i == b ? Float64(β.x) : 0.0), 3)) # for constructions
    clo, chi = bg.X[c][F[c]+1], bg.X[c][F[c]+2]
    pts = LinePoint[]
    for t in tris
      P = tri_coords(S,t)
      line_pierces(P,c,L) || continue
      (crossing_above(P,c,L,PerturbedCoordinate(clo,c)) && !crossing_above(P,c,L,PerturbedCoordinate(chi,c))) || continue
      y = line_crossing_point(P...,c,l)
      x = Point(ntuple(i -> i == a ? xa : (i == b ? Float64(β.x) : clamp(y[c],clo,chi)), 3))
      vid = new_vertex!(cc,CutVertexKey((5,t,fid,k)),x)
      push!(pts,LinePoint(vid,t,nothing))
    end
    sort!(pts; lt = (x,y) -> line_point_lt(S,c,L,x,y))
    vb = cc.key_to_vid[CutVertexKey((4,fid,k,0))]; vt = cc.key_to_vid[CutVertexKey((4,fid,k,1))]
    kb = findfirst(p -> p.vid == vb, bottom)
    push!(aux,pts); push!(aux_ends,(vb,vt))
    push!(aux_lab,sublabels(pts,lab_bottom[kb+1]))
    @assert aux_lab[end][end] == lab_top[findfirst(p -> p.vid == vt, top)+1]
  end

  # Interior points, assigned to strips (exact: side w.r.t. each auxiliary line)
  strip_pts = [Tuple{Int32,Int32}[] for _ in 1:nstrips]
  for (vid,e) in get(cc.face_points,(a,F),Tuple{Int32,Int32}[])
    p, q = S.X[S.edges[e][1]], S.X[S.edges[e][2]]
    s = 1 + count(β -> crossing_side(p,q,a,Pxa,b,β) > 0, βs)
    push!(strip_pts[s],(vid,e))
  end

  # Split a bottom/top edge into strips at the endpoints of the auxiliary lines
  function split_edge(pts,labs,ends)
    parts = Vector{Tuple{Vector{LinePoint},Vector{Int8}}}()
    k0 = 1
    for v in ends
      k = findfirst(p -> p.vid == v, pts)
      push!(parts,(pts[k0:k-1],labs[k0:k]))
      k0 = k+1
    end
    push!(parts,(pts[k0:end],labs[k0:end]))
    return parts
  end
  bottom_parts = split_edge(bottom,lab_bottom,first.(aux_ends))
  top_parts = split_edge(top,lab_top,last.(aux_ends))

  regions = Vector{Int32}[]; rlabels = Int8[]
  segments = Dict{Int32,Vector{Tuple{Int32,Int32}}}()
  for s in 1:nstrips
    # Boundary of strip s, CCW: bottom part, right side, top part (reversed), left side (reversed)
    bl = s == 1 ? cvid[1] : aux_ends[s-1][1]
    br = s == nstrips ? cvid[2] : aux_ends[s][1]
    tr = s == nstrips ? cvid[3] : aux_ends[s][2]
    tl = s == 1 ? cvid[4] : aux_ends[s-1][2]
    rpts, rlab = s == nstrips ? (right,lab_right) : (aux[s],aux_lab[s])
    lpts, llab = s == 1 ? (left,lab_left) : (aux[s-1],aux_lab[s-1])
    bpts, blab = bottom_parts[s]
    tpts, tlab = top_parts[s]
    sides = [
      (bl, bpts, blab),
      (br, rpts, rlab),
      (tr, reverse(tpts), reverse(tlab)),
      (tl, reverse(lpts), reverse(llab)),
    ]
    rs, ls, segs = _subdivide_rectangle(cc,sides,strip_pts[s],(a,F,s))
    append!(regions,rs); append!(rlabels,ls)
    for (t,u,w) in segs
      push!(get!(segments,t,Tuple{Int32,Int32}[]),(u,w))
    end
  end
  return FaceSubdivision(regions,rlabels,segments)
end

"""
    _subdivide_rectangle(cc, sides, interior, info)

Regions of a rectangle cut by surface segments. `sides` are the 4 sides in CCW order,
each `(start corner, points, labels of the sub-edges)`. `interior` are the points
`(vid, surface edge)` strictly inside. Returns the regions (vertex cycles, CCW), their
labels, and the segment pieces `(t,u,w)` oriented with IN on their left.
"""
function _subdivide_rectangle(cc::CutComplex,sides,interior,info)
  S = cc.S
  bseq = Int32[]; blab = Int8[]
  bsplit = Dict{Int32,Int}(); btri = Dict{Int32,Int32}()
  for (corner,pts,labs) in sides
    push!(bseq,corner); push!(blab,labs[1])
    for (i,p) in enumerate(pts)
      push!(bseq,p.vid); push!(blab,labs[i+1])
      if p.tri != 0
        bsplit[p.vid] = length(bseq); btri[p.vid] = p.tri
      end
    end
  end
  nb = length(bseq)

  # Segments: endpoints of each triangle inside the rectangle
  tri_ends = Dict{Int32,Vector{Int32}}()
  for (vid,e) in interior, t in S.edge_tris[e]
    push!(get!(tri_ends,t,Int32[]),vid)
  end
  for (vid,t) in btri
    push!(get!(tri_ends,t,Int32[]),vid)
  end
  adj = Dict{Int32,Vector{Tuple{Int32,Int32}}}()
  for (t,vs) in tri_ends
    length(vs) == 2 || error("$info: triangle $t has $(length(vs)) endpoints")
    push!(get!(adj,vs[1],Tuple{Int32,Int32}[]),(vs[2],t))
    push!(get!(adj,vs[2],Tuple{Int32,Int32}[]),(vs[1],t))
  end

  # Polylines between boundary split points
  polyline = Dict{Int32,Tuple{Vector{Int32},Vector{Int32}}}()
  visited = Set{Int32}()
  for s in keys(bsplit)
    vs, ts = Int32[s], Int32[]
    cur, tprev = s, Int32(0)
    push!(visited,s)
    while true
      nbrs = adj[cur]
      k = findfirst(x -> x[2] != tprev, nbrs)
      nxt, t = nbrs[k]
      push!(vs,nxt); push!(ts,t); push!(visited,nxt)
      cur, tprev = nxt, t
      haskey(bsplit,cur) && break
    end
    polyline[s] = (vs,ts)
  end
  for v in keys(adj)
    v ∈ visited || error("$info: closed loop of the surface inside a face strip")
  end

  # Trace the regions: walk the boundary CCW, turn into polylines at split points
  regions = Vector{Int32}[]; rlabels = Int8[]; insegs = Tuple{Int32,Int32,Int32}[]
  used = falses(nb)
  for k0 in 1:nb
    used[k0] && continue
    cycle = Int32[]; lab = blab[k0]; segs = Tuple{Int32,Int32,Int32}[]
    k = k0
    while true
      used[k] && error("$info: boundary sub-edge visited twice")
      used[k] = true
      blab[k] == lab || error("$info: region with inconsistent labels")
      push!(cycle,bseq[k])
      knext = mod1(k+1,nb)
      v = bseq[knext]
      if haskey(bsplit,v)
        vs, ts = polyline[v]
        for i in eachindex(ts)
          push!(segs,(ts[i],vs[i],vs[i+1]))
        end
        append!(cycle,vs[1:end-1])
        k = bsplit[vs[end]]
      else
        k = knext
      end
      k == k0 && break
    end
    push!(regions,cycle); push!(rlabels,lab)
    lab == IN && append!(insegs,segs)
  end
  length(insegs) == length(tri_ends) || error("$info: segments do not separate IN from OUT")
  return regions, rlabels, insegs
end
