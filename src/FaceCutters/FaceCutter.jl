#
# Face-based conforming cutter (design: EmbeddedPolytopal.jl, reports/01_face_cutter/DESIGN.md).
#
# Index conventions (0-based grid indices, axis a ∈ {1,2,3}, (b,c) = in-plane axes
# following a cyclically, so that e_b × e_c = e_a):
#   vertex  I            : I[a] ∈ 0:n_a
#   edge    (a, I)       : along axis a, I[a] ∈ 0:n_a-1 (slab), others are plane indices
#   face    (a, I)       : normal to axis a, I[a] ∈ 0:n_a (plane), others are slab indices
#   cell    I            : I[a] ∈ 0:n_a-1
#
# Vertex keys of the cut complex (all global):
#   (1, v, 0, 0)     surface vertex v                         -> (K, v)
#   (2, e, a, i)     surface edge e ∩ plane {x_a = X_a[i]}     -> (F, e)
#   (3, t, a, l)     background line (a, l) ∩ triangle t      -> (E, t)
#   (4, f, k, s)     endpoint s ∈ {0,1} of auxiliary line k of face f
#   (5, t, f, k)     auxiliary line k of face f ∩ triangle t
#
# Auxiliary lines: a face whose cut contains closed loops (the surface pokes through the
# face without touching its edges) is split into strips by lines {x_b = β} through the
# loops. β is a perturbed coordinate β₀ + λ ε^a + ε^4 (`PC`, see Predicates.jl and
# `auxiliary_coordinate`); these lines enter the same exact predicates as background lines,
# so all decisions remain exact and consistent.
#

const IN = Int8(1)
const OUT = Int8(2)
flip(l::Int8) = l == IN ? OUT : IN

const Key = NTuple{4,Int32}
const I3 = NTuple{3,Int}
const FaceKey = Tuple{Int,I3}
# A polytope of a cut cell: (face cycles, IN/OUT label)
const CellPolytope = Tuple{Vector{Vector{Int32}},Int8}

cyc(a) = (mod1(a+1,3), mod1(a+2,3))
setindex(I::I3,a,v) = ntuple(i -> i == a ? v : I[i], 3)

struct CartesianBG
  n :: I3
  X :: NTuple{3,Vector{Float64}}
end

function CartesianBG(model::DiscreteModel{3,3})
  xs = get_node_coordinates(get_grid(model))
  X = ntuple(a -> sort!(unique(x[a] for x in xs)), 3)
  n = map(x -> length(x)-1, X)
  @assert prod(n .+ 1) == length(xs) "Not a Cartesian model"
  return CartesianBG(n,X)
end

vertex_id(bg::CartesianBG,I) = 1 + I[1] + (bg.n[1]+1)*(I[2] + (bg.n[2]+1)*I[3])
cell_id(bg::CartesianBG,I) = 1 + I[1] + bg.n[1]*(I[2] + bg.n[2]*I[3])
face_id(bg::CartesianBG,a,I) = a + 3*(I[1] + (bg.n[1]+1)*(I[2] + (bg.n[2]+1)*I[3]))
vertex_coords(bg::CartesianBG,I) = Point(ntuple(a -> bg.X[a][I[a]+1], 3))
line_id(bg::CartesianBG,a,I) = (b = cyc(a); 1 + I[b[1]] + (bg.n[b[1]]+1)*I[b[2]])

# Faces of cell I, with their side: +1 if the cell is on the + side of the face plane
cell_faces(I::I3) = [(a, setindex(I,a,I[a]+o), o == 0 ? 1 : -1) for a in 1:3 for o in 0:1]

# Corners of face (a,I) in CCW order w.r.t. +e_a, and its 4 edges with traversal direction
function face_corners(a,I::I3)
  b, c = cyc(a)
  [setindex(setindex(I,b,I[b]+ob),c,I[c]+oc) for (ob,oc) in ((0,0),(1,0),(1,1),(0,1))]
end
function face_edges(a,I::I3)
  b, c = cyc(a)
  [(b, I, 1), (c, setindex(I,b,I[b]+1), 1), (b, setindex(I,c,I[c]+1), -1), (c, I, -1)]
end

# A point on a background edge or auxiliary line: either the crossing with triangle `tri`
# or (tri == 0) the endpoint of an auxiliary line at (perturbed) coordinate β along the edge.
struct LinePoint
  vid :: Int32
  tri :: Int32
  β   :: Union{Nothing,PC}
end

############################################################################################

mutable struct CutComplex
  bg :: CartesianBG
  S  :: TriSurface
  key_to_vid :: Dict{Key,Int32}
  coords     :: Vector{Point{3,Float64}}  # Coordinates of all vertices (bg vertices first)
  # Incidences
  vert_cell   :: Vector{I3}                                   # surface vertex -> cell
  cell_verts  :: Dict{I3,Vector{Int32}}                       # cell -> surface vertices
  edge_cross  :: Vector{Vector{Tuple{Int32,Int,I3}}}          # surface edge -> [(vid, a, face)]
  face_points :: Dict{FaceKey,Vector{Tuple{Int32,Int32}}}     # face -> [(vid, surface edge)]
  edge_points :: Dict{FaceKey,Vector{LinePoint}}              # bg edge -> points, sorted
  labels      :: Array{Int8,3}                                # bg vertex -> IN/OUT
  aux_lines   :: Dict{FaceKey,Vector{PC}}                     # face -> sorted β's
  face_subdivisions :: Dict{FaceKey,Any}
  # Voids in cells with several components of the enclosing label: (cell, void triangles).
  # Which component encloses the void is a containment question; it is resolved by
  # refinement (see Genus.jl), never by geometry.
  ambiguous_voids :: Vector{Tuple{I3,Vector{Int32}}}
end

function new_vertex!(cc::CutComplex,key::Key,x::Point)
  get!(cc.key_to_vid,key) do
    push!(cc.coords,x)
    Int32(length(cc.coords))
  end
end

function CutComplex(bg::CartesianBG,S::TriSurface)
  coords = Vector{Point{3,Float64}}(undef,prod(bg.n .+ 1))
  for k in 0:bg.n[3], j in 0:bg.n[2], i in 0:bg.n[1]
    coords[vertex_id(bg,(i,j,k))] = vertex_coords(bg,(i,j,k))
  end
  cc = CutComplex(bg,S,Dict{Key,Int32}(),coords,
    I3[],Dict{I3,Vector{Int32}}(),[Tuple{Int32,Int,I3}[] for _ in S.edges],
    Dict{FaceKey,Vector{Tuple{Int32,Int32}}}(),Dict{FaceKey,Vector{LinePoint}}(),
    zeros(Int8,bg.n .+ 1),Dict{FaceKey,Vector{PC}}(),Dict{FaceKey,Any}(),
    Tuple{I3,Vector{Int32}}[])
  locate_vertices!(cc)        # A
  edge_plane_crossings!(cc)   # B
  line_triangle_crossings!(cc)# C
  classify_vertices!(cc)      # D
  add_auxiliary_lines!(cc)    # E0
  sort_edge_points!(cc)
  return cc
end

# Largest m ∈ lo:hi with f(m) true (f monotone: true...true false...false), lo-1 if none.
function _last_true(f,lo,hi)
  while lo <= hi
    mid = (lo + hi) ÷ 2
    f(mid) ? (lo = mid + 1) : (hi = mid - 1)
  end
  return hi
end

############################################################################################
# Stage A: surface vertices in cells

function locate_vertices!(cc::CutComplex)
  bg, S = cc.bg, cc.S
  for (v,x) in enumerate(S.X)
    # slab s: X[s] < x ≤ X[s+1]   (a tie means below the perturbed plane)
    I = ntuple(a -> _last_true(m -> above_plane(x[a],bg.X[a][m+1]), 0, bg.n[a]), 3)
    all(a -> 0 <= I[a] < bg.n[a], 1:3) || error("Surface vertex $v = $x is not strictly inside the background box")
    push!(cc.vert_cell,I)
    push!(get!(cc.cell_verts,I,Int32[]),v)
    new_vertex!(cc,Key((1,v,0,0)),x)
  end
end

############################################################################################
# Stage B: surface edges crossing background planes -> (F,e)

function edge_plane_crossings!(cc::CutComplex)
  bg, S = cc.bg, cc.S
  for (e,(u,w)) in enumerate(S.edges)
    p, q = S.X[u], S.X[w]
    for a in 1:3
      b, c = cyc(a)
      lo, hi = minmax(p[a],q[a])
      # planes with lo ≤ X_a[i] < hi are crossed
      for i in (searchsortedfirst(bg.X[a],lo)-1):(searchsortedfirst(bg.X[a],hi)-2)
        xa = bg.X[a][i+1]
        jb = _last_true(m -> crossing_side(p,q,a,xa,b,bg.X[b][m+1]) > 0, 0, bg.n[b])
        jc = _last_true(m -> crossing_side(p,q,a,xa,c,bg.X[c][m+1]) > 0, 0, bg.n[c])
        (0 <= jb < bg.n[b] && 0 <= jc < bg.n[c]) || error("Surface edge $e leaves the background box")
        F = setindex(setindex(setindex((0,0,0),a,i),b,jb),c,jc)
        t = (xa - p[a])/(q[a] - p[a])
        x = p + t*(q - p)
        x = Point(ntuple(k -> k == a ? xa : clamp(x[k],bg.X[k][F[k]+1],bg.X[k][F[k]+2]), 3))
        vid = new_vertex!(cc,Key((2,e,a,i)),x)
        push!(cc.edge_cross[e],(vid,a,F))
        push!(get!(cc.face_points,(a,F),Tuple{Int32,Int32}[]),(vid,Int32(e)))
      end
    end
  end
end

############################################################################################
# Stage C: background lines piercing triangles -> (E,t)

# Does the perturbed line through `l`, parallel to axis `a`, pierce triangle P?
function line_pierces(P,a,l;ex=BG_EXPONENTS)
  b, c = cyc(a)
  s1 = line_side(P[1],P[2],l,b,c;ex)
  s2 = line_side(P[2],P[3],l,b,c;ex)
  s3 = line_side(P[3],P[1],l,b,c;ex)
  return s1 == s2 == s3
end

# Is the crossing of the (perturbed) line through l (parallel to a) with the plane of P
# above the perturbed plane {x_a = xa}?
function crossing_above(P,a,l,xa;ex=BG_EXPONENTS)
  x = Point(ntuple(k -> k == a ? xa : l[k], 3))
  return -vertex_side(P...,x;ex)*normal_sign(P...,a) > 0
end

function line_triangle_crossings!(cc::CutComplex)
  bg, S = cc.bg, cc.S
  for t in 1:num_triangles(S)
    P = tri_coords(S,t)
    for a in 1:3
      b, c = cyc(a)
      jbs = (searchsortedfirst(bg.X[b],minimum(x->x[b],P)) : searchsortedfirst(bg.X[b],maximum(x->x[b],P))-1) .- 1
      jcs = (searchsortedfirst(bg.X[c],minimum(x->x[c],P)) : searchsortedfirst(bg.X[c],maximum(x->x[c],P))-1) .- 1
      for jb in jbs, jc in jcs
        l = Point(ntuple(k -> k == b ? bg.X[b][jb+1] : (k == c ? bg.X[c][jc+1] : 0.0), 3))
        line_pierces(P,a,l) || continue
        m = _last_true(m -> crossing_above(P,a,l,bg.X[a][m+1]), 0, bg.n[a])
        0 <= m < bg.n[a] || error("Triangle $t crosses a background line outside the box")
        E = setindex(setindex(setindex((0,0,0),a,m),b,jb),c,jc)
        y = line_crossing_point(P...,a,l)
        x = Point(ntuple(k -> k == a ? clamp(y[a],bg.X[a][m+1],bg.X[a][m+2]) : l[k], 3))
        vid = new_vertex!(cc,Key((3,t,a,line_id(bg,a,E))),x)
        push!(get!(cc.edge_points,(a,E),LinePoint[]),LinePoint(vid,t,nothing))
      end
    end
  end
end

# Exact order of two points along the line parallel to axis `a` with (perturbed)
# coordinates `L` (`L[a]` unused). Auxiliary endpoints (tri == 0) are at their perturbed
# coordinate β along the line.
function line_point_lt(S,a,L::NTuple{3,PC},x::LinePoint,y::LinePoint)
  if x.tri != 0 && y.tri != 0
    return compare_line_crossings(tri_coords(S,x.tri),tri_coords(S,y.tri),a,L) < 0
  elseif x.tri == 0 && y.tri == 0
    return x.β < y.β
  elseif x.tri == 0 # β_x < X_a(y) ?
    return crossing_above(tri_coords(S,y.tri),a,L,x.β)
  else              # X_a(x) < β_y ?
    return !crossing_above(tri_coords(S,x.tri),a,L,y.β)
  end
end

function sort_edge_points!(cc::CutComplex)
  for ((a,E),pts) in cc.edge_points
    L = pcs(vertex_coords(cc.bg,E),BG_EXPONENTS)
    sort!(pts; lt = (x,y) -> line_point_lt(cc.S,a,L,x,y))
  end
end

############################################################################################
# Stage D: inside/outside classification of background vertices by crossing parity

num_crossings(cc::CutComplex,a,E) = count(p -> p.tri != 0, get(cc.edge_points,(a,E),()))

function classify_vertices!(cc::CutComplex)
  n = cc.bg.n
  lab = cc.labels
  for k in 0:n[3], j in 0:n[2]
    lab[1,j+1,k+1] = OUT # The box boundary is outside
    for i in 0:n[1]-1
      l = lab[i+1,j+1,k+1]
      lab[i+2,j+1,k+1] = isodd(num_crossings(cc,1,(i,j,k))) ? flip(l) : l
    end
  end
  # Consistency check along the other axes (guaranteed by exactness for closed surfaces)
  for a in 2:3, k in 0:n[3], j in 0:n[2], i in 0:n[1]
    I = (i,j,k)
    I[a] == n[a] && continue
    J = setindex(I,a,I[a]+1)
    l = lab[(I .+ 1)...]
    expected = isodd(num_crossings(cc,a,I)) ? flip(l) : l
    lab[(J .+ 1)...] == expected || error("Inconsistent inside/outside classification at vertex $J")
  end
  return lab
end

vertex_label(cc::CutComplex,I) = cc.labels[(I .+ 1)...]

############################################################################################
# Stage E0: auxiliary lines through the closed loops of S ∩ F

# Triangles with a segment on face F, and the endpoints of their segments that are
# on the face boundary (split points) or in its interior.
function face_triangles(cc::CutComplex,a,F)
  S = cc.S
  ts = Set{Int32}()
  for (vid,e) in get(cc.face_points,(a,F),())
    union!(ts,S.edge_tris[e])
  end
  for (eb,E,dir) in face_edges(a,F), p in get(cc.edge_points,(eb,E),())
    p.tri != 0 && push!(ts,p.tri)
  end
  return ts
end

# Closed loops of the segment graph of face F (components without boundary points)
function face_loops(cc::CutComplex,a,F)
  S = cc.S
  pts = get(cc.face_points,(a,F),Tuple{Int32,Int32}[])
  isempty(pts) && return Vector{Int32}[]
  # Interior points are linked through triangles; a triangle with a boundary point
  # makes its component open.
  tri_pts = Dict{Int32,Vector{Int32}}()
  for (vid,e) in pts, t in S.edge_tris[e]
    push!(get!(tri_pts,t,Int32[]),vid)
  end
  open_tris = Set{Int32}()
  for (eb,E,dir) in face_edges(a,F), p in get(cc.edge_points,(eb,E),())
    p.tri != 0 && push!(open_tris,p.tri)
  end
  vert_tris = Dict{Int32,Vector{Int32}}()
  for (t,vs) in tri_pts, v in vs
    push!(get!(vert_tris,v,Int32[]),t)
  end
  seen = Set{Int32}(); loops = Vector{Int32}[]
  for (v0,_) in pts
    v0 ∈ seen && continue
    comp = Int32[]; isopen = false; stack = [v0]; push!(seen,v0)
    while !isempty(stack)
      v = pop!(stack); push!(comp,v)
      for t in vert_tris[v]
        t ∈ open_tris && (isopen = true)
        for w in tri_pts[t]
          w ∉ seen && (push!(seen,w); push!(stack,w))
        end
      end
    end
    isopen || push!(loops,comp)
  end
  return loops
end

# b-coordinate of the crossing of surface edge e = (p,q) with the plane {x_a = xa + ε^a}:
#   y(ε) = p_b + (xa + ε^a - p_a) (q_b - p_b)/(q_a - p_a)   (exactly affine in ε^a)
function crossing_coordinate(S::TriSurface,e,a,xa,b)
  p, q = _ex3(S.X[S.edges[e][1]]), _ex3(S.X[S.edges[e][2]])
  s = (q[b] - p[b])/(q[a] - p[a])
  PC(p[b] + (_exact(xa) - p[a])*s, ntuple(k -> k == a ? s : zero(RBig), 4))
end

"""
    auxiliary_coordinate(cc, a, xa, b, loop, edge_of) -> PC

Coordinate β of an auxiliary line {x_b = β} of the face in the plane {x_a = xa + ε^a} that
crosses the closed loop `loop` of S ∩ F. The b-coordinates of the loop vertices are
y(ε) = y₀ + s ε^a (`crossing_coordinate`), and y_min < y_max in the order of ℝ(ε) (a simple
closed polygon does not have all its vertices on a line). Any β = β₀ + λ ε^a + w ε^4 (w > 0)
with y_min < β < y_max separates the loop vertices, hence crosses the loop; the ε^4 term puts
the line in general position. We take the rounded midpoint of the constructed coordinates when
it separates the loop (the generic case), and the exact midpoint (y_min + y_max)/2 + w ε^4
otherwise (e.g. an infinitesimal loop around a surface vertex lying on the plane, whose star
leans to one side). `w` = 1 or 2 alternates with the face index along c, so that the endpoints
of auxiliary lines of the two faces sharing an edge never coincide.
"""
function auxiliary_coordinate(cc::CutComplex,a,xa,b,loop,edge_of,w)
  ys = [crossing_coordinate(cc.S,edge_of[v],a,xa,b) for v in loop]
  ymin, ymax = extrema(ys)
  xb = [cc.coords[v][b] for v in loop]
  ε4 = ntuple(k -> k == 4 ? RBig(w) : zero(RBig), 4)
  β = PC(_exact((minimum(xb) + maximum(xb))/2), ε4)
  ymin < β < ymax && return β
  return PC((ymin.x + ymax.x)/2, (ymin.d .+ ymax.d)./2 .+ ε4)
end

function add_auxiliary_lines!(cc::CutComplex)
  bg = cc.bg
  for (a,F) in collect(keys(cc.face_points))
    loops = face_loops(cc,a,F)
    isempty(loops) && continue
    b, c = cyc(a)
    xa = bg.X[a][F[a]+1]
    edge_of = Dict(cc.face_points[(a,F)]) # loop vertex -> surface edge
    lo, hi = PC(bg.X[b][F[b]+1],b), PC(bg.X[b][F[b]+2],b)
    βs = PC[]
    for loop in loops
      β = auxiliary_coordinate(cc,a,xa,b,loop,edge_of,1 + isodd(F[c]))
      @assert lo < β < hi # inside the face (strictly, by construction)
      any(γ -> compare(γ,β) == 0, βs) || push!(βs,β)
    end
    sort!(βs)
    cc.aux_lines[(a,F)] = βs
    fid = face_id(bg,a,F)
    for (k,β) in enumerate(βs)
      # Endpoints on the bottom and top edges (parallel to b) of the face
      for (s,E) in enumerate(((b,F),(b,setindex(F,c,F[c]+1))))
        x = vertex_coords(bg,E[2]); x = Point(ntuple(i -> i == b ? Float64(β.x) : x[i], 3))
        vid = new_vertex!(cc,Key((4,fid,k,s-1)),x)
        push!(get!(cc.edge_points,E,LinePoint[]),LinePoint(vid,0,β))
      end
    end
  end
end

############################################################################################
# Stage E: subdivision of a background face into regions

struct FaceSubdivision
  regions  :: Vector{Vector{Int32}}                     # vertex cycles, CCW w.r.t. +e_a
  labels   :: Vector{Int8}
  segments :: Dict{Int32,Vector{Tuple{Int32,Int32}}}    # triangle -> pieces (u,w), IN on the left
end

function face_subdivision(cc::CutComplex,a,F)
  get!(cc.face_subdivisions,(a,F)) do
    _face_subdivision(cc,a,F)
  end :: FaceSubdivision
end

# Labels of the sub-edges of a line starting with label l0 (flip at triangle crossings)
function sublabels(pts::Vector{LinePoint},l0::Int8)
  labs = [l0]
  for p in pts
    push!(labs, p.tri != 0 ? flip(labs[end]) : labs[end])
  end
  return labs
end

function _face_subdivision(cc::CutComplex,a,F)
  bg, S = cc.bg, cc.S
  b, c = cyc(a)
  βs = get(cc.aux_lines,(a,F),PC[])
  nstrips = length(βs) + 1
  fid = face_id(bg,a,F)
  corners = face_corners(a,F)
  cvid = [vertex_id(bg,I) for I in corners]
  xa = bg.X[a][F[a]+1]
  Pxa = PC(xa,a)

  # Points on the 4 edges (sorted increasingly along each edge)
  bottom = get(cc.edge_points,(b,F),LinePoint[])
  right  = get(cc.edge_points,(c,setindex(F,b,F[b]+1)),LinePoint[])
  top    = get(cc.edge_points,(b,setindex(F,c,F[c]+1)),LinePoint[])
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
    L = ntuple(i -> i == a ? Pxa : (i == b ? β : PC(0,c)), 3) # the line {x_a = xa, x_b = β}
    l = Point(ntuple(i -> i == a ? xa : (i == b ? Float64(β.x) : 0.0), 3)) # for constructions
    clo, chi = bg.X[c][F[c]+1], bg.X[c][F[c]+2]
    pts = LinePoint[]
    for t in tris
      P = tri_coords(S,t)
      line_pierces(P,c,L) || continue
      (crossing_above(P,c,L,PC(clo,c)) && !crossing_above(P,c,L,PC(chi,c))) || continue
      y = line_crossing_point(P...,c,l)
      x = Point(ntuple(i -> i == a ? xa : (i == b ? Float64(β.x) : clamp(y[c],clo,chi)), 3))
      vid = new_vertex!(cc,Key((5,t,fid,k)),x)
      push!(pts,LinePoint(vid,t,nothing))
    end
    sort!(pts; lt = (x,y) -> line_point_lt(S,c,L,x,y))
    vb = cc.key_to_vid[Key((4,fid,k,0))]; vt = cc.key_to_vid[Key((4,fid,k,1))]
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

############################################################################################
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
    cc.vert_cell[p] == I && (vin = cc.key_to_vid[Key((1,p,0,0))])
    cc.vert_cell[q] == I && (vout = cc.key_to_vid[Key((1,q,0,0))])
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

############################################################################################
# Model generation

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
    topo.n_m_to_nface_to_mfaces[1,d+1] = Geometry.generate_cells_around(f2v,nv)
    topo.n_m_to_nface_to_mfaces[4,d+1] = c2f
    topo.n_m_to_nface_to_mfaces[d+1,4] = Geometry.generate_cells_around(c2f,length(face_vertices))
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
      labs = [vertex_label(cc,J) for J in vcat(face_corners(3,I),face_corners(3,setindex(I,3,I[3]+1)))]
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
        p, _ = ReferenceFEs.polyhedron_from_faces(coords[nodes],lfaces)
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
