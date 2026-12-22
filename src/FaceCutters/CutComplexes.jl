# The cut complex of the face cut (stages A to E0): the Cartesian background by indices
# (`CartesianBG`), the vertices of the cut with their global keys and what each lies on
# (`CutComplex`), the IN / OUT labels of the background vertices and the auxiliary lines.
# Design: EmbeddedPolytopal.jl, reports/01_face_cutter/DESIGN.md.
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
# loops. β is a perturbed coordinate β₀ + λ ε^a + ε^4 (`PerturbedCoordinate`, see Predicates.jl and
# `auxiliary_coordinate`); these lines enter the same exact predicates as background lines,
# so all decisions remain exact and consistent.
#

# Labels: GridapEmbedded's `IN` / `OUT`
opposite(label) = -label

const CutVertexKey = NTuple{4,Int32}
const GridIndex = NTuple{3,Int}
const FaceKey = Tuple{Int,GridIndex}
# A polytope of a cut cell: (face cycles, IN/OUT label)
const CellPolytope = Tuple{Vector{Vector{Int32}},Int8}

in_plane_axes(a) = (mod1(a+1,3), mod1(a+2,3))
set_axis(I::GridIndex,a,v) = ntuple(i -> i == a ? v : I[i], 3)

struct CartesianBG
  n :: GridIndex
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
line_id(bg::CartesianBG,a,I) = (b = in_plane_axes(a); 1 + I[b[1]] + (bg.n[b[1]]+1)*I[b[2]])

# Faces of cell I, with their side: +1 if the cell is on the + side of the face plane
cell_faces(I::GridIndex) = [(a, set_axis(I,a,I[a]+o), o == 0 ? 1 : -1) for a in 1:3 for o in 0:1]

# Corners of face (a,I) in CCW order w.r.t. +e_a, and its 4 edges with traversal direction
function face_corners(a,I::GridIndex)
  b, c = in_plane_axes(a)
  [set_axis(set_axis(I,b,I[b]+ob),c,I[c]+oc) for (ob,oc) in ((0,0),(1,0),(1,1),(0,1))]
end
function face_edges(a,I::GridIndex)
  b, c = in_plane_axes(a)
  [(b, I, 1), (c, set_axis(I,b,I[b]+1), 1), (b, set_axis(I,c,I[c]+1), -1), (c, I, -1)]
end

# A point on a background edge or auxiliary line: either the crossing with triangle `tri`
# or (tri == 0) the endpoint of an auxiliary line at (perturbed) coordinate β along the edge.
struct LinePoint
  vid :: Int32
  tri :: Int32
  β   :: Union{Nothing,PerturbedCoordinate}
end

# The subdivision of a background face into regions (see `FaceSubdivisions.jl`)
struct FaceSubdivision
  regions  :: Vector{Vector{Int32}}                     # vertex cycles, CCW w.r.t. +e_a
  labels   :: Vector{Int8}
  segments :: Dict{Int32,Vector{Tuple{Int32,Int32}}}    # triangle -> pieces (u,w), IN on the left
end

############################################################################################

mutable struct CutComplex
  bg :: CartesianBG
  S  :: TriSurface
  key_to_vid :: Dict{CutVertexKey,Int32}
  coords     :: Vector{Point{3,Float64}}  # Coordinates of all vertices (bg vertices first)
  # Incidences
  vert_cell   :: Vector{GridIndex}                                   # surface vertex -> cell
  cell_verts  :: Dict{GridIndex,Vector{Int32}}                       # cell -> surface vertices
  edge_cross  :: Vector{Vector{Tuple{Int32,Int,GridIndex}}}          # surface edge -> [(vid, a, face)]
  face_points :: Dict{FaceKey,Vector{Tuple{Int32,Int32}}}     # face -> [(vid, surface edge)]
  edge_points :: Dict{FaceKey,Vector{LinePoint}}              # bg edge -> points, sorted
  labels      :: Array{Int8,3}                                # bg vertex -> IN/OUT
  aux_lines   :: Dict{FaceKey,Vector{PerturbedCoordinate}}                     # face -> sorted β's
  face_subdivisions :: Dict{FaceKey,FaceSubdivision}
  # Voids in cells with several components of the enclosing label: (cell, void triangles).
  # Which component encloses the void is a containment question; it is resolved by
  # refinement (see Genus.jl), never by geometry.
  ambiguous_voids :: Vector{Tuple{GridIndex,Vector{Int32}}}
end

function new_vertex!(cc::CutComplex,key::CutVertexKey,x::Point)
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
  cc = CutComplex(bg,S,Dict{CutVertexKey,Int32}(),coords,
    GridIndex[],Dict{GridIndex,Vector{Int32}}(),[Tuple{Int32,Int,GridIndex}[] for _ in S.edges],
    Dict{FaceKey,Vector{Tuple{Int32,Int32}}}(),Dict{FaceKey,Vector{LinePoint}}(),
    zeros(Int8,bg.n .+ 1),Dict{FaceKey,Vector{PerturbedCoordinate}}(),Dict{FaceKey,FaceSubdivision}(),
    Tuple{GridIndex,Vector{Int32}}[])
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
    new_vertex!(cc,CutVertexKey((1,v,0,0)),x)
  end
end

############################################################################################
# Stage B: surface edges crossing background planes -> (F,e)

function edge_plane_crossings!(cc::CutComplex)
  bg, S = cc.bg, cc.S
  for (e,(u,w)) in enumerate(S.edges)
    p, q = S.X[u], S.X[w]
    for a in 1:3
      b, c = in_plane_axes(a)
      lo, hi = minmax(p[a],q[a])
      # planes with lo ≤ X_a[i] < hi are crossed
      for i in (searchsortedfirst(bg.X[a],lo)-1):(searchsortedfirst(bg.X[a],hi)-2)
        xa = bg.X[a][i+1]
        jb = _last_true(m -> crossing_side(p,q,a,xa,b,bg.X[b][m+1]) > 0, 0, bg.n[b])
        jc = _last_true(m -> crossing_side(p,q,a,xa,c,bg.X[c][m+1]) > 0, 0, bg.n[c])
        (0 <= jb < bg.n[b] && 0 <= jc < bg.n[c]) || error("Surface edge $e leaves the background box")
        F = set_axis(set_axis(set_axis((0,0,0),a,i),b,jb),c,jc)
        t = (xa - p[a])/(q[a] - p[a])
        x = p + t*(q - p)
        x = Point(ntuple(k -> k == a ? xa : clamp(x[k],bg.X[k][F[k]+1],bg.X[k][F[k]+2]), 3))
        vid = new_vertex!(cc,CutVertexKey((2,e,a,i)),x)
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
  b, c = in_plane_axes(a)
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
      b, c = in_plane_axes(a)
      jbs = (searchsortedfirst(bg.X[b],minimum(x->x[b],P)) : searchsortedfirst(bg.X[b],maximum(x->x[b],P))-1) .- 1
      jcs = (searchsortedfirst(bg.X[c],minimum(x->x[c],P)) : searchsortedfirst(bg.X[c],maximum(x->x[c],P))-1) .- 1
      for jb in jbs, jc in jcs
        l = Point(ntuple(k -> k == b ? bg.X[b][jb+1] : (k == c ? bg.X[c][jc+1] : 0.0), 3))
        line_pierces(P,a,l) || continue
        m = _last_true(m -> crossing_above(P,a,l,bg.X[a][m+1]), 0, bg.n[a])
        0 <= m < bg.n[a] || error("Triangle $t crosses a background line outside the box")
        E = set_axis(set_axis(set_axis((0,0,0),a,m),b,jb),c,jc)
        y = line_crossing_point(P...,a,l)
        x = Point(ntuple(k -> k == a ? clamp(y[a],bg.X[a][m+1],bg.X[a][m+2]) : l[k], 3))
        vid = new_vertex!(cc,CutVertexKey((3,t,a,line_id(bg,a,E))),x)
        push!(get!(cc.edge_points,(a,E),LinePoint[]),LinePoint(vid,t,nothing))
      end
    end
  end
end

# Exact order of two points along the line parallel to axis `a` with (perturbed)
# coordinates `L` (`L[a]` unused). Auxiliary endpoints (tri == 0) are at their perturbed
# coordinate β along the line.
function line_point_lt(S,a,L::NTuple{3,PerturbedCoordinate},x::LinePoint,y::LinePoint)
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
    L = perturbed_coordinates(vertex_coords(cc.bg,E),BG_EXPONENTS)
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
      lab[i+2,j+1,k+1] = isodd(num_crossings(cc,1,(i,j,k))) ? opposite(l) : l
    end
  end
  # Consistency check along the other axes (guaranteed by exactness for closed surfaces)
  for a in 2:3, k in 0:n[3], j in 0:n[2], i in 0:n[1]
    I = (i,j,k)
    I[a] == n[a] && continue
    J = set_axis(I,a,I[a]+1)
    l = lab[(I .+ 1)...]
    expected = isodd(num_crossings(cc,a,I)) ? opposite(l) : l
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
  PerturbedCoordinate(p[b] + (_exact(xa) - p[a])*s, ntuple(k -> k == a ? s : zero(RBig), 4))
end

"""
    auxiliary_coordinate(cc, a, xa, b, loop, edge_of) -> PerturbedCoordinate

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
  β = PerturbedCoordinate(_exact((minimum(xb) + maximum(xb))/2), ε4)
  ymin < β < ymax && return β
  return PerturbedCoordinate((ymin.x + ymax.x)/2, (ymin.d .+ ymax.d)./2 .+ ε4)
end

function add_auxiliary_lines!(cc::CutComplex)
  bg = cc.bg
  for (a,F) in collect(keys(cc.face_points))
    loops = face_loops(cc,a,F)
    isempty(loops) && continue
    b, c = in_plane_axes(a)
    xa = bg.X[a][F[a]+1]
    edge_of = Dict(cc.face_points[(a,F)]) # loop vertex -> surface edge
    lo, hi = PerturbedCoordinate(bg.X[b][F[b]+1],b), PerturbedCoordinate(bg.X[b][F[b]+2],b)
    βs = PerturbedCoordinate[]
    for loop in loops
      β = auxiliary_coordinate(cc,a,xa,b,loop,edge_of,1 + isodd(F[c]))
      @assert lo < β < hi # inside the face (strictly, by construction)
      any(γ -> cmp(γ,β) == 0, βs) || push!(βs,β)
    end
    sort!(βs)
    cc.aux_lines[(a,F)] = βs
    fid = face_id(bg,a,F)
    for (k,β) in enumerate(βs)
      # Endpoints on the bottom and top edges (parallel to b) of the face
      for (s,E) in enumerate(((b,F),(b,set_axis(F,c,F[c]+1))))
        x = vertex_coords(bg,E[2]); x = Point(ntuple(i -> i == b ? Float64(β.x) : x[i], 3))
        vid = new_vertex!(cc,CutVertexKey((4,fid,k,s-1)),x)
        push!(get!(cc.edge_points,E,LinePoint[]),LinePoint(vid,0,β))
      end
    end
  end
end
