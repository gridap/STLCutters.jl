#
# Closed, oriented triangle surfaces.
#
# Conventions: triangles are oriented counter-clockwise seen from outside (outward normal
# by the right-hand rule). The edge `tri_edges[t][i]` joins `tri[t][i]` and
# `tri[t][mod1(i+1,3)]`. Every edge has exactly two triangles (watertight, edge-manifold).
#

struct TriSurface
  X         :: Vector{Point{3,Float64}}
  tri       :: Vector{NTuple{3,Int32}}
  edges     :: Vector{NTuple{2,Int32}}   # (v1,v2) with v1 < v2
  tri_edges :: Vector{NTuple{3,Int32}}
  edge_tris :: Vector{NTuple{2,Int32}}
  vert_tris :: Vector{Vector{Int32}}
end

function TriSurface(X::AbstractVector{<:Point{3}},tri::AbstractVector)
  X = collect(Point{3,Float64},X)
  tri = [NTuple{3,Int32}(Tuple(t)) for t in tri]
  edge_id = Dict{NTuple{2,Int32},Int32}()
  edges = NTuple{2,Int32}[]
  edge_tris_v = Vector{Int32}[]
  tri_edges = Vector{NTuple{3,Int32}}(undef,length(tri))
  for (t,(a,b,c)) in enumerate(tri)
    es = map(((a,b),(b,c),(c,a))) do (u,v)
      key = minmax(u,v)
      e = get!(edge_id,key) do
        push!(edges,key); push!(edge_tris_v,Int32[]); Int32(length(edges))
      end
      push!(edge_tris_v[e],t)
      e
    end
    tri_edges[t] = es
  end
  for (e,ts) in enumerate(edge_tris_v)
    length(ts) == 2 || error("Surface is not watertight/edge-manifold: edge $e has $(length(ts)) triangles")
  end
  edge_tris = [(ts[1],ts[2]) for ts in edge_tris_v]
  vert_tris = [Int32[] for _ in X]
  for (t,vs) in enumerate(tri), v in vs
    push!(vert_tris[v],t)
  end
  S = TriSurface(X,tri,edges,tri_edges,edge_tris,vert_tris)
  check_orientation(S)
  return S
end

num_vertices(S::TriSurface) = length(S.X)
num_triangles(S::TriSurface) = length(S.tri)
num_edges(S::TriSurface) = length(S.edges)
tri_coords(S::TriSurface,t) = map(v -> S.X[v], S.tri[t])

# Directed version (u -> w) of edge e as it appears in the boundary loop of triangle t
function directed_edge(S::TriSurface,t,e)
  i = findfirst(isequal(e),S.tri_edges[t])
  vs = S.tri[t]
  return vs[i], vs[mod1(i+1,3)]
end

function check_orientation(S::TriSurface)
  for e in eachindex(S.edges)
    t1, t2 = S.edge_tris[e]
    directed_edge(S,t1,e) == reverse(directed_edge(S,t2,e)) ||
      error("Surface is not consistently oriented at edge $e")
  end
end

function surface_volume(S::TriSurface)
  sum(dot(x1,cross(x2,x3)) for (x1,x2,x3) in (tri_coords(S,t) for t in 1:num_triangles(S)))/6
end

function surface_area(S::TriSurface)
  sum(norm(cross(x2-x1,x3-x1)) for (x1,x2,x3) in (tri_coords(S,t) for t in 1:num_triangles(S)))/2
end

function get_bounding_box(S::TriSurface)
  pmin = Point(ntuple(a->minimum(x->x[a],S.X),3))
  pmax = Point(ntuple(a->maximum(x->x[a],S.X),3))
  return pmin, pmax
end

"""
    TriSurface(geo::STLGeometry)

The surface of an `STLGeometry` (its vertices already merged), oriented outwards.
"""
function TriSurface(geo::STLGeometry)
  grid = get_grid(get_stl(geo))
  X = collect(get_node_coordinates(grid))
  tri = [Tuple(c) for c in get_cell_node_ids(grid)]
  S = TriSurface(X,tri)
  surface_volume(S) < 0 ? TriSurface(X,map(reverse,S.tri)) : S
end
