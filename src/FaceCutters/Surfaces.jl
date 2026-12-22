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

function bounding_box(S::TriSurface)
  pmin = Point(ntuple(a->minimum(x->x[a],S.X),3))
  pmax = Point(ntuple(a->maximum(x->x[a],S.X),3))
  return pmin, pmax
end

############################################################################################
# Transformations

function transform(S::TriSurface,f)
  TriSurface(map(f,S.X),S.tri)
end

function rotation_matrix(axis,θ)
  u = normalize(axis)
  c, s = cos(θ), sin(θ)
  ux, uy, uz = u
  TensorValue(
    c+ux^2*(1-c),     ux*uy*(1-c)-uz*s, ux*uz*(1-c)+uy*s,
    uy*ux*(1-c)+uz*s, c+uy^2*(1-c),     uy*uz*(1-c)-ux*s,
    uz*ux*(1-c)-uy*s, uz*uy*(1-c)+ux*s, c+uz^2*(1-c))'
end

rotate(S::TriSurface,axis,θ;center=Point(0.,0.,0.)) = transform(S, x -> center + rotation_matrix(axis,θ)⋅(x-center))
translate(S::TriSurface,v) = transform(S, x -> x + v)
scale(S::TriSurface,s;center=Point(0.,0.,0.)) = transform(S, x -> center + s*(x-center))

############################################################################################
# Generators

function box_surface(pmin=Point(0.,0.,0.),pmax=Point(1.,1.,1.))
  X = [Point(ifelse(i&1==0,pmin[1],pmax[1]),ifelse(i&2==0,pmin[2],pmax[2]),ifelse(i&4==0,pmin[3],pmax[3])) for i in 0:7]
  quads = [(1,3,4,2),(5,6,8,7),(1,2,6,5),(3,7,8,4),(1,5,7,3),(2,4,8,6)] # outward
  tri = NTuple{3,Int}[]
  for (a,b,c,d) in quads
    push!(tri,(a,b,c),(a,c,d))
  end
  TriSurface(X,tri)
end

function icosphere(n::Integer=2;center=Point(0.,0.,0.),radius=1.0)
  φ = (1+sqrt(5))/2
  V = [(-1,φ,0),(1,φ,0),(-1,-φ,0),(1,-φ,0),(0,-1,φ),(0,1,φ),(0,-1,-φ),(0,1,-φ),(φ,0,-1),(φ,0,1),(-φ,0,-1),(-φ,0,1)]
  X = [normalize(Point(Float64.(v)...)) for v in V]
  F = [(1,12,6),(1,6,2),(1,2,8),(1,8,11),(1,11,12),(2,6,10),(6,12,5),(12,11,3),(11,8,7),(8,2,9),
       (4,10,5),(4,5,3),(4,3,7),(4,7,9),(4,9,10),(5,10,6),(3,5,12),(7,3,11),(9,7,8),(10,9,2)]
  for _ in 1:n
    mids = Dict{Tuple{Int,Int},Int}()
    function mid(i,j)
      get!(mids,minmax(i,j)) do
        push!(X,normalize((X[i]+X[j])/2)); length(X)
      end
    end
    F = reduce(vcat,[[(a,mid(a,b),mid(c,a)),(b,mid(b,c),mid(a,b)),(c,mid(c,a),mid(b,c)),(mid(a,b),mid(b,c),mid(c,a))] for (a,b,c) in F])
  end
  TriSurface([center + radius*x for x in X],F)
end

function torus(nu::Integer=16,nv::Integer=8;R=1.0,r=0.4,center=Point(0.,0.,0.))
  X = Point{3,Float64}[]
  idx(i,j) = mod(i,nu) + nu*mod(j,nv) + 1
  for j in 0:nv-1, i in 0:nu-1
    u, v = 2π*i/nu, 2π*j/nv
    push!(X,center + Point((R+r*cos(v))*cos(u),(R+r*cos(v))*sin(u),r*sin(v)))
  end
  tri = NTuple{3,Int}[]
  for j in 0:nv-1, i in 0:nu-1
    a, b, c, d = idx(i,j), idx(i+1,j), idx(i+1,j+1), idx(i,j+1)
    push!(tri,(a,b,c),(a,c,d))
  end
  S = TriSurface(X,tri)
  surface_volume(S) < 0 ? TriSurface(X,map(reverse,tri)) : S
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
