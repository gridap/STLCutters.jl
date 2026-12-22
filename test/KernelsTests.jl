module KernelsTests

# The kernel of polygons and polyhedra (the points that see all of the polytope) and a
# point inside it. References: the measure of the kernel, by hand or from the half-planes
# of the edges clipped one by one in this file; and, for the point, that the cones from
# it over the facets are all positively oriented and fill the polytope.

using Test
using Gridap
using Gridap.ReferenceFEs
using Gridap.ReferenceFEs: GeneralPolytope, get_graph, isactive, signed_volume
using STLCutters
using STLCutters: kernel_polytope, kernel_point, graph_area, volume

include("PolytopeSamples.jl")

cross2(a,b) = a[1]*b[2] - a[2]*b[1]
area(c) = sum( i -> cross2(c[i],c[mod1(i+1,length(c))]), 1:length(c) )/2

# The convex polygon `c` on the left of the line from `a` to `b`
function clip_left(c,a,b)
  side(x) = cross2(b-a,x-a)
  out = eltype(c)[]
  for i in 1:length(c)
    x,y = c[i],c[mod1(i+1,length(c))]
    side(x) ≥ 0 && push!(out,x)
    side(x)*side(y) < 0 && push!(out,x+(y-x)*(side(x)/(side(x)-side(y))))
  end
  out
end

# Area of the kernel of a counter-clockwise polygon: a box clipped by its edges
function kernel_area(xy)
  c = [ Point(Float64(x),Float64(y)) for (x,y) in ((-10,-10),(10,-10),(10,10),(-10,10)) ]
  X = [ Point(Float64(x),Float64(y)) for (x,y) in xy ]
  for i in 1:length(X)
    c = clip_left(c,X[i],X[mod1(i+1,length(X))])
    length(c) ≥ 3 || return 0.0
  end
  area(c)
end

measure(k::GeneralPolytope{2,2}) = abs(graph_area(k))
measure(k::GeneralPolytope{2,3}) = norm(graph_area(k))
measure(k::GeneralPolytope{3}) = volume(k)
measure(::Nothing) = 0.0

# Polygons, in the plane and in space, both orientations
@test kernel_area(square) ≈ 1
@test kernel_area(L) ≈ 1
@test kernel_area(M) ≈ 2
@test kernel_area(star) > 1
for xy in (square,L,M,star,U,arches,comb), make in (polygon,embedded_polygon), points in (xy,reverse(xy))
  p = make(points)
  k = kernel_polytope(p)
  @test measure(k) ≈ kernel_area(xy) atol=1e-12
  x = kernel_point(p)
  @test isnothing(x) == (kernel_area(xy) == 0)
  if !isnothing(x)
    # the triangles from the point over the edges: none inverted, and they add up
    X,graph = get_vertex_coordinates(p),get_graph(p)
    areas = [ graph_area(Polygon([x,X[v],X[graph[v][2]]])) for v in 1:num_vertices(p) ]
    total = graph_area(p)
    @test all( a -> a⋅total > 0, areas )
    @test sum(areas) ≈ total
  end
end

# Polyhedra
for (p,kernel_volume) in ((prism(square),1),(prism(L),1),(prism(M),2),(prism(star),kernel_area(star)),
                          (prism(U),0),(prism(comb),0),(cube_without_octant(),1))
  k = kernel_polytope(p)
  @test measure(k) ≈ kernel_volume atol=1e-12
  x = kernel_point(p)
  @test isnothing(x) == (kernel_volume == 0)
  if !isnothing(x)
    # the tetrahedra from the point over the facets (as fans): none inverted, they add up
    X = get_vertex_coordinates(p)
    volumes = Float64[]
    for f in get_faces(p,2,0), i in 2:length(f)-1
      a,b,c = X[f[1]]-x,X[f[i]]-x,X[f[i+1]]-x
      push!(volumes,(a×b)⋅c/6)
    end
    @test sum(volumes) ≈ signed_volume(p)
    @test all( f -> sum( i -> ((X[f[1]]-x)×(X[f[i]]-x))⋅(X[f[i+1]]-x), 2:length(f)-1 )*signed_volume(p) > 0, get_faces(p,2,0) )
  end
end

# A kernel without interior: two squares that share a vertex, seen whole only from it
bowtie = polygon([(0,0),(1,0),(1,1),(2,1),(2,2),(1,2),(1,1),(0,1)])
@test measure(kernel_polytope(bowtie)) ≈ 0 atol=1e-12
@test isnothing(kernel_point(bowtie))

end # module
