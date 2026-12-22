module NonConvexClipTests

# Polyhedra with non-convex faces split by planes: a face crossed more than twice is closed
# along the cut line, not along its boundary.

using Test
using Gridap
using Gridap.ReferenceFEs
using Gridap.ReferenceFEs: polyhedron_from_faces, signed_volume, get_graph
using STLCutters
using STLCutters: Plane, Polyhedron, clipping, compute_distances!

# Prism with base the polygon `xy` (counter-clockwise) and height 1
function prism(xy)
  n = length(xy)
  X = [ [Point(x,y,0.0) for (x,y) in xy] ; [Point(x,y,1.0) for (x,y) in xy] ]
  sides = [ [i, i%n+1, i%n+1+n, i+n] for i in 1:n ]
  q,_ = polyhedron_from_faces(X,[[collect(reverse(1:n))];[collect(n+1:2n)];sides])
  Polyhedron(get_vertex_coordinates(q),get_graph(q),false,clipping)
end

# Volumes of the two sides, and the length of the chords that close the two bases on each
# side (edges on the plane at constant z). The signed volumes do not see a wrong pairing
# (the pieces overlap with opposite signs): the chords do.
function split_measures(p,origin,n)
  p = prism(p)
  compute_distances!(p,[Plane(origin,n)],[1])
  p⁻,p⁺ = split(p,1)
  signed_volume(p⁻), signed_volume(p⁺), chords(p⁻), chords(p⁺)
end

function chords(p)
  X = get_vertex_coordinates(p)
  on_plane(v) = 1 in p.metadata.vertex_to_planes[v]
  len = 0.0
  for v in 1:num_vertices(p), w in get_graph(p)[v]
    if v < w && on_plane(v) && on_plane(w) && X[v][3] == X[w][3]
      len += norm(X[v]-X[w])
    end
  end
  len
end

# A U (area 5): arms x ∈ (0,1) and (2,3), up to y = 2; base y ∈ (0,1)
U = [(0,0),(3,0),(3,2),(2,2),(2,1),(1,1),(1,2),(0,2)]
ex,ey = VectorValue(1.0,0.0,0.0), VectorValue(0.0,1.0,0.0)

@test prism(U) |> signed_volume ≈ 5

# Across the arms: both U faces are crossed four times
v⁻,v⁺,c⁻,c⁺ = split_measures(U,Point(0.0,1.5,0.0),ey)
@test v⁻ ≈ 4
@test v⁺ ≈ 1
@test c⁻ ≈ 4
@test c⁺ ≈ 4
v⁻,v⁺,c⁻,c⁺ = split_measures(U,Point(0.0,1.5,0.0),-ey)
@test v⁻ ≈ 1
@test v⁺ ≈ 4
@test c⁻ ≈ 4
@test c⁺ ≈ 4

# Through the two reflex edges (vertices on the plane) and along one arm
v⁻,v⁺,c⁻,c⁺ = split_measures(U,Point(0.0,1.0,0.0),ey)
@test v⁻ ≈ 3
@test v⁺ ≈ 2
v⁻,v⁺,c⁻,c⁺ = split_measures(U,Point(0.5,0.0,0.0),ex)
@test v⁻ ≈ 1
@test v⁺ ≈ 4

# Oblique: every stretch of the cut line has a different length
n = VectorValue(1.0,4.0,0.0)/sqrt(17)
v⁻,v⁺,c⁻,c⁺ = split_measures(U,Point(1.5,1.5,0.0),n)
@test v⁻ + v⁺ ≈ 5
@test v⁺ ≈ 0.5*(0.875+0.625) + 0.5*(0.375+0.125)
@test c⁻ ≈ sqrt(17)
@test c⁺ ≈ sqrt(17)

# Two nested arches cut at their feet: same boundary pattern as the U, opposite pairing
A = [(0,0),(1,0),(1,2),(4,2),(4,0),(5,0),(5,3),(0,3)]
@test prism(A) |> signed_volume ≈ 9
v⁻,v⁺,c⁻,c⁺ = split_measures(A,Point(0.0,1.0,0.0),ey)
@test v⁻ ≈ 2
@test v⁺ ≈ 7
@test c⁻ ≈ 4
@test c⁺ ≈ 4

# An M whose notch ends on the plane: two crossings at the same point (the two edges of the
# notch), ordered as if the plane were slightly on the negative side
M = [(0,0),(4,0),(4,2),(2,1),(0,2)]
@test prism(M) |> signed_volume ≈ 6
v⁻,v⁺,c⁻,c⁺ = split_measures(M,Point(0.0,1.0,0.0),-ey)
@test v⁻ ≈ 2
@test v⁺ ≈ 4
@test c⁻ ≈ 8
v⁻,v⁺,c⁻,c⁺ = split_measures(M,Point(0.0,1.0,0.0),ey)
@test v⁻ ≈ 4
@test v⁺ ≈ 2

end # module
