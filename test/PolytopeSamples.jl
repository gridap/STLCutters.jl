# Polygons and polyhedra that are not convex, for the tests of the convex decomposition and
# of the interior simplices. Included in the module of each test file.

using Gridap.ReferenceFEs: Polygon, polyhedron_from_faces

polygon(xy) = Polygon([ Point(Float64(x),Float64(y)) for (x,y) in xy ])

# The same polygon in space, on a tilted plane: `embed` takes the plane coordinates to
# space, `flatten` back
const plane_origin = Point(1.0,2.0,3.0)
const plane_e1 = VectorValue(2.0,1.0,2.0)/3
const plane_e2 = VectorValue(1.0,2.0,-2.0)/3
embed(x) = plane_origin + x[1]*plane_e1 + x[2]*plane_e2
flatten(x) = Point((x-plane_origin)⋅plane_e1,(x-plane_origin)⋅plane_e2)
embedded_polygon(xy) = Polygon([ embed(Point(Float64(x),Float64(y))) for (x,y) in xy ])

polyhedron(X,faces) = first(polyhedron_from_faces([Point(Float64.(x)...) for x in X],faces))

# Prism with base the polygon `xy` and height 1 (oriented outwards if `xy` is
# counter-clockwise)
function prism(xy)
  n = length(xy)
  X = [ [(x,y,0) for (x,y) in xy] ; [(x,y,1) for (x,y) in xy] ]
  sides = [ [i, i%n+1, i%n+1+n, i+n] for i in 1:n ]
  polyhedron(X,[[collect(reverse(1:n))];[collect(n+1:2n)];sides])
end

const square = [(0,0),(1,0),(1,1),(0,1)]
const L = [(0,0),(2,0),(2,1),(1,1),(1,2),(0,2)]
const U = [(0,0),(3,0),(3,2),(2,2),(2,1),(1,1),(1,2),(0,2)]      # area 5
const arches = [(0,0),(1,0),(1,2),(4,2),(4,0),(5,0),(5,3),(0,3)] # area 9
const M = [(0,0),(4,0),(4,2),(2,1),(0,2)]                        # area 6
const star = [(0,3),(-1,1),(-3,1),(-1.5,-0.5),(-2,-3),(0,-1.5),(2,-3),(1.5,-0.5),(3,1),(1,1)]
const comb = [(0,0),(7,0),(7,3),(6,3),(6,1),(5,1),(5,2),(4,2),(4,1),(3,1),(3,3),(2,3),(2,1),
              (1,1),(1,2),(0,2)]                                 # area 13

# The cube (0,2)³ without the octant (1,2)³: three reflex edges that meet at (1,1,1)
function cube_without_octant()
  faces = [
    [(0,0,0),(0,2,0),(2,2,0),(2,0,0)],
    [(0,0,0),(0,0,2),(0,2,2),(0,2,0)],
    [(0,0,0),(2,0,0),(2,0,2),(0,0,2)],
    [(0,0,2),(2,0,2),(2,1,2),(1,1,2),(1,2,2),(0,2,2)],
    [(2,0,0),(2,2,0),(2,2,1),(2,1,1),(2,1,2),(2,0,2)],
    [(0,2,0),(0,2,2),(1,2,2),(1,2,1),(2,2,1),(2,2,0)],
    [(1,1,1),(1,2,1),(1,2,2),(1,1,2)],
    [(1,1,1),(1,1,2),(2,1,2),(2,1,1)],
    [(1,1,1),(2,1,1),(2,2,1),(1,2,1)] ]
  X = unique(reduce(vcat,faces))
  polyhedron(X,[ [findfirst(isequal(x),X) for x in face] for face in faces ])
end
