# Common to the tests of the face cutter: cut, run the conformity battery
# (`ConformityChecks.jl`, from EmbeddedPolytopal.jl), report. Included in the module of
# each test file.
using Gridap, LinearAlgebra, Test
using Gridap.Geometry, Gridap.ReferenceFEs
using STLCutters
using GridapEmbedded.Interfaces: IN, OUT
using STLCutters: TriSurface, face_cut, face_cut_genus_free, FaceCutResult
using STLCutters: resolution_report, topology_report, marked_cells, print_diagnostics
using STLCutters: surface_volume, surface_area

include("ConformityChecks.jl")

"""
    run_case(S, bgmodel; verbose=true) -> (result, report)

Cuts `bgmodel` with the surface `S` and runs the conformity battery, plus:
volumes per background cell, IN volume = enclosed volume, interface area = surface area.
"""
function run_case(S, bgmodel; verbose=true, name="", cutter=face_cut, kwargs...)
  t = @elapsed res = cutter(bgmodel,S;kwargs...)
  bgvol = [prod(Tuple(x[8]-x[1])) for x in get_cell_coordinates(bgmodel)]
  r = check_polytopal_mesh(res.model; cell_to_parent=res.cell_to_bgcell, parent_volume=bgvol)
  check_inout!(r,res.model,res.cell_to_inout,surface_volume(S),surface_area(S);IN,OUT)
  # FE-readiness of Gridap's *default* quadratures (a Gridap issue, not a mesh defect):
  # recorded as statistics, not as errors.
  rq = check_quadratures!(MeshCheckReport(),res.model)
  r.stats[:gridap_face_quad_failures] = get(rq.errors,:face_quadrature,0)
  r.stats[:cell_quad_failures] = get(rq.errors,:cell_quadrature,0)
  r.stats[:num_cut_cells] = length(unique(res.cell_to_bgcell[res.cell_is_cut]))
  r.stats[:num_aux_faces] = length(res.cc.aux_lines)
  r.stats[:time_cut] = round(t,digits=3)
  if verbose
    println("=== $name")
    print_report(r)
  end
  return res, r
end

# The STL files of test/data
const STL_MESHES = Dict(:rabbit=>"293137",:eiffel=>"550964",:statue=>"252119",:heart=>"65904",:triumph=>"551021")
load_stl(name::Symbol) = TriSurface(STLGeometry(joinpath(@__DIR__,"..","data",STL_MESHES[name]*".stl")))

# Background: the bounding box of the surface enlarged by `margin`
function stl_bg(S,n;margin=1.0)
  pmin, pmax = get_bounding_box(S)
  CartesianDiscreteModel(pmin .- margin, pmax .+ margin, n)
end

# Combinatorial signature of a model: faces/edges of every cell as vertex sets
function topology_signature(model)
  topo = get_grid_topology(model)
  sig = Dict{Int,Any}()
  for d in (1,2)
    f2v = get_faces(topo,d,0)
    c2f = get_faces(topo,3,d)
    sig[d] = Set([ sort([sort(collect(f2v[f])) for f in c2f[c]]) for c in 1:num_cells(model) ])
    sig[10+d] = length(f2v)
  end
  return sig
end

# Surfaces for the tests: transformations and generators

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
