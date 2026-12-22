# Cut of a model on a background, checked and summarised in one line of results, and the
# comparison of such a line with a recorded reference. Shared by GeometriesTests.jl (ten
# geometries of test/data, every test run) and Thingi10K/ (200 models, on demand).
#
#   run_job(file, n; bg, id)          cut one model on one background, measure and check it
#   read_results(file)                results (or the reference) back as a Dict
#   test_against_reference(r, ref)    the @tests that compare a result with its reference
#
# See Thingi10K/README.md for the checks and the meaning of each column.

using Test

using STLCutters, Gridap, GridapEmbedded
using Gridap.Geometry, Gridap.ReferenceFEs, Gridap.Arrays, Gridap.CellData
using GridapEmbedded.Interfaces: IN, OUT, CUT
using STLCutters: get_stl

const TOL = 1e-9   # relative tolerance of every geometric check

"""
    background(geo, n; bg=:hex, margin=0.2)

Box `1 + 2 margin` times the bounding box of `geo`, cubic cells, `n` cells along its longest
side. `bg = :hex` Cartesian, `:tet` its simplexification, `:unstructured` the same
hexahedra as an unstructured model.
"""
function background(geo,n;bg=:hex,margin=0.2)
  pmin,pmax = get_bounding_box(geo)
  Δ = (pmax-pmin)*margin
  pmin,pmax = pmin-Δ,pmax+Δ
  sides = Tuple(pmax-pmin)
  h = maximum(sides)/n
  partition = map(s->max(1,ceil(Int,s/h)),sides)
  pmax = pmin + VectorValue(partition.*h)
  model = CartesianDiscreteModel(pmin,pmax,partition)
  bg == :hex && return model
  bg == :tet && return simplexify(model,positive=true)
  bg == :unstructured && return UnstructuredDiscreteModel(model)
  error("Unknown background $bg")
end

# Measures written out by hand, so that the checks do not lean on the code under test.

tet_volume(a,b,c,d) = abs(((b-a)×(c-a))⋅(d-a))/6
tri_area_vector(a,b,c) = ((b-a)×(c-a))/2

"Volume enclosed by a closed, outward-oriented triangulated surface (divergence theorem)."
function enclosed_volume(X,T)
  v = 0.0
  for t in 1:length(T.ptrs)-1
    i = T.ptrs[t]
    v += (X[T.data[i]]×X[T.data[i+1]])⋅X[T.data[i+2]]
  end
  v/6
end

# Digest of the cut that does not depend on the numbering of points, sub-cells or on the
# order in which threads produced them: a wrapping sum of one stable hash per entity.

mix(h::UInt64,x::UInt64) = (y = (h ⊻ x)*0x9e3779b97f4a7c15; y ⊻ (y >> 29))
mix(h::UInt64,x::Integer) = mix(h,x % UInt64)
mix(h::UInt64,x::Float64) = mix(h,reinterpret(UInt64,x+0.0))   # -0.0 and 0.0 alike
mix(h::UInt64,x::VectorValue) = foldl(mix,Tuple(x);init=h)

function cells_digest(X,T::Table,labels...)
  s = UInt64(0)
  for c in 1:length(T.ptrs)-1
    v = UInt64(0)
    for i in T.ptrs[c]:T.ptrs[c+1]-1
      v += mix(0x243f6a8885a308d3,X[T.data[i]])
    end
    for l in labels
      v = mix(v,l[c])
    end
    s += mix(v,length(labels))
  end
  s
end

function cut_digest(cutgeo)
  c,f = cutgeo.cut,cutgeo.cutfacets
  d = cells_digest(c.subcells.point_to_coords,c.subcells.cell_to_points,
        c.subcells.cell_to_bgcell,c.ls_to_subcell_to_inout[1])
  d = mix(d,cells_digest(c.subcells.point_to_rcoords,c.subcells.cell_to_points,
        c.subcells.cell_to_bgcell))
  d = mix(d,cells_digest(c.subfacets.point_to_coords,c.subfacets.facet_to_points,
        c.subfacets.facet_to_bgcell))
  d = mix(d,cells_digest(f.subfacets.point_to_coords,f.subfacets.cell_to_points,
        f.subfacets.cell_to_bgcell,f.ls_to_subfacet_to_inout[1]))
  d = foldl(mix,c.ls_to_bgcell_to_inoutcut[1];init=d)
  d = foldl(mix,f.ls_to_facet_to_inoutcut[1];init=d)
  d
end

const COLUMNS = (:id,:n,:bg,:status,:nbgcells,:nin,:nout,:ncut,:nsubcells,:nsubfacets,
  :nbfacets,:vol_in,:vol_out,:surface,:digest,:time)

relerr(a,b) = abs(a-b)/max(abs(b),floatmin())

"""
    run_job(file, n; bg=:hex, cutter=STLCutter(showprogress=false)) -> NamedTuple

Cut the model in `file` and check the result. `status` is `passed`, `failed:<checks>` (the
cut finished, the listed checks did not hold) or `error:<stage>:<exception type>`.
"""
function run_job(file,n;bg=:hex,cutter=STLCutter(showprogress=false),id=first(splitext(basename(file))))
  r = Dict{Symbol,Any}(k=>0 for k in COLUMNS)
  r[:id],r[:n],r[:bg] = id,n,bg
  r[:vol_in] = r[:vol_out] = r[:surface] = NaN
  r[:digest] = UInt64(0)
  stage = :load
  t0 = time()
  try
    geo = STLGeometry(file)
    stl = get_stl(geo)
    stage = :background
    model = background(geo,n;bg)
    r[:nbgcells] = num_cells(model)
    stage = :requisites
    check_requisites(geo,model)
    stage = :cut
    cutgeo = cut(cutter,model,geo)
    stage = :measure
    failed = check_cut!(r,cutgeo,model,stl)
    r[:status] = isempty(failed) ? "passed" : "failed:"*join(failed,"+")
  catch e
    e isa InterruptException && rethrow()
    r[:status] = "error:$stage:$(nameof(typeof(e)))"
  end
  r[:time] = round(time()-t0,digits=2)
  NamedTuple{COLUMNS}(Tuple(r[k] for k in COLUMNS))
end

"Fill the counts and measures of `r`; return the names of the checks that do not hold."
function check_cut!(r,cutgeo,model,stl)
  c = cutgeo.cut
  bgcell_to_ioc = c.ls_to_bgcell_to_inoutcut[1]
  sub = c.subcells
  X,T = sub.point_to_coords,sub.cell_to_points
  subcell_to_io = c.ls_to_subcell_to_inout[1]
  r[:nin]  = count(==(IN),bgcell_to_ioc)
  r[:nout] = count(==(OUT),bgcell_to_ioc)
  r[:ncut] = count(==(CUT),bgcell_to_ioc)
  r[:nsubcells] = length(T)
  r[:nsubfacets] = length(c.subfacets.facet_to_points)
  r[:nbfacets] = length(cutgeo.cutfacets.subfacets.cell_to_points)

  # Volumes: uncut background cells + sub-cells, by hand
  bgvol = get_cell_measure(Triangulation(model))
  vin  = sum(bgvol[findall(==(IN),bgcell_to_ioc)];init=0.0)
  vout = sum(bgvol[findall(==(OUT),bgcell_to_ioc)];init=0.0)
  vcut = sum(bgvol[findall(==(CUT),bgcell_to_ioc)];init=0.0)
  vsub_in = vsub_out = 0.0
  for k in 1:length(T)
    i = T.ptrs[k]
    v = tet_volume(X[T.data[i]],X[T.data[i+1]],X[T.data[i+2]],X[T.data[i+3]])
    subcell_to_io[k] == IN ? (vsub_in += v) : (vsub_out += v)
  end
  r[:vol_in],r[:vol_out] = vin+vsub_in,vout+vsub_out
  vbox = vin+vout+vcut

  # Surface: area of the pieces of Γ, and Σ n A with the normals the cut stores
  Xf,F = c.subfacets.point_to_coords,c.subfacets.facet_to_points
  area = 0.0
  nA = zero(eltype(Xf))
  flux = 0.0   # (1/3) ∫ x⋅n, the enclosed volume seen from the cut surface
  for k in 1:length(F)
    i = F.ptrs[k]
    a,b,d = Xf[F.data[i]],Xf[F.data[i+1]],Xf[F.data[i+2]]
    A = norm(tri_area_vector(a,b,d))
    n = c.subfacets.facet_to_normal[k]
    area += A
    nA += n*A
    flux += ((a+b+d)/3)⋅n*A/3
  end
  r[:surface] = area

  # References from the STL itself
  topo = get_grid_topology(stl)
  Xs,Ts = get_vertex_coordinates(topo),get_faces(topo,2,0)
  vstl = enclosed_volume(Xs,Ts)
  astl = sum(t->norm(tri_area_vector(Xs[Ts.data[Ts.ptrs[t]]],Xs[Ts.data[Ts.ptrs[t]+1]],
    Xs[Ts.data[Ts.ptrs[t]+2]])),1:length(Ts);init=0.0)

  # The same through Gridap's integration (uses the reference coordinates of the cut)
  Ω = Triangulation(cutgeo,PHYSICAL)
  Γ = EmbeddedBoundary(cutgeo)
  vol_gridap = sum(∫(1)*Measure(Ω,2))
  area_gridap = sum(∫(1)*Measure(Γ,2))

  r[:digest] = cut_digest(cutgeo)

  checks = (
    closure       = relerr(r[:vol_in]+r[:vol_out],vbox) < TOL,
    volume        = relerr(r[:vol_in],vstl) < TOL,
    surface       = relerr(area,astl) < TOL,
    closed        = norm(nA)/astl < TOL,
    flux          = relerr(flux,vstl) < TOL,
    gridap_volume = relerr(vol_gridap,r[:vol_in]) < TOL,
    gridap_surface= relerr(area_gridap,area) < TOL,
    labels        = r[:nin]+r[:nout]+r[:ncut] == r[:nbgcells],
  )
  [String(k) for (k,ok) in pairs(checks) if !ok]
end

print_row(io,r) = (println(io,join((k == :digest ? string(r[k],base=16) : repr(r[k]) for k in COLUMNS),'\t')); flush(io))

"A Thingi10K number or a name."
parse_id(s) = something(tryparse(Int,s),String(s))

"Results file → `Dict((id,n,bg) => NamedTuple)`."
function read_results(file)
  res = Dict{Tuple{Union{Int,String},Int,Symbol},NamedTuple}()
  for line in Iterators.drop(eachline(file),1)
    isempty(line) && continue
    f = split(line,'\t')
    r = (id=parse_id(strip(f[1],'"')), n=parse(Int,f[2]), bg=Symbol(lstrip(f[3],':')),
      status=String(strip(f[4],'"')), nbgcells=parse(Int,f[5]), nin=parse(Int,f[6]),
      nout=parse(Int,f[7]), ncut=parse(Int,f[8]), nsubcells=parse(Int,f[9]),
      nsubfacets=parse(Int,f[10]), nbfacets=parse(Int,f[11]), vol_in=parse(Float64,f[12]),
      vol_out=parse(Float64,f[13]), surface=parse(Float64,f[14]),
      digest=parse(UInt64,f[15],base=16), time=parse(Float64,f[16]))
    res[(r.id,r.n,r.bg)] = r
  end
  res
end

const INT_COLUMNS = (:nbgcells,:nin,:nout,:ncut)
const FLOAT_COLUMNS = (:vol_in,:vol_out,:surface)
const ORDER_DEPENDENT_COLUMNS = (:nsubcells,:nsubfacets,:nbfacets,:digest)

"""
    test_against_reference(r, ref; digest=true)

The status must be the reference's, also for jobs that do not pass (a model rejected by the
requisites, a failed check): any change must be seen, and the reference updated on purpose.
For passed jobs: equal labels, measures to `TOL` and, with `digest`, an identical
discretisation (the columns that depend on the thread schedule today).
"""
function test_against_reference(r,ref;digest=true)
  @test r.status == ref.status
  (ref.status == "passed" && r.status == "passed") || return
  for k in INT_COLUMNS
    @test r[k] == ref[k]
  end
  for k in FLOAT_COLUMNS
    @test isapprox(r[k],ref[k];rtol=TOL)
  end
  if digest
    for k in ORDER_DEPENDENT_COLUMNS
      @test r[k] == ref[k]
    end
  end
end
