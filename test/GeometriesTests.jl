module GeometriesTests

# Ten geometries of test/data, each cut on a background that resolves it (a few STL facets
# per cut cell) and compared with the recorded reference, GeometriesReference.tsv: status,
# labels, measures and the digest of the whole discretisation. A refactor must reproduce the
# reference bit for bit; a deliberate change of behaviour is a diff of that file:
#
#   STLCUTTERS_GEOMETRIES_UPDATE=1 julia -t 1 --project=<env> test/GeometriesTests.jl
#
# The whole set takes about 17 min in one process with one thread, most of it in the three
# largest models. STLCUTTERS_GEOMETRIES=<name>,<name>,... runs only those: one process per
# geometry, all at once, takes as long as the slowest (triumph).
# The digest depends on the thread schedule today: it is compared with one thread only.
# The battery on 200 Thingi10K models (Thingi10K/) does the same at scale, on demand.

using Test

include("Battery.jl")

const DATA = joinpath(@__DIR__,"data")
const REFERENCE = joinpath(@__DIR__,"GeometriesReference.tsv")

# name, file, cells along the longest side of the box, kind of background.
# In brackets: STL facets, cut cells, mean and maximum number of STL facets in a cut cell.
const GEOMETRIES = [
  ("cube",         "cube.stl",          20,  :hex),           # [    12,  1352,  1.3,   5]
  ("rabbit",       "Bunny-LowPoly.stl", 40,  :hex),           # [   292,  2906,  2.1,  10]
  ("rabbit",       "Bunny-LowPoly.stl", 20,  :tet),
  ("rabbit",       "Bunny-LowPoly.stl", 20,  :unstructured),
  ("wine_glass",   "wine_glass.stl",    40,  :hex),           # [  1104,  1572,  5.8,  34]
  ("chichen_itza", "47076.stl",         40,  :hex),           # [  1532,  2070,  5.0,  36]
  ("eiffel",       "550964.stl",        80,  :hex),           # [  6156,  3080,  8.9, 108]
  ("knot",         "37384.stl",         80,  :hex),           # [ 17596, 11028,  6.7,  40]
  ("statue",       "252119.stl",        160, :hex),           # [ 49950, 18452,  9.2,  35]
  ("heart",        "65904.stl",         160, :hex),           # [157726, 50326,  9.0,  33]
  ("bunny",        "Bunny.stl",         160, :hex),           # [112400, 47980,  7.2,  37]
  ("triumph",      "551021.stl",        160, :hex),           # [348128, 74816, 12.3,  64]
]

function main()
  update = get(ENV,"STLCUTTERS_GEOMETRIES_UPDATE","0") == "1"
  reference = isfile(REFERENCE) ? read_results(REFERENCE) : Dict()
  digest = Threads.nthreads() == 1
  results = []
  only = split(get(ENV,"STLCUTTERS_GEOMETRIES",""),',',keepempty=false)
  @assert !update || isempty(only) "The reference is recorded with all the geometries"
  for (name,file,n,bg) in GEOMETRIES
    isempty(only) || name in only || continue
    r = run_job(joinpath(DATA,file),n;bg,id=name)
    push!(results,r)
    update && continue
    @testset "$name n=$n $bg" begin
      test_against_reference(r,reference[(name,n,bg)];digest)
    end
  end
  if update
    @assert Threads.nthreads() == 1 "Record the reference with one thread"
    open(REFERENCE,"w") do io
      println(io,join(COLUMNS,'\t'))
      foreach(r->print_row(io,r),results)
    end
  end
end

main()

end # module
