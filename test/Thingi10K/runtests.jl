module Thingi10KTests

# Compares the battery with `reference.tsv`. Not part of the default test run (≈ 1000 cuts):
#
#   STLCUTTERS_THINGI10K_TESTS=1                  enable from test/runtests.jl
#   STLCUTTERS_THINGI10K=<dir>                    data folder (default: ../../../data/thingi10k)
#   STLCUTTERS_THINGI10K_MAXJOBS=<k>              only every ⌈njobs/k⌉-th job (quick look)
#   STLCUTTERS_THINGI10K_DIGEST=0                 skip what depends on the thread schedule today
#                                                 (digest, sub-cell and facet counts)
#   STLCUTTERS_THINGI10K_UPDATE=1                 rewrite reference.tsv from this run

using Test

include("Jobs.jl")

const REFERENCE = joinpath(@__DIR__,"reference.tsv")
function main()
  ids = available_models()
  if isempty(ids)
    @warn "No Thingi10K models in $(data_dir()): run test/Thingi10K/download.jl"
    return
  end
  reference = isfile(REFERENCE) ? read_results(REFERENCE) : Dict()
  jobs = filter(j -> j[1] in ids, sort!(collect(keys(reference))))
  update = get(ENV,"STLCUTTERS_THINGI10K_UPDATE","0") == "1"
  update && (jobs = battery_jobs(ids))
  maxjobs = parse(Int,get(ENV,"STLCUTTERS_THINGI10K_MAXJOBS","0"))
  maxjobs > 0 && (jobs = jobs[1:cld(length(jobs),maxjobs):end])
  digest = get(ENV,"STLCUTTERS_THINGI10K_DIGEST","1") == "1"

  out = update ? REFERENCE*".new" : nothing
  update && rm(out;force=true)
  @testset "Thingi10K ($(length(jobs)) jobs)" begin
    for job in jobs
      (id,n,bg) = job
      r = run_job(model_file(id),n;bg,id)
      update && open(io->(filesize(out) == 0 && println(io,join(COLUMNS,'\t')); print_row(io,r)),out,"a")
      haskey(reference,job) || continue
      ref = reference[job]
      @testset "$id n=$n $bg" begin
        test_against_reference(r,ref;digest)
      end
    end
  end
  update && mv(out,REFERENCE;force=true)
end

main()

end # module
