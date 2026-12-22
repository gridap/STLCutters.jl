# Runs chunk k of K of the battery (jobs k, k+K, ...), one results file per chunk; resumable.
#
#   julia -t 1 --project=<env> run_chunk.jl <k> <K> <outdir>
#
# One thread: with several the sub-triangulation changes from run to run (see README.md).
include(joinpath(@__DIR__,"Jobs.jl"))
k,K = parse(Int,ARGS[1]),parse(Int,ARGS[2])
out = joinpath(mkpath(ARGS[3]),"chunk_$(k)_of_$(K).tsv")
jobs = battery_jobs()[k:K:end]
skip = isfile(out) ? Set(keys(read_results(out))) : Set()
println("chunk $k/$K: $(length(jobs)) jobs, $(length(skip)) already done")
run_battery(jobs;out,skip)
println("done")
