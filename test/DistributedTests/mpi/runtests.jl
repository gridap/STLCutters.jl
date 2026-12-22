module MPITests

using MPI
using Test

#Sysimage
sysimage=nothing
if length(ARGS)==1
   @assert isfile(ARGS[1]) "$(ARGS[1]) must be a valid Julia sysimage file"
   sysimage=ARGS[1]
end

mpidir = @__DIR__

# The MPI processes run in the environment of the tests (not the package's own): it has
# the test-only dependencies (MPI).
project = Base.active_project()

function run_driver(procs,file,sysimage)
  mpiexec() do cmd
    if sysimage!=nothing
       extra_args="-J$(sysimage)"
       run(`$cmd -n $procs $(Base.julia_cmd()) $(extra_args) --project=$project $(joinpath(mpidir,file))`)
    else
       run(`$cmd -n $procs $(Base.julia_cmd()) --project=$project $(joinpath(mpidir,file))`)
    end
    @test true
  end
end

run_driver(8,"runtests_body.jl",sysimage)
run_driver(1,"runtests_body.jl",sysimage) # Check that the degenerated case works

end # module
