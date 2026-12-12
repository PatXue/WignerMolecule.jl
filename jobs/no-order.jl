import Pkg
Pkg.activate("..")

using Carlo
using Carlo.JobTools
using JLD2
using JSON
using LinearAlgebra
using WignerMolecule

tm = TaskMaker()
jobname = "no-order"
tm.algtype = :Cluster
tm.init_type = :rand
tm.corr_rad = 2
tm.sweeps = 100000
tm.thermalization = 100000
tm.binsize = 500

tm.wigparams = WignerParams("all_params.jld2", 10, 5)
Ts = range(0.01, 0.05, 10)
Ls = [96]
for L in Ls
    tm.Lx = tm.Ly = L
    for T in Ts
        tm.init_T = 0.05
        tm.T = T
        task(tm)
    end
end

job = JobInfo(jobname, WignerMC;
    run_time = "24:00:00",
    checkpoint_time = "30:00",
    tasks = make_tasks(tm),
)
start(job, ARGS)