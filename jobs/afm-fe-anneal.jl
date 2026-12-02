import Pkg
Pkg.activate("..")

using Carlo
using Carlo.JobTools
using JLD2
using JSON
using LinearAlgebra
using WignerMolecule

tm = TaskMaker()
jobname = "afm-fe-anneal"
tm.init_type = :afm_fe
tm.algtype = :Heatbath
tm.sweeps = 50000
tm.thermalization = 50000
tm.binsize = 500

raw_params = load_object("all_params.jld2")[(45, 11, 20, 10)]
norm_params = raw_params ./ norm(raw_params)
tm.wigparams = WignerParams(norm_params...)
Ts = range(0.005, 0.06, 15)
Ls = [48, 72, 96, 120]
for (T, L) in Iterators.product(Ts, Ls)
    tm.init_T = 0.05
    tm.Lx = tm.Ly = L
    tm.T = T
    task(tm)
end

job = JobInfo("$jobname", WignerMC;
    run_time = "24:00:00",
    checkpoint_time = "30:00",
    tasks = make_tasks(tm),
)
start(job, ARGS)