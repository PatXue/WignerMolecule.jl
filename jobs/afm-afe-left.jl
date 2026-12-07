import Pkg
Pkg.activate("..")

using Carlo
using Carlo.JobTools
using JLD2
using JSON
using LinearAlgebra
using WignerMolecule

tm = TaskMaker()
jobname = "afm-afe-left"
tm.algtype = :Heatbath
tm.init_type = :afm_afe
tm.sweeps = 75000
tm.thermalization = 75000
tm.binsize = 250

raw_params = load_object("all_params.jld2")[(45, 11, 20, 7)]
norm_params = raw_params ./ norm(raw_params)
tm.wigparams = WignerParams(norm_params...)
Ts = range(0.033, 0.037, 20)
Ls = [240]
for L in Ls
    tm.Lx = tm.Ly = L
    for T in Ts
        tm.T = T
        tm.init_T = 0.036
        task(tm)
    end
end

job = JobInfo(jobname, WignerMC;
    run_time = "24:00:00",
    checkpoint_time = "30:00",
    tasks = make_tasks(tm),
)
start(job, ARGS)