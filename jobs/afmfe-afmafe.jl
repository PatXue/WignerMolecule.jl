import Pkg
Pkg.activate("..")

using Carlo
using Carlo.JobTools
using JLD2
using JSON
using LinearAlgebra
using WignerMolecule

tm = TaskMaker()
jobname = "afmfe-afmafe"
tm.algtype = :Heatbath
tm.meastype = :ScalarOnly
tm.init_type = :rand
tm.init_T = 0.06
tm.sweeps = 200000
tm.thermalization = 200000
tm.binsize = 10

allparams = load_object("params_interpolated_quarter.jld2")
Ls = [96]
Ts = [0.02]
ams = range(7.3, 7.7, 20)
for (am, T, L) in Iterators.product(ams, Ts, Ls)
    tm.corr_rad = 2
    tm.Lx = tm.Ly = L
    tm.am = am
    if floor(am) == am
        raw = allparams[(am, 10)]
    else
        raw = (ceil(am)-am) * allparams[(floor(am), 10)] + (am-floor(am)) * allparams[(ceil(am), 10)]
    end
    tm.wigparams = WignerParams(raw / norm(raw)...)
    tm.T = T
    task(tm)
end

job = JobInfo("$jobname", WignerMC;
    run_time = "24:00:00",
    checkpoint_time = "30:00",
    tasks = make_tasks(tm),
)
start(job, ARGS)