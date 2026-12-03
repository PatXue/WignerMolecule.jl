import Pkg
Pkg.activate("..")

using Carlo
using Carlo.JobTools
using WignerMolecule

tm = TaskMaker()
jobname = "jp9-crit"
tm.sweeps = 100000
tm.thermalization = 100000
tm.binsize = 1000
tm.B = 0.001

n = 20
Ls = [36, 48, 60, 84]
Jzs = [0.75, 0.925, 0.95, 1.05, 1.2, 1.5]
Tss = [
    range(0.45, 0.7, n), range(0.6, 0.8, n),
    range(0.7, 0.9, n), range(0.95, 1.15, n),
    range(1.25, 1.45, n), range(1.5, 2.0, n),
]
for ((Jz, Ts), L) in Iterators.product(Iterators.zip(Jzs, Tss), Ls)
    tm.init_type = (Jz > 1) ? :fm : :fe
    tm.parallel_tempering = (
        mc = EtaMC,
        parameter = :T,
        values = Ts,
        interval = 1
    )

    tm.wigparams = EtaParams(Jz, 0.9)
    tm.Lx = tm.Ly = L
    tm.Jz = Jz
    tm.init_T = maximum(Ts)
    task(tm)
end

job = JobInfo("$jobname", ParallelTemperingMC;
    run_time = "24:00:00",
    checkpoint_time = "30:00",
    tasks = make_tasks(tm),
    ranks_per_run = n
)
start(job, ARGS)
