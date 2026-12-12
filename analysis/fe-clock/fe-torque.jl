# Clock-torque scan for a finite BKT window in the FE phase.
# Needs apply_torque_patch.sh applied to src/.  Copy into eta-jobs/ and run from there:
#   mpirun -n 54 julia fe-torque.jl run        (smoke test:  FE_TORQUE_SMOKE=1 mpirun -n 24 julia fe-torque.jl run)
#
# Each task starts from a uniform FE state at angle theta0 and measures the torque
# tau = dH/dalpha together with theta_m.  Pooling the 12 starting angles (6 theta0 steps
# of pi/6, i.e. covering a full period of cos 6theta) gives F(theta) = -V6(L) cos 6theta + ...
# and the RG prediction is V6/T ~ L^(2 - 18 eta).
#
# Cost model (assumed 6e-7 s/site/step incl. lite measurement, i.e. 2.25e-7 sweep on Patrick's
# machine x ~1.7 for measurement + hyperthreading; CHECK with the smoke test):
#   L   meas sweeps  therm   per task
#   32     30k        7.5k    0.6 min
#   48     30k        7.5k    1.3 min
#   64     53k       13k      4.1 min
#   96    120k       30k     21 min
#   128   213k       53k     44 min
#   4 points x 12 angles: 48 core-h -> ~55 min on 54 ranks (largest tasks listed first).
# run_time is capped at 1 h; if it stops early, `julia fe-torque.jl merge` gives usable partial results.

import Pkg
Pkg.activate("..")

using Carlo
using Carlo.JobTools
using WignerMolecule

smoke = get(ENV, "FE_TORQUE_SMOKE", "0") == "1"

tm = TaskMaker()
jobname = smoke ? "fe-torque-smoke" : "fe-torque"
tm.B = 0.001
tm.lite_measure = true
tm.init_type = :fe
tm.annealT = 0.0          # init_T defaults to T: no annealing
tm.binsize = 250

# (T/|J|, Jz, J+); Jz values are on the full-diagram grid range(0, 2, 20)
points = smoke ? [(0.5, 8/19, 0.35), (1.0, 8/19, 0.35)] : [
    (0.5,  8/19, 0.35),   # eta_eff 0.062 at L<=84: expect y6 > 0 (Z6 relevant)
    (0.75, 8/19, 0.35),   # new T, eta ~ 0.11-0.13 by interpolation: the fence
    (1.0,  8/19, 0.35),   # eta_eff 0.20: expect y6 < 0 (window candidate)
    (0.5,  6/19, 0.9),    # eta_eff ~ 1/9 within 2 sigma; large J+, near stripe boundary
]
Ls = smoke ? [48] : [128, 96, 64, 48, 32]       # largest first so they start first
nθ = 12
θ0s = [π/2 + k * π/(3nθ) for k in 0:nθ-1]       # spans pi/3: one full period of cos 6theta

msweeps(L) = smoke ? 20_000 : 1000 * round(Int, 30 * max(1.0, (L / 48)^2))

for L in Ls, (T, Jz, Jp) in points, θ0 in θ0s
    tm.T = T
    tm.Jz = Jz
    tm.Jp = Jp
    tm.wigparams = EtaParams(Jz, Jp)
    tm.Lx = tm.Ly = L
    tm.init_theta = θ0
    tm.sweeps = msweeps(L)
    tm.thermalization = tm.sweeps ÷ 4
    task(tm)
end

job = JobInfo(jobname, EtaMC;
    run_time = smoke ? "00:15:00" : "01:00:00",
    checkpoint_time = "10:00",
    tasks = make_tasks(tm),
)
start(job, ARGS)
