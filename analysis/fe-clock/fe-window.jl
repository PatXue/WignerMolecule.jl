# DRAFT job for the FE "emergent U(1) window" test.  Move to eta-jobs/ to run.
#
# Requires two extra observables in src/EtaMC/common.jl, Carlo.measure!,
# right after mag_v is computed:
#
#     mp = complex(real(mag_v[1]), real(mag_v[2]))      # eta^+ uniform
#     measure!(ctx, :clock6, real(mp^6) / abs(mp)^6)    # <cos 6 theta_m>
#     measure!(ctx, :clock6w, real(mp^6))               # <|m|^6 cos 6 theta_m>
#
# Cuts (Jz = 0.4):  J+ = 0    exact U(1) reference (h6 = 0 identically)
#                   J+ = 0.35 FE survives to T ~ 1, eta(T=1) ~ 0.2 at L<=84
#                   J+ = 0.7  FE window at lower T
# PT over 24 temperatures spanning ordered -> critical -> paramagnet, so the
# hot replicas also randomize the global angle theta_m.
# Sweeps scale as L^2 (assumes local-update z = 2 for the angle/m^2 modes,
# tau(84) ~ 1500 sweeps from jp9; ~200 tau of measurement at every L).

import Pkg
Pkg.activate("..")

using Carlo
using Carlo.JobTools
using WignerMolecule

tm = TaskMaker()
jobname = "fe-window"
tm.B = 0.001
tm.binsize = 1000

n = 24
Jz = 0.4
cuts = [(0.0, range(0.7, 1.3, n)), (0.35, range(0.7, 1.3, n)), (0.7, range(0.4, 1.0, n))]
Ls = [32, 48, 64, 96, 128, 192]
meas(L) = max(100_000, 10_000 * ceil(Int, 200 * 1500 * (L / 84)^2 / 10_000))

for ((Jp, Ts), L) in Iterators.product(cuts, Ls)
    tm.init_type = :rand
    tm.parallel_tempering = (mc = EtaMC, parameter = :T, values = Ts, interval = 1)
    tm.wigparams = EtaParams(Jz, Jp)
    tm.Lx = tm.Ly = L
    tm.Jz = Jz
    tm.Jp = Jp
    tm.sweeps = meas(L)
    tm.thermalization = max(100_000, tm.sweeps ÷ 4)
    tm.init_T = maximum(Ts)
    task(tm)
end

job = JobInfo("$jobname", ParallelTemperingMC;
    run_time = "24:00:00",
    checkpoint_time = "30:00",
    tasks = make_tasks(tm),
    ranks_per_run = n,
)
start(job, ARGS)
