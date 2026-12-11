# VBS-point crystal melting vs beta*mu: heating (crystal start) and cooling (rand_dimer start) T sweeps with the WORM
# algorithm at fixed beta*mu, to bracket T_m(beta*mu) by hysteresis (as melt.jl, but at finite monomer fugacity).
#
# Known brackets from the anneal rows (vbs.results.json, beta*mu-PT, L = 72): T_m = 20.1-22.9 K at beta*mu = -11.3,
# 22.9-25.8 K at -5.0; worm run at beta*mu = 33 (n_m = 0): crystal survives to > 36 K.  Here each beta*mu gets a T window
# centred on the straight-line guess through those three (K): Tguess(bm) = interp(bm, [-11.3, -5, 33], [21.5, 24.4, 37.4]),
# window +-HALF K in steps of DT K  (default +-6 K, 2 K -> 7 temperatures).  Starts: :vbs at T, :rand_dimer annealed from the top of the window.
#
# Usage (from dimer-melt/):
#   ./carlo_shards.sh -s -n 1 vbs_melt.jl                                           # smoke (L = 12, tiny), prints ms/sweep
#   ./carlo_shards.sh -n 54 -b --nice 5 vbs_melt.jl -o out_vbs_melt                  # the real thing (see walltime below)
#   ./carlo_shards.sh --status -o out_vbs_melt ;  ./carlo_shards.sh --stop -o out_vbs_melt
# Env (defaults):
#   BMS "-10 -5 0 10 40"      beta*mu values (fug = exp(beta*mu))
#   HALF 6, DT 2              T window half-width and step, K
#   LS "24 48"                sizes;  SW24/TH24 150000/75000,  SW48/TH48 60000/40000   (sweeps / thermalization)
#   SCALE 1.0                 multiplies all sweep counts (rescale after the smoke test)
#   ALG Worm, SMOKE, SHARD/NSHARDS/OUTNAME as for melt.jl.  Nothing existing is overwritten: new output dir, new file.
# Output: <out>/vbsmelt-s<i>of<n>.results.json per shard (parameters carry point, bm, init_type, T, Lx).
# Analysis: python3 ../analysis/analyze_vbs_melt.py out_vbs_melt

import Pkg
Pkg.activate(joinpath(@__DIR__, ".."); io=devnull)

envget(k, d) = get(ENV, k, d)
const SMOKE = envget("SMOKE", "0") == "1"
const SHARD = parse(Int, envget("SHARD", "1"))
const NSHARDS = parse(Int, envget("NSHARDS", "1"))
const ALG = Symbol(envget("ALG", "Worm"))
const KPERJ = 478.0
const IDX = (10, 7)
const PARAMFILE = joinpath(@__DIR__, "..", "dimer-jobs", "all_params.jld2")
const BMS = SMOKE ? [-5.0, 10.0] : parse.(Float64, split(envget("BMS", "-10 -5 0 10 40")))
const HALF = parse(Float64, envget("HALF", "6")); const DT = parse(Float64, envget("DT", "2"))
const LS = SMOKE ? [12] : parse.(Int, split(envget("LS", "24 48")))
const SCALE = parse(Float64, envget("SCALE", "1.0"))
sweeps(L) = SMOKE ? (2_000, 2_000) :
    (round(Int, SCALE * parse(Int, envget("SW$L", L <= 24 ? "150000" : "60000"))),
     round(Int, SCALE * parse(Int, envget("TH$L", L <= 24 ? "75000" : "40000"))))

function interp(x, xs, ys)
    x <= xs[1] && return ys[1]
    for i in 1:length(xs)-1
        x <= xs[i+1] && return ys[i] + (x - xs[i]) * (ys[i+1] - ys[i]) / (xs[i+1] - xs[i])
    end
    return ys[end]
end
Tguess(bm) = interp(bm, [-11.3, -5.0, 33.0], [21.5, 24.4, 37.4])
twin(bm) = SMOKE ? [Tguess(bm) - 2, Tguess(bm) + 2] : [Tguess(bm) + d for d in -HALF:DT:HALF]

function tasklist()
    list = []
    for bm in BMS, L in LS
        Ts = twin(bm); Ttop = maximum(Ts)
        for T in Ts, init in (:vbs, :rand_dimer)
            push!(list, (; bm, L, T=T / KPERJ, init, init_T = init == :vbs ? T / KPERJ : Ttop / KPERJ))
        end
    end
    return list
end
const ALL = tasklist()
if get(ARGS, 1, "") == "count"
    println(length(ALL)); exit(0)
end

using Carlo
using Carlo.JobTools
using JLD2
using WignerMolecule

mine = [t for (k, t) in enumerate(ALL) if (k - 1) % NSHARDS == SHARD - 1]
isempty(mine) && (println("shard $SHARD/$NSHARDS has no tasks"); exit(0))
wig = WignerParams(PARAMFILE, IDX...)

tm = TaskMaker()
tm.algtype = ALG
tm.binsize = SMOKE ? 100 : 500
for t in mine
    tm.point = "vbs"
    tm.bm = t.bm
    tm.wigparams = wig
    tm.Lx = tm.Ly = t.L
    tm.T = t.T
    tm.init_T = t.init_T
    tm.init_type = t.init
    tm.fug = exp(min(t.bm, 300.0))
    tm.sweeps, tm.thermalization = sweeps(t.L)
    task(tm)
end

outdir = joinpath(@__DIR__, envget("OUTNAME", SMOKE ? "out_vbs_melt_smoke" : "out_vbs_melt"))
mkpath(outdir)
job = JobInfo(joinpath(outdir, "vbsmelt-s$(SHARD)of$(NSHARDS)"), DimerMC;
    run_time = "24:00:00", checkpoint_time = "15:00", tasks = make_tasks(tm))
start(job, ARGS)
