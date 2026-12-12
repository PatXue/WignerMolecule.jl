# Reference runs for the crystal / liquid free-energy comparison at full packing.
#
#   frozen : dimers frozen in the VBS covering, η moves only (algtype EtaOnly,
#            init_type :vbs).  beta*f(beta=0) = -ln Ω_η exactly (no dimer entropy).
#            Integrate E from T = ∞ down to T0, where it must match the worm crystal
#            branch (dimer defects negligible), then continue with the worm crystal data.
#   liquid : worm moves at βμ = 300 (n_m = 0), VBS start annealed down from init_T = 1,
#            T from 0.09 (just above melting at the FM point) to 10 |J|.
#            beta*f(0) = -s_dimer - ln Ω_η,  s_dimer ≈ 0.4286 (triangular dimer model).
# Ω_η cancels between the two.  Analysis: ti_free_energy.py (to come).
#
# Usage (from dimer-melt/):  ./carlo_shards.sh -s -n 4 ti_runs.jl POINT=fm
#                            ./carlo_shards.sh -n 54 -b ti_runs.jl POINT=fm -o out_ti_fm
# Env: POINT (default fm), LS (default "24 48"), TLIQ ("0.09 10.0 30"), TLIQ_EXTRA, LONGSWEEPS, TLONG, MAXWORMS, TFROZ, GRID_STRIDE, GRID_OFFSET, SHARD/NSHARDS as for melt.jl, SMOKE=1.

import Pkg
Pkg.activate(joinpath(@__DIR__, ".."); io=devnull)

envget(k, d) = get(ENV, k, d)
const SMOKE = envget("SMOKE", "0") == "1"
const SHARD = parse(Int, envget("SHARD", "1"))
const NSHARDS = parse(Int, envget("NSHARDS", "1"))
const LS = SMOKE ? [12] : parse.(Int, split(envget("LS", "24 48")))
const POINT = envget("POINT", "fm")
const IDX = Dict("fm" => (5, 9), "stripe" => (5, 6), "vbs" => (10, 7), "afmfe" => (11, 10))
const PARAMFILE = joinpath(@__DIR__, "..", "dimer-jobs", "all_params.jld2")

logT(a, b, n) = exp.(range(log(a), log(b), n))
# Log grids can be thinned for a quick first pass and filled in later without duplicates:
#   GRID_STRIDE=3 GRID_OFFSET=0  -> points 1,4,7,...   later GRID_OFFSET=1 and =2 fill in the rest.
# TFROZ="Tmin Tmax n" sets the frozen-crystal grid (default 0.005 10 40).
const STRIDE = parse(Int, envget("GRID_STRIDE", "1"))
const OFFSET = parse(Int, envget("GRID_OFFSET", "0"))
thin(v) = v[1+OFFSET:STRIDE:end]
const TFROZ = parse.(Float64, split(envget("TFROZ", "0.005 10.0 40")))
const T_FROZEN = SMOKE ? [0.01, 1.0] : thin(logT(TFROZ[1], TFROZ[2], Int(TFROZ[3])))
# TLIQ="Tmin Tmax n" in |J| (default fm: 0.09 = 10.3 K, just above the melting window)
const TLIQ = parse.(Float64, split(envget("TLIQ", "0.09 10.0 30")))
const T_LIQUID = SMOKE ? [0.1, 1.0] : thin(logT(TLIQ[1], TLIQ[2], Int(TLIQ[3])))
# Supercooled-liquid points inside the melting window (fm: 0.07-0.085 |J| = 8.0-9.7 K).
# worm_diag: the dimer covering decorrelates in ~3000-5000 sweeps there, so these get
# LONGSWEEPS (default 400k, thermalization half that) instead of 100k.
const TLIQ_EXTRA = SMOKE ? Float64[] : parse.(Float64, split(envget("TLIQ_EXTRA", "0.07 0.075 0.08 0.085")))
const LONGSWEEPS = parse(Int, envget("LONGSWEEPS", "400000"))
# MAXWORMS: worm cap per sweep for the liquid runs (0 = code default, Lx; "N" = L^2)
const MAXWORMS = envget("MAXWORMS", "0")
const TLONG = parse(Float64, envget("TLONG", "0.1"))   # below this: long runs

function tasklist()
    list = []
    for L in LS
        for T in T_FROZEN
            push!(list, (; kind="frozen", L, T, alg=:EtaOnly, init=:vbs, init_T=T, fug=1.0,
                          sweeps=50_000, therm=20_000))
        end
        for T in sort(unique(vcat(T_LIQUID, TLIQ_EXTRA)))
            long = T < TLONG
            push!(list, (; kind="liquid", L, T, alg=:Worm, init=:vbs, init_T=max(T, 1.0),
                          fug=exp(300.0), sweeps=long ? LONGSWEEPS : 100_000,
                          therm=long ? LONGSWEEPS ÷ 2 : 50_000))
        end
    end
    SMOKE && (list = [merge(t, (; sweeps=2_000, therm=2_000)) for t in list])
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
wig = WignerParams(PARAMFILE, IDX[POINT]...)

tm = TaskMaker()
tm.binsize = SMOKE ? 100 : 500
for t in mine
    tm.point = POINT
    tm.kind = t.kind
    tm.wigparams = wig
    tm.algtype = t.alg
    tm.Lx = tm.Ly = t.L
    tm.T = t.T
    tm.init_T = t.init_T
    tm.init_type = t.init
    tm.fug = t.fug
    mw = MAXWORMS == "N" ? t.L^2 : parse(Int, MAXWORMS)
    tm.maxworms = t.kind == "liquid" ? mw : 0     # 0 = original cap
    tm.sweeps = t.sweeps
    tm.thermalization = t.therm
    task(tm)
end

outdir = joinpath(@__DIR__, envget("OUTNAME", SMOKE ? "out_ti_smoke" : "out_ti"))
mkpath(outdir)
job = JobInfo(joinpath(outdir, "ti-$(POINT)-s$(SHARD)of$(NSHARDS)"), DimerMC;
    run_time = "24:00:00", checkpoint_time = "15:00", tasks = make_tasks(tm))
start(job, ARGS)
