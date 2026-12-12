# Free-energy (thermodynamic-integration) data for crystal-vs-fluid melting at the VBS point, at fixed beta*mu.
# Replaces the hysteresis sweep (vbs_melt.jl), whose cooling branch never crystallised.  T in |J| (1 |J| = 478 K).
#
# Per beta*mu in BMS (default -10 0 20 40 300; 300 = n_m = 0, the dimer-model limit):
#   crystal : worm (Heatbath if beta*mu <= -5), VBS start, T = 0.01 ... 0.40 |J|  (4.8 ... 191 K)   -> E_C(T), n_m, order
#   liquid  : same algorithm, :rand_dimer start,      T = 0.04 ... 10 |J|  (19 K ... 4780 K)       -> E_L(T) all the way to beta ~ 0
# plus, beta*mu independent:
#   frozen  : EtaOnly, dimers frozen in the VBS covering, T = 0.005 ... 10 |J| (log, 40 pts)       -> exact crystal reference at beta = 0
#   ref     : liquid at T = 10 |J| for beta*mu = -12:2:24, 30, 40, 60   -> n_m(beta*mu) at beta ~ 0, to carry the beta*mu = 300 anchor
#             (g_L(beta=0, 300) = ln Omega_eta + 0.4286 + 150) down to each target beta*mu by  d(g - beta*mu/2)/d(beta*mu) = -n_m/2.
# Crystal vs liquid then follow as for fm/stripe: g(T) = anchor + integral of E over beta; T_m(beta*mu) from the crossing.
# Analysis script comes after the data exist (outputs: Energy, n_monomer, sk_corr_part_K*, per task parameters kind, bm, T, Lx).
#
# Usage (from dimer-melt/ on damini):
#   ./carlo_shards.sh --count vbs_ti.jl                                    # task count (expect 262 at default settings)
#   ./carlo_shards.sh -s -n 4 vbs_ti.jl                                    # smoke test (L = 12, tiny)
#   ./carlo_shards.sh -n 54 -b --nice 5 vbs_ti.jl -o out_vbs_ti
#   ./carlo_shards.sh --status -o out_vbs_ti ; ./carlo_shards.sh --stop -o out_vbs_ti
# Env: BMS, LS (default "24"), SCALE (multiplies all sweep counts), SMOKE, SHARD/NSHARDS/OUTNAME as for ti_runs.jl.
# Tasks are sorted heaviest-first so the round-robin shard assignment balances the load.  Nothing existing is overwritten.

import Pkg
Pkg.activate(joinpath(@__DIR__, ".."); io=devnull)

envget(k, d) = get(ENV, k, d)
const SMOKE = envget("SMOKE", "0") == "1"
const SHARD = parse(Int, envget("SHARD", "1"))
const NSHARDS = parse(Int, envget("NSHARDS", "1"))
const LS = SMOKE ? [12] : parse.(Int, split(envget("LS", "24")))
const SCALE = parse(Float64, envget("SCALE", "1.0"))
const IDX = (10, 7)
const PARAMFILE = joinpath(@__DIR__, "..", "dimer-jobs", "all_params.jld2")
const BMS = SMOKE ? [-10.0, 40.0] : parse.(Float64, split(envget("BMS", "-10 0 20 40 300")))

logT(a, b, n) = exp.(range(log(a), log(b), n))
const T_CRY = SMOKE ? [0.05, 0.1] : [0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10, 0.11, 0.12, 0.14, 0.16, 0.18, 0.20, 0.25, 0.30, 0.40]
const T_LIQ = SMOKE ? [0.1, 1.0] : [0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10, 0.11, 0.12, 0.14, 0.16, 0.18, 0.20, 0.25, 0.30, 0.40, 0.6, 1.0, 2.0, 4.0, 10.0]
const T_FRZ = SMOKE ? [0.01, 1.0] : logT(0.005, 10.0, 40)
const BM_REF = SMOKE ? [-4.0, 20.0] : vcat(collect(-12.0:2.0:24.0), [30.0, 40.0, 60.0])
const T_REF = 10.0

function nsweeps(kind, T)
    SMOKE && return (2_000, 2_000)
    s, th = kind == "frozen" ? (50_000, 20_000) :
            kind == "ref" ? (50_000, 25_000) :
            kind == "crystal" ? (T < 0.04 ? (50_000, 25_000) : (100_000, 50_000)) :
            T < 0.09 ? (400_000, 200_000) : T < 0.15 ? (200_000, 100_000) : T < 1.0 ? (100_000, 50_000) : (50_000, 25_000)
    return (round(Int, SCALE * s), round(Int, SCALE * th))
end
alg(kind, bm) = kind == "frozen" ? :EtaOnly : (bm <= -5 ? :Heatbath : :Worm)

function tasklist()
    list = []
    for L in LS
        for T in T_FRZ
            s, th = nsweeps("frozen", T)
            push!(list, (; kind="frozen", bm=0.0, L, T, alg=:EtaOnly, init=:vbs, init_T=T, sweeps=s, therm=th))
        end
        for bm in BM_REF
            s, th = nsweeps("ref", T_REF)
            push!(list, (; kind="ref", bm, L, T=T_REF, alg=alg("ref", bm), init=:rand_dimer, init_T=T_REF, sweeps=s, therm=th))
        end
        for bm in BMS
            for T in T_CRY
                s, th = nsweeps("crystal", T)
                push!(list, (; kind="crystal", bm, L, T, alg=alg("crystal", bm), init=:vbs, init_T=T, sweeps=s, therm=th))
            end
            for T in T_LIQ
                s, th = nsweeps("liquid", T)
                push!(list, (; kind="liquid", bm, L, T, alg=alg("liquid", bm), init=:rand_dimer, init_T=max(T, 0.3), sweeps=s, therm=th))
            end
        end
    end
    sort!(list; by = t -> -(t.sweeps + t.therm) * t.L^2)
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
tm.binsize = SMOKE ? 100 : 500
for t in mine
    tm.point = "vbs"
    tm.kind = t.kind
    tm.bm = t.bm
    tm.wigparams = wig
    tm.algtype = t.alg
    tm.Lx = tm.Ly = t.L
    tm.T = t.T
    tm.init_T = t.init_T
    tm.init_type = t.init
    tm.fug = t.kind == "frozen" ? 1.0 : exp(min(t.bm, 300.0))
    tm.maxworms = 0
    tm.sweeps = t.sweeps
    tm.thermalization = t.therm
    task(tm)
end

outdir = joinpath(@__DIR__, envget("OUTNAME", SMOKE ? "out_vbs_ti_smoke" : "out_vbs_ti"))
mkpath(outdir)
job = JobInfo(joinpath(outdir, "vbsti-s$(SHARD)of$(NSHARDS)"), DimerMC;
    run_time = "24:00:00", checkpoint_time = "15:00", tasks = make_tasks(tm))
start(job, ARGS)
