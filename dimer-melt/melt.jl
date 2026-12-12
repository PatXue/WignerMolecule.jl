# Melting of the dimer crystal on the fully packed (dimer-rich) side.
#
# Question: at the FM and stripe points, is the dimer-rich side at low T a
# VBS-like crystal (the *-eta runs say VBS is lower in energy than the liquid
# the anneals find), and where does it melt?  VBS and AFM-FE points are
# included as controls: their crystals (VBS, zigzag) are known to melt at
# ~23-26 K and ~23-27 K in vbs.results.json / afm-fe-zigzag.results.json.
#
# For every point and T, two runs at fixed, very large fugacity (n_m ~ 0):
#   crystal start (:vbs or :zigzag), init_T = T       -> "heating" branch
#   :rand_dimer start, annealed down from init_T = TMAX -> "cooling" branch
# Where both branches agree the result is equilibrated; where they disagree,
# the melting temperature is bracketed by the hysteresis window.
#
# Same Carlo DimerMC / Heatbath moves as Patrick's dimer-jobs/*.jl.
# Nothing in src/ or dimer-jobs/ is touched; output goes to dimer-melt/out/.
#
# Usage (from dimer-melt/):
#   julia melt.jl run        run this shard's tasks (resumes if interrupted)
#   julia melt.jl merge      write results.json from whatever has run so far
#   julia melt.jl status     progress of this shard
#   julia melt.jl count      print the total number of tasks (no Carlo call)
# Env:
#   SHARD, NSHARDS   this process runs tasks k with (k-1) % NSHARDS == SHARD-1
#   POINTS           subset of "fm stripe vbs afmfe" (default: all four)
#   LS               lattice sizes, default "48" (e.g. "48 72" for a size check)
#   QUICK=1          50k+50k sweeps instead of 100k+100k
#   SMOKE=1          L=12, 2 temperatures per point, 2k+2k sweeps (pipeline test)
#   ALG              DimerMC algtype, default Heatbath (Worm also exists in src/)
#   SWEEPS, THERM    override sweep counts
#   OUTNAME          output folder (default out, or out_smoke with SMOKE=1);
#                    use a different one per configuration

import Pkg
Pkg.activate(joinpath(@__DIR__, ".."); io=devnull)

envget(k, d) = get(ENV, k, d)
const SMOKE = envget("SMOKE", "0") == "1"
const QUICK = envget("QUICK", "0") == "1"
const SHARD = parse(Int, envget("SHARD", "1"))
const NSHARDS = parse(Int, envget("NSHARDS", "1"))
const LS = SMOKE ? [12] : parse.(Int, split(envget("LS", "48")))
const WANT = split(envget("POINTS", "fm stripe vbs afmfe"))
const ALG = Symbol(envget("ALG", "Heatbath"))
const PARAMFILE = joinpath(@__DIR__, "..", "dimer-jobs", "all_params.jld2")

# (e_r, a_M) indices as in dimer-jobs/*.jl.  T grids in units of |J| of that point;
# Kelvin per unit: fm 114.4, stripe 436, vbs 478, afmfe 383.
const POINTS = [
    (name="fm",     idx=(5, 9),   crystal=:vbs,    Ts=0.005:0.005:0.12),   # 0.6-13.7 K
    (name="stripe", idx=(5, 6),   crystal=:vbs,    Ts=0.005:0.0025:0.06),  # 2.2-26 K
    (name="vbs",    idx=(10, 7),  crystal=:vbs,    Ts=0.03:0.005:0.075),   # 14-36 K, control
    (name="afmfe",  idx=(11, 10), crystal=:zigzag, Ts=0.04:0.005:0.085),   # 15-33 K, control
]

# Fugacity e^{βμ} with βμ = min(2.5/T, 300): deep on the dimer side at every T
# here.  From the TI, βμ_c ≈ 2Δe/T + O(ln T) with 2Δe ≤ 0.75 at these points
# (lowest-T worst case, stripe at T = 0.005: βμ_c ≈ 145 vs 300 here), and
# βμ_c < 10 for T >= 0.05.  The cap keeps metropolisacc's fug*exp(-ΔE/T)
# (src/sweep.jl) from overflowing to Inf on dimer dissolutions.
fugacity(T) = exp(min(2.5 / T, 300.0))

function tasklist()
    list = []
    for p in POINTS
        p.name in WANT || continue
        Ts = SMOKE ? [first(p.Ts), last(p.Ts)] : collect(p.Ts)
        Tmax = maximum(p.Ts)
        for L in LS, T in Ts, init in (p.crystal, :rand_dimer)
            init_T = init == :rand_dimer ? max(Tmax, T) : T
            push!(list, (; point=p.name, idx=p.idx, L, T, init, init_T))
        end
    end
    return list
end

const ALL = tasklist()

if get(ARGS, 1, "") == "count"
    println(length(ALL))
    exit(0)
end

using Carlo
using Carlo.JobTools
using JLD2
using WignerMolecule

mine = [t for (k, t) in enumerate(ALL) if (k - 1) % NSHARDS == SHARD - 1]
isempty(mine) && (println("shard $SHARD/$NSHARDS has no tasks"); exit(0))

wig = Dict(p.name => WignerParams(PARAMFILE, p.idx...) for p in POINTS if p.name in WANT)

tm = TaskMaker()
tm.algtype = ALG
tm.sweeps = parse(Int, envget("SWEEPS", string(SMOKE ? 2_000 : QUICK ? 50_000 : 100_000)))
tm.thermalization = parse(Int, envget("THERM", string(SMOKE ? 2_000 : QUICK ? 50_000 : 100_000)))
tm.binsize = SMOKE ? 100 : 500
for t in mine
    tm.point = t.point            # carried into results.json parameters
    tm.wigparams = wig[t.point]
    tm.Lx = tm.Ly = t.L
    tm.T = t.T
    tm.init_T = t.init_T
    tm.init_type = t.init
    tm.fug = fugacity(t.T)
    task(tm)
end

outdir = joinpath(@__DIR__, envget("OUTNAME", SMOKE ? "out_smoke" : "out"))
mkpath(outdir)
tag = (SMOKE ? "smoke-" : QUICK ? "quick-" : "") * "s$(SHARD)of$(NSHARDS)"
job = JobInfo(joinpath(outdir, "melt-$tag"), DimerMC;
    run_time = "24:00:00",
    checkpoint_time = "15:00",
    tasks = make_tasks(tm),
)
start(job, ARGS)
