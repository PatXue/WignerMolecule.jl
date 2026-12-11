# slab.jl — direct crystal / liquid coexistence test of the melting point at full packing.
#
# Box LX x LY (periodic).  Columns x = 1..LX/2 start as the VBS crystal (Patrick's init_vbs_s!/
# init_vbs_eta!), columns LX/2+1..LX start as a T = infinity liquid: the dimer covering there is
# randomized by energy-free loop (worm) updates confined to those columns, and eta is randomized.
# Dimers that straddle the two cuts are left as they are.  Then the whole box is run at T with the
# same moves as Carlo's DimerMC{:Worm} sweep after thermalization (sweep_dimer! + WORMS worms +
# sweep_monomer! + sweep_eta!), at beta*mu = 300 (n_m = 0).  The two interfaces are lines of
# constant x, each LY long.  Above T_m the crystal half should shrink, below it should grow.
#
# Observable (written every EVERY sweeps to a CSV trace):  energy per site E, and for every column x
# the fraction q_x of its sites whose dimer partner is the same as in the starting VBS covering.
# q ~ 1 in the crystal, ~ 0.1-0.2 in the liquid; the analysis turns q_x into the crystal fraction.
# Growth from the existing crystal is in registry with it, so q sees it; a new crystal nucleating
# out of registry in the liquid half would NOT show up in q (it would show in E).
#
# Not a Carlo job, but it follows the carlo_shards.sh contract, so:
#   ./carlo_shards.sh -s -n 1 slab.jl                          # smoke (24x12, 2000 sweeps), ~1 min
#   ./carlo_shards.sh -n 14 -b --nice 5 slab.jl -o out_slab    # 7 T x 2 seeds
#   ./carlo_shards.sh --status -o out_slab
# Interrupted?  Re-run the same command (same -n): each task resumes from its .state.jld2 file.
# Analysis (on the Mac, after pulling):  python3 ../analysis/analyze_slab.py out_slab
#
# Env: POINT (fm), LX (96), LY (32), TS (|J|, default 0.0300 0.0357 0.0400 0.0450 0.0500 0.0550
#      0.0600 = 3.43 4.08 4.57 5.15 5.72 6.29 6.86 K at fm), SEEDS ("1 2"), NSWEEPS (2000000),
#      EVERY (1000), WORMS (default LX*LY/48: same worms per site as Carlo's cap at L = 48),
#      INF_WORMS (20000 loop updates to melt the liquid half), SAVE_MIN (20, minutes between
#      state saves), SHARD/NSHARDS/OUTNAME/SMOKE as for the other jobs.

import Pkg
Pkg.activate(joinpath(@__DIR__, ".."); io=devnull)

envget(k, d) = get(ENV, k, d)
const SMOKE = envget("SMOKE", "0") == "1"
const SHARD = parse(Int, envget("SHARD", "1"))
const NSHARDS = parse(Int, envget("NSHARDS", "1"))
const POINT = envget("POINT", "fm")
const IDX = Dict("fm" => (5, 9), "stripe" => (5, 6), "vbs" => (10, 7), "afmfe" => (11, 10))
const KPERJ = Dict("fm" => 114.37, "stripe" => 436.0, "vbs" => 478.0, "afmfe" => 383.0)
const PARAMFILE = joinpath(@__DIR__, "..", "dimer-jobs", "all_params.jld2")
const LX = SMOKE ? 24 : parse(Int, envget("LX", "96"))
const LY = SMOKE ? 12 : parse(Int, envget("LY", "32"))
const TS = SMOKE ? [0.05] :
    parse.(Float64, split(envget("TS", "0.0300 0.0357 0.0400 0.0450 0.0500 0.0550 0.0600")))
const SEEDS = SMOKE ? [1] : parse.(Int, split(envget("SEEDS", "1 2")))
const NSWEEPS = SMOKE ? 2000 : parse(Int, envget("NSWEEPS", "2000000"))
const EVERY = SMOKE ? 100 : parse(Int, envget("EVERY", "1000"))
const WORMS = parse(Int, envget("WORMS", string(cld(LX * LY, 48))))
const INF_WORMS = SMOKE ? 2000 : parse(Int, envget("INF_WORMS", "20000"))
const SAVE_MIN = parse(Float64, envget("SAVE_MIN", "20"))

(LX % 4 == 0 && LY % 4 == 0) || error("LX and LY must be multiples of 4 (VBS unit cell)")

const ALL = [(; T, seed) for T in TS for seed in SEEDS]
if get(ARGS, 1, "") == "count"
    println(length(ALL)); exit(0)
end
if get(ARGS, 1, "") == "merge"
    println("slab.jl: nothing to merge, the traces are written while the runs go"); exit(0)
end

using WignerMolecule
using WignerMolecule: worm_dimer!, worm_mono!, sweep_dimer!, sweep_monomer!, sweep_η!,
    init_vbs_s!, init_vbs_eta!, mod_equiv, ismonomer, disps
using JLD2, Printf, Random, StaticArrays

const WIG = WignerParams(PARAMFILE, IDX[POINT]...)
const N = LX * LY
const TK = KPERJ[POINT]
wrap(p) = SVector(mod1(p[1], LX), mod1(p[2], LY))
inliquid(p) = wrap(p)[1] > LX ÷ 2

function new_crystal(T)
    mc = DimerMC(; T, init_T=T, wigparams=WIG, fug=exp(300.0), Lx=LX, Ly=LY, algtype=:Worm)
    empty!(mc.monomers)
    init_vbs_s!(mc)
    init_vbs_eta!(mc)
    validate_mc(mc)
    return mc
end

"""Randomize the covering in the liquid columns with energy-free loop updates confined to them
(same head/partner bookkeeping as worm_dimer!), then randomize eta there."""
function melt_half!(mc, rng)
    mobile = falses(LX, LY)
    for x in 1:LX, y in 1:LY
        mobile[x, y] = inliquid(SVector(x, y)) && inliquid(mc.spins[x, y])
    end
    sites = SVector{2,Int}[]
    for x in 1:LX, y in 1:LY
        mobile[x, y] && push!(sites, SVector(x, y))
    end
    ismobile(p) = (q = wrap(p); mobile[q[1], q[2]])
    for _ in 1:INF_WORMS
        pos = rand(rng, sites)
        posf = mc.spins[pos...]
        while true
            posj = pos + rand(rng, disps)
            while !ismobile(posj)
                posj = pos + rand(rng, disps)
            end
            mc.spins[pos...] = posj
            if mod_equiv(posj, posf, mc)          # loop closed
                mc.spins[posj...] = pos
                break
            end
            nxt = mc.spins[posj...]               # posj's old partner becomes the new head
            mc.spins[posj...] = pos
            pos = nxt
        end
    end
    for p in sites
        mc.ηs[p...] = rand(rng, SpinVector)
    end
    validate_mc(mc)
    return length(sites)
end

function dosweep!(mc, T, rng)
    sweep_dimer!(mc, T, rng)
    for _ in 1:WORMS
        pos = SVector(rand(rng, 1:LX), rand(rng, 1:LY))
        if ismonomer(pos, mc)
            worm_mono!(mc, pos, T, rng)
        else
            worm_dimer!(mc, pos, T, rng)
        end
    end
    sweep_monomer!(mc, T, rng)
    sweep_η!(mc, T, rng)
end

function write_row(io, sweep, mc, ref)
    q = zeros(LX)
    for x in 1:LX, y in 1:LY
        q[x] += wrap(mc.spins[x, y]) == ref[x, y]
    end
    q ./= LY
    E = total_energy(mc) / N
    println(io, sweep, ",", @sprintf("%.6f", E), ",", @sprintf("%.5f", sum(q) / LX), ",",
            join((@sprintf("%.4f", v) for v in q), ","))
end

function savestate(path, mc, sweep)
    tmp = path * ".tmp"
    jldsave(tmp; spins=Matrix(mc.spins), etas=Matrix(mc.ηs), sweep)
    mv(tmp, path; force=true)
end

function run_task(t, outdir)
    tag = @sprintf("slab-%s-T%.4f-L%dx%d-seed%d", POINT, t.T, LX, LY, t.seed)
    trace = joinpath(outdir, tag * ".csv")
    state = joinpath(outdir, tag * ".state.jld2")
    mc = new_crystal(t.T)
    ref = [wrap(mc.spins[x, y]) for x in 1:LX, y in 1:LY]
    start = 0
    if isfile(state)
        s = load(state)
        start = s["sweep"]
        if start >= NSWEEPS
            println("$tag: already done ($start sweeps)"); return
        end
        mc.spins .= s["spins"]
        mc.ηs .= s["etas"]
        validate_mc(mc)
        # drop trace rows written after the last saved state
        keep = filter(l -> startswith(l, "#") || startswith(l, "sweep") ||
                           parse(Int, split(l, ",")[1]) <= start, readlines(trace))
        open(io -> foreach(l -> println(io, l), keep), trace, "w")
        rng = Xoshiro(hash((t.seed, t.T, start)))
        println("$tag: resuming at sweep $start")
    else
        rng = Xoshiro(hash((t.seed, t.T)))
        E0 = total_energy(mc) / N
        nmob = melt_half!(mc, rng)
        open(trace, "w") do io
            println(io, "# slab: point=$POINT T=$(t.T) |J| = $(round(t.T * TK, digits=3)) K, ",
                    "LX=$LX LY=$LY seed=$(t.seed) worms/sweep=$WORMS beta*mu=300; ",
                    "crystal columns 1..$(LX ÷ 2), liquid columns $(LX ÷ 2 + 1)..$LX ",
                    "($nmob sites melted at T=inf); E(all VBS, start) = $E0")
            println(io, "sweep,E,Q,", join(("q$x" for x in 1:LX), ","))
            write_row(io, 0, mc, ref)
        end
        savestate(state, mc, 0)
        println("$tag: start, E(all VBS) = $(round(E0, digits=5)), melted $nmob sites")
    end
    tsave = time(); t0 = time()
    open(trace, "a") do io
        for sw in start+1:NSWEEPS
            dosweep!(mc, t.T, rng)
            if sw % EVERY == 0
                write_row(io, sw, mc, ref)
                flush(io)
                if time() - tsave > 60 * SAVE_MIN || sw == NSWEEPS
                    savestate(state, mc, sw)
                    tsave = time()
                    @printf("%s: sweep %d, %.2f ms/sweep\n", tag, sw, 1e3 * (time() - t0) / (sw - start))
                end
            end
        end
    end
    savestate(state, mc, NSWEEPS)
    println("$tag: done")
end

outdir = joinpath(@__DIR__, envget("OUTNAME", SMOKE ? "out_slab_smoke" : "out_slab"))
mkpath(outdir)
mine = [t for (k, t) in enumerate(ALL) if (k - 1) % NSHARDS == SHARD - 1]
isempty(mine) && (println("shard $SHARD/$NSHARDS has no tasks"); exit(0))
for t in mine
    run_task(t, outdir)
end
println("slab.jl shard $SHARD: stopping due to completion")
