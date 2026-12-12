# bmpt_scan.jl — short beta*mu parallel-tempering scan near the end of the FM monomer/dimer
# first-order line (between 9.15 and 12.58 K).  Question: critical end point (CEP) or
# tricritical point (TCP)?
#   CEP: at some T the n_m jump survives while FM order is ~0 on both sides
#        (a first-order PM-monomer / dimer-liquid line ending at its own Ising-like critical point).
#   TCP: the n_m jump disappears where the FM order disappears.
#
# Ensemble and moves as Patrick's fm-anneal (dimer-jobs/fm-anneal.jl): DimerMC :Heatbath sweeps
# (sweep_dimer! + sweep_monomer! + sweep_eta!), parallel tempering in beta*mu (fug = exp(beta*mu)),
# swaps between neighbouring slots every sweep (alternating even/odd pairs).  WORMS > 0 adds that many
# worm updates per sweep (off by default, to match fm-anneal).
# Standalone driver (no MPI): all replicas of one (T, L) task live in one process and are swept in
# parallel with Julia threads, so set JULIA_NUM_THREADS.
#
# Schedule per task: HOT sweeps at T_HOT = 0.2 |J| (22.9 K, no transition there), linear RAMP to T,
# THERM sweeps at T, then NSWEEPS measured; a row every EVERY sweeps.
# Output (OUTNAME dir): bmpt-<point>-T<K>-L<L>.csv with '#' header lines, then
#   sweep, nm_1, m_1, e_1, nm_2, m_2, e_2, ...   (slot k = beta*mu_k; nm = monomer fraction,
#   m = sum(eta_z)/N (signed FM order, the quantity behind Patrick's etak_corr_fm), e = energy/site)
# and a final '# swap acceptance' line and '# done' line.  Refuses to overwrite a finished file;
# a partial file must be moved away by hand (no resume: tasks are short).
#
#   ./carlo_shards.sh -s -n 1 bmpt_scan.jl                    # smoke: 12x12, 5 slots, 2 T, ~1 min
#   JULIA_NUM_THREADS=6 ./carlo_shards.sh -n 6 -b --nice 5 bmpt_scan.jl LS=48 -o out_bmpt48
#   JULIA_NUM_THREADS=3 ./carlo_shards.sh -n 6 -b --nice 5 bmpt_scan.jl LS=24 -o out_bmpt24
# Analysis: python3 ../analysis/analyze_bmpt.py out_bmpt24 out_bmpt48
#
# Env: POINT (fm), TKS (K, default "9.5 10 10.5 11 11.5 12"), LS ("24 48"), BM ("-3 1.5 0.25":
#      min max step), HOT (5000), RAMP (10000), THERM (10000), NSWEEPS (20000), EVERY (10),
#      WORMS (0), SEED (1), SHARD/NSHARDS/OUTNAME/SMOKE as for the other jobs.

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
const TKS = SMOKE ? [10.0, 12.0] : parse.(Float64, split(envget("TKS", "9.5 10 10.5 11 11.5 12")))
const LS = SMOKE ? [12] : parse.(Int, split(envget("LS", "24 48")))
const BMR = parse.(Float64, split(envget("BM", "-3 1.5 0.25")))
const BMS = SMOKE ? collect(range(-2.0, 1.0, 5)) : collect(BMR[1]:BMR[3]:BMR[2] + 1e-9)
const HOT = SMOKE ? 200 : parse(Int, envget("HOT", "5000"))
const RAMP = SMOKE ? 200 : parse(Int, envget("RAMP", "10000"))
const THERM = SMOKE ? 200 : parse(Int, envget("THERM", "10000"))
const NSWEEPS = SMOKE ? 500 : parse(Int, envget("NSWEEPS", "20000"))
const EVERY = parse(Int, envget("EVERY", "10"))
const WORMS = parse(Int, envget("WORMS", "0"))
const SEED = parse(Int, envget("SEED", "1"))
const T_HOT = 0.2

const ALL = [(; TK, L) for L in LS for TK in TKS]
if get(ARGS, 1, "") == "count"
    println(length(ALL)); exit(0)
end
if get(ARGS, 1, "") == "merge"
    println("bmpt_scan.jl: nothing to merge, the traces are written while the runs go"); exit(0)
end

using WignerMolecule
using WignerMolecule: sweep_dimer!, sweep_monomer!, sweep_η!, worm_dimer!, worm_mono!, ismonomer
using Printf, Random, StaticArrays

const WIG = WignerParams(PARAMFILE, IDX[POINT]...)
const KJ = KPERJ[POINT]

function new_replica(T, L, bm)
    algtype = WORMS > 0 ? :Worm : :Heatbath
    mc = DimerMC(; T, init_T=T, wigparams=WIG, fug=exp(bm), Lx=L, Ly=L, algtype)
    # init_type = :fm, exactly as Carlo.init! does it (all monomers, spins and eta along z)
    for x in 1:L, y in 1:L
        addmonomer!(SVector(x, y), SVector(0.0, 0.0, 1.0), mc)
        mc.ηs[x, y] = SVector(0.0, 0.0, 1.0)
    end
    validate_mc(mc)
    return mc
end

function dosweep!(mc, T, rng, L)
    sweep_dimer!(mc, T, rng)
    for _ in 1:WORMS
        pos = SVector(rand(rng, 1:L), rand(rng, 1:L))
        ismonomer(pos, mc) ? worm_mono!(mc, pos, T, rng) : worm_dimer!(mc, pos, T, rng)
    end
    sweep_monomer!(mc, T, rng)
    sweep_η!(mc, T, rng)
end

ndimers(mc, N) = (N - length(mc.monomers)) / 2

function run_task(t, outdir)
    L = t.L; N = L * L; T = t.TK / KJ; R = length(BMS)
    tag = @sprintf("bmpt-%s-T%.2fK-L%d", POINT, t.TK, L)
    trace = joinpath(outdir, tag * ".csv")
    if isfile(trace)
        if any(startswith("# done"), readlines(trace))
            println("$tag: already done"); return
        end
        error("$trace exists but is unfinished; move it away and rerun")
    end
    reps = [new_replica(T_HOT, L, bm) for bm in BMS]
    rngs = [Xoshiro(hash((SEED, t.TK, L, k))) for k in 1:R]
    rng0 = Xoshiro(hash((SEED, t.TK, L, 0)))
    acc = zeros(Int, R - 1); tries = zeros(Int, R - 1)
    ntot = HOT + RAMP + THERM + NSWEEPS
    t0 = time(); tlast = t0
    open(trace, "w") do io
        println(io, "# bmpt_scan: point=$POINT T=$(t.TK) K = $(T) |J|, L=$L, slots=$R, ",
                "Heatbath sweeps", WORMS > 0 ? " + $WORMS worms" : "", ", seed=$SEED, threads=$(Threads.nthreads())")
        println(io, "# schedule: HOT=$HOT at $(T_HOT) |J|, RAMP=$RAMP, THERM=$THERM, NSWEEPS=$NSWEEPS, EVERY=$EVERY")
        println(io, "# betamu = ", join((@sprintf("%.4f", b) for b in BMS), " "))
        println(io, "sweep,", join((@sprintf("nm_%d,m_%d,e_%d", k, k, k) for k in 1:R), ","))
        for sw in 1:ntot
            Tnow = sw <= HOT ? T_HOT : sw <= HOT + RAMP ? T_HOT + (T - T_HOT) * (sw - HOT) / RAMP : T
            Threads.@threads :static for k in 1:R
                dosweep!(reps[k], Tnow, rngs[k], L)
            end
            # beta*mu swaps: weight fug^{N_d};  log r = (bm_{k+1} - bm_k) (N_d(a) - N_d(b))
            for k in (1 + sw % 2):2:(R - 1)
                a, b = reps[k], reps[k + 1]
                logr = (BMS[k + 1] - BMS[k]) * (ndimers(a, N) - ndimers(b, N))
                tries[k] += 1
                if logr >= 0 || log(rand(rng0)) < logr
                    acc[k] += 1
                    a.fug, b.fug = exp(BMS[k + 1]), exp(BMS[k])
                    reps[k], reps[k + 1] = b, a
                end
            end
            if sw > ntot - NSWEEPS && (sw - (ntot - NSWEEPS)) % EVERY == 0
                vals = String[]
                for k in 1:R
                    mc = reps[k]
                    push!(vals, @sprintf("%.6f,%.6f,%.6f", length(mc.monomers) / N,
                                         sum(η -> η[3], mc.ηs) / N, total_energy(mc) / N))
                end
                println(io, sw - (ntot - NSWEEPS), ",", join(vals, ","))
            end
            if time() - tlast > 300 || sw == ntot
                tlast = time()
                @printf("%s: sweep %d/%d, %.2f ms/sweep (all %d slots)\n", tag, sw, ntot,
                        1e3 * (tlast - t0) / sw, R); flush(stdout)
                flush(io)
            end
        end
        println(io, "# swap acceptance (pair k,k+1): ", join((@sprintf("%.3f", acc[k] / max(tries[k], 1)) for k in 1:R-1), " "))
        println(io, @sprintf("# done, %.1f s", time() - t0))
    end
    for mc in reps
        validate_mc(mc)
    end
    println("$tag: done")
end

outdir = joinpath(@__DIR__, envget("OUTNAME", SMOKE ? "out_bmpt_smoke" : "out_bmpt"))
mkpath(outdir)
mine = [t for (k, t) in enumerate(ALL) if (k - 1) % NSHARDS == SHARD - 1]
isempty(mine) && (println("shard $SHARD/$NSHARDS has no tasks"); exit(0))
println("bmpt_scan.jl shard $SHARD/$NSHARDS: $(length(mine)) task(s), $(Threads.nthreads()) thread(s)")
for t in mine
    run_task(t, outdir)
end
println("bmpt_scan.jl shard $SHARD: stopping due to completion")
