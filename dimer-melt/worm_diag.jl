# Per-worm efficiency diagnostics for DimerMC{:Worm} at full packing (n_m = 0).
# Calls Patrick's worm_dimer! directly (src/DimerMC/worm.jl, unmodified) and records,
# for every worm (liquid start = random covering, as Carlo's :rand_dimer):  path length (steps), "changes" (steps that did not bounce straight
# back), whether it hit the 100N cutoff and was rolled back (-1), and the NET number of
# dimers changed (compare the covering before and after).  Also tracks how fast the
# covering decorrelates from the starting one (fraction of sites with the same partner).
#
# Usage (from dimer-melt/):  julia worm_diag.jl            -> prints a table, writes
#                            worm_diag_out/worm_diag.csv
# Env: POINT (fm|stripe|vbs|afmfe, default fm), L (48), NSWEEP (2000), NSTAT (200), TS ("0.01 0.03
#      0.05 0.065 0.075 0.085 0.1 0.12" in |J|), SEED.
import Pkg
Pkg.activate(joinpath(@__DIR__, ".."); io=devnull)
using WignerMolecule
using WignerMolecule: worm_dimer!, sweep_η!, sweep_dimer!, init_rand_dimer!, init_vbs_s!, init_vbs_eta!, mod_equiv
using JLD2, LinearAlgebra, Printf, Random, StaticArrays, Statistics

const PARAMFILE = joinpath(@__DIR__, "..", "dimer-jobs", "all_params.jld2")
const IDX = Dict("fm" => (5, 9), "stripe" => (5, 6), "vbs" => (10, 7), "afmfe" => (11, 10))
const POINT = get(ENV, "POINT", "fm")
const L = parse(Int, get(ENV, "L", "48"))
const NSWEEP = parse(Int, get(ENV, "NSWEEP", "2000"))
# WORMS: worms per sweep (default L, the original cap; try L^2 ÷ 2 to mimic maxworms=L^2)
const NWORMS = parse(Int, get(ENV, "WORMS", string(L)))
const NSTAT = min(NSWEEP, parse(Int, get(ENV, "NSTAT", "200")))
const TS = parse.(Float64, split(get(ENV, "TS", "0.01 0.03 0.05 0.065 0.075 0.085 0.1 0.12")))
const rng = Xoshiro(parse(Int, get(ENV, "SEED", "1")))
const wp = WignerParams(PARAMFILE, IDX[POINT]...)
const N = L * L
const SITES = [SVector(Tuple(I)...) for I in CartesianIndices((L, L))]

partners(mc) = [mc.spins[p...] for p in SITES]
nsame(mc, ref) = count(k -> mod_equiv(mc.spins[SITES[k]...], ref[k], mc), eachindex(SITES))
nmono(mc) = count(p -> mod_equiv(mc.spins[p...], p, mc), SITES)

function newmc(T)
    mc = DimerMC(; T, init_T=T, wigparams=wp, fug=exp(300.0), Lx=L, Ly=L, algtype=:Worm)
    empty!(mc.monomers)
    init_vbs_s!(mc); init_vbs_eta!(mc)
    return mc
end

# one "sweep" = heat-bath dimer sweep + NWORMS worms + η sweep (same order as Carlo.sweep!)
function sweep!(mc, T, stats)
    sweep_dimer!(mc, T, rng)
    for _ in 1:NWORMS
        pos = rand(rng, SITES)
        WignerMolecule.ismonomer(pos, mc) && continue   # leftover monomers: heat-bath removes them
        before = stats === nothing ? nothing : partners(mc)
        c = worm_dimer!(mc, pos, T, rng)
        if stats !== nothing
            net = count(k -> !mod_equiv(mc.spins[SITES[k]...], before[k], mc), eachindex(SITES)) ÷ 2
            push!(stats.changes, c); push!(stats.net, net)
        end
    end
    sweep_η!(mc, T, rng)
end

rows = String[]
println("POINT=$POINT L=$L worms/sweep=$NWORMS NSWEEP=$NSWEEP")
println(@sprintf("%-7s %-8s %8s %9s %9s %9s %9s %10s %10s %9s", "T", "start", "retry%", "chg/worm",
                 "net/worm", "net=0 %", "net/chg", "same@100", "same@end", "ms/sweep"))
for start in (:crystal, :liquid), T in TS
    mc = newmc(T)
    if start == :liquid                       # random covering + random η (as init_type :rand_dimer);
        empty!(mc.monomers)                   # NOT "melt at 0.2 |J|": that fails where the crystal is frozen
        init_rand_dimer!(mc, rng); rand!(rng, mc.ηs)
    end
    for _ in 1:200; sweep!(mc, T, nothing); end   # short settle (η mostly)
    nmono(mc) == 0 || println("   ($(nmono(mc)) monomers left after settling)")
    ref = partners(mc)
    stats = (changes=Int[], net=Int[])
    same100 = NaN
    t0 = time()
    for s in 1:NSWEEP
        sweep!(mc, T, s <= NSTAT ? stats : nothing)   # per-worm stats: first NSTAT sweeps
        s == 100 && (same100 = nsame(mc, ref) / N)
    end
    ch = stats.changes; nt = stats.net
    ok = ch .>= 0
    retry = 100 * mean(.!ok)
    ms = 1000 * (time() - t0) / NSWEEP
    r = (T, start, retry, mean(ch[ok]), mean(nt), 100 * mean(nt .== 0),
         sum(nt) / max(sum(ch[ok]), 1), same100, nsame(mc, ref) / N, ms)
    println(@sprintf("%-7.4f %-8s %8.3f %9.2f %9.2f %9.1f %9.3f %10.3f %10.3f %9.1f", r...))
    push!(rows, join(string.(r), ","))
end
mkpath(joinpath(@__DIR__, "worm_diag_out"))
open(joinpath(@__DIR__, "worm_diag_out", "worm_diag_$(POINT)_L$(L)_w$(NWORMS).csv"), "w") do io
    println(io, "T,start,retry_pct,changes_per_worm,net_dimers_per_worm,net_zero_pct,net_over_changes,frac_same_after_100_sweeps,frac_same_at_end,ms_per_sweep")
    foreach(r -> println(io, r), rows)
end
println("""
columns: retry% = worms rolled back at the 100N-step cutoff; chg/worm = non-bounce steps;
net/worm = dimers actually different afterwards; net=0 % = worms that changed nothing;
net/chg = fraction of work that survives; same@100 / same@end = fraction of sites with
the same partner as at the start, after 100 and $NSWEEP sweeps (liquid with no memory:
~1/6 for a random partner; crystal that never moves: 1).""")
