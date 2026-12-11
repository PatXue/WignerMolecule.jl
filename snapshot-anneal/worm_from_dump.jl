# Same as continue_from_dump.jl, but adds Patrick's worm (loop) updates
# (src/DimerMC/worm.jl) to every sweep, so the dimer layer can rearrange at
# low T where the local dimer moves are all rejected. Stops after N_TOTAL
# sweeps or MAX_MINUTES of wall time, whichever comes first.
#
# Each sweep = sweep_dimer! + NWORM worms + sweep_monomer! + sweep_η!, i.e.
# Carlo.sweep!(::DimerMC{:Worm}) with a fixed worm count (Patrick's sweep uses
# min(N / <worm size>, L) worms; here NWORM defaults to L).
#
# Usage:
#   julia worm_from_dump.jl <vbs|zigzag> <task_dir> <child> <T_kelvin> <betamu> <label> [seed]
# Env: MAX_MINUTES (5), N_TOTAL (10^7), N_RAMP (2000), NWORM (L), SNAP_EVERY (1000),
#      DIAG_EVERY (50), ORDER_EVERY (500), OUT (default ./out_worm)

import Pkg
Pkg.activate(joinpath(@__DIR__, ".."); io=devnull)

using WignerMolecule
using WignerMolecule: update_fourier!, sweep_dimer!, sweep_monomer!, sweep_η!, total_energy,
    worm_dimer!, worm_mono!, ismonomer
import Carlo
using HDF5, JLD2, JSON, LinearAlgebra, Printf, Random, StaticArrays

const kB = 8.617333262e-2          # meV/K, as in analysis/crit-fig.jl
const PARAMFILE = joinpath(@__DIR__, "..", "dimer-jobs", "all_params.jld2")
const COUPLINGS = Dict("vbs" => (10, 7), "zigzag" => (11, 10))   # (ε_r, a_M)

envint(k, d) = parse(Int, get(ENV, k, string(d)))
const N_RAMP  = envint("N_RAMP", 2_000)
const N_TOTAL = envint("N_TOTAL", 10_000_000)
const SNAP    = envint("SNAP_EVERY", 1_000)
const DIAG    = envint("DIAG_EVERY", 50)
const ORDER   = envint("ORDER_EVERY", 500)
const MAX_MIN = parse(Float64, get(ENV, "MAX_MINUTES", "5"))

length(ARGS) >= 6 || error("usage: julia worm_from_dump.jl <vbs|zigzag> <task_dir> <child> <T_kelvin> <betamu> <label> [seed]")
const phase   = ARGS[1]
const taskdir = ARGS[2]
const child   = parse(Int, ARGS[3])
const T_K     = parse(Float64, ARGS[4])
const bm_t    = parse(Float64, ARGS[5])
const label   = ARGS[6]
const seed    = length(ARGS) >= 7 ? parse(Int, ARGS[7]) : 1
const outdir  = get(ENV, "OUT", joinpath(@__DIR__, "out_worm"))
mkpath(outdir)

# --- couplings and temperature scale
er, am = COUPLINGS[phase]
raw = load_object(PARAMFILE)[(45, er, 20, am)]
const H0 = norm([raw[i] for i in 1:8])          # meV
const wp = WignerParams(PARAMFILE, er, am)

# --- the dump's own parameters (task results.json), checked against the couplings
taskpar = JSON.parsefile(joinpath(taskdir, "results.json"); allownan=true)["parameters"]   # Carlo writes NaN in results
jp = taskpar["wigparams"]
for (name, v) in (("J_SS", wp.J_SS), ("J_EzEz_SS", wp.J_EzEz_SS), ("J_EMEM", wp.J_EMEM))
    abs(complex(jp[name]["re"], jp[name]["im"]) - v) < 1e-8 ||
        error("dump couplings ($name) don't match $phase couplings (ε_r=$er, a_M=$am)")
end
const T0 = Float64(taskpar["T"])
const T_t = T_K * kB / H0

# --- load the replica with Patrick's own read_checkpoint!
const dumpfile = joinpath(taskdir, "run0001.dump.h5")
L, bm0 = h5open(dumpfile, "r") do f
    g = f["simulation/child_mcs/$child"]
    size(read(g, "spins"), 1), read(g, "betamu")
end
mc = DimerMC(; T=T0, init_T=T0, wigparams=wp, fug=exp(bm0), Lx=L, Ly=L, corr_rad=2, algtype=:Worm)
empty!(mc.monomers)                      # constructor starts with every site a monomer
h5open(dumpfile, "r") do f
    Carlo.read_checkpoint!(mc, f["simulation/child_mcs/$child"])
end
validate_mc(mc)
const N = L^2
const NWORM = envint("NWORM", L)
wrap(v) = mod.(v .- 1, L)                    # partner coordinates are stored unwrapped (e.g. 73 ≡ 1)
const spins0 = wrap.(copy(mc.spins.array))   # starting dimer layer, to count how many sites have moved
moved(mc) = count(i -> wrap(mc.spins.array[i]) != spins0[i], eachindex(spins0))
const rng = Xoshiro(seed)

function schedule(i)
    if i <= N_RAMP
        x = i / N_RAMP
        return (T0 + (T_t - T0) * x, bm0 + (bm_t - bm0) * x, "ramp")
    else
        return (T_t, bm_t, "hold")
    end
end

# Same order parameters as Carlo.measure!(::DimerMC) with corr_rad = 2 (see anneal.jl)
const warned = Ref(false)
function orders(mc)
    try
        Lx, Ly = size(mc.spins)
        r = mc.corr_rad
        update_fourier!(mc)
        box(A, pos) = eachslice(A[pos[1]-r:pos[1]+r, pos[2]-r:pos[2]+r, :], dims=(1, 2))
        vbs = 0.0
        for f in (WignerMolecule.part_K, WignerMolecule.part_K2, WignerMolecule.part_K3)
            S = sum(v -> v * v', box(mc.sks, Int.(Tuple(f(Lx, Ly)))))
            vbs += 2 * real(S[1, 1] + S[2, 2] + S[3, 3])
        end
        etaorder(posns, as) = sum(zip(posns, as)) do (pos, a)
            sum(etak -> abs2(a ⋅ etak), box(mc.ηks, Int.(Tuple(pos))))
        end
        M, M2, M3 = WignerMolecule.M(Lx, Ly), WignerMolecule.M2(Lx, Ly), WignerMolecule.M3(Lx, Ly)
        stripe  = etaorder((M, M2, M3), (SVector(1/2, √3/2, 0), SVector(-1.0, 0, 0), SVector(1/2, -√3/2, 0)))
        afm_fe  = etaorder(((1, 1), (1, 1)), (SVector(0.0, 1, 0), SVector(1.0, 0, 0)))
        afm_afe = etaorder((M2, M3, M), (SVector(0.0, 1, 0), SVector(-√3/2, -1/2, 0), SVector(√3/2, -1/2, 0)))
        return (vbs, stripe, afm_fe, afm_afe)
    catch err
        warned[] || (@warn "order-parameter diagnostics failed; logging NaN" err; warned[] = true)
        return (NaN, NaN, NaN, NaN)
    end
end

const h5path = joinpath(outdir, "$label.h5")
h5open(h5path, "w") do f
    a = attributes(f)
    a["phase"] = phase; a["eps_r"] = er; a["a_M"] = am; a["H0_meV"] = H0
    a["source_dump"] = abspath(dumpfile); a["source_child"] = child
    a["T0"] = T0; a["betamu0"] = bm0; a["T_K"] = T_K; a["T"] = T_t; a["betamu"] = bm_t
    a["L"] = L; a["seed"] = seed; a["N_ramp"] = N_RAMP; a["N_total"] = N_TOTAL; a["NWORM"] = NWORM; a["MAX_MINUTES"] = MAX_MIN
    create_group(f, "snapshots")
end
const nsnap = Ref(0)
function snapshot!(mc, sweep, T, bm, stage)
    nsnap[] += 1
    h5open(h5path, "r+") do f
        g = create_group(f["snapshots"], lpad(nsnap[], 4, "0"))
        Carlo.write_checkpoint(mc, g)
        a = attributes(g)
        a["sweep"] = sweep; a["stage"] = stage; a["T"] = T; a["T_K"] = T * H0 / kB; a["betamu"] = bm
        a["energy_per_site"] = total_energy(mc) / N
        a["n_monomer"] = length(mc.monomers) / N
        a["sites_moved_since_start"] = moved(mc)
    end
end

@printf("%s: %s couplings, H0=%.3f meV, L=%d, from %s child %d\n", label, phase, H0, L, dumpfile, child)
@printf("  (T=%.5f [%.2f K], βμ=%.2f) -ramp %d-> (T=%.5f [%.2f K], βμ=%.2f), up to %d sweeps or %.1f min, %d worms/sweep, snapshot every %d\n",
        T0, T0 * H0 / kB, bm0, N_RAMP, T_t, T_K, bm_t, N_TOTAL, MAX_MIN, NWORM, SNAP)

logio = open(joinpath(outdir, "$label.log.csv"), "w")
println(logio, "sweep,stage,T,T_K,betamu,E_per_site,n_monomer,vbs_dimer,eta_stripe,eta_afm_fe,eta_afm_afe,sites_moved,worm_changes_per_worm,worm_retries_per_worm")
let (vb, st, fe, afe) = orders(mc)
    @printf(logio, "0,start,%.6g,%.4g,%.4g,%.8g,%.6g,%.5g,%.5g,%.5g,%.5g,0,0,0\n",
            T0, T0 * H0 / kB, bm0, total_energy(mc) / N, length(mc.monomers) / N, vb, st, fe, afe)
end
snapshot!(mc, 0, T0, bm0, "start")
t0 = time()
wch = 0; wret = 0; nw = 0                 # worm statistics since the last log line
last_i = 0
for i in 1:N_TOTAL
    global wch, wret, nw, last_i
    T, bm, stage = schedule(i)
    mc.T = T
    mc.fug = exp(bm)
    sweep_dimer!(mc, T, rng)
    for _ in 1:NWORM
        pos = SVector(rand(rng, 1:L), rand(rng, 1:L))
        c = ismonomer(pos, mc) ? worm_mono!(mc, pos, T, rng) : worm_dimer!(mc, pos, T, rng)
        c == -1 ? (wret += 1) : (wch += c)
        nw += 1
    end
    sweep_monomer!(mc, T, rng)
    sweep_η!(mc, T, rng)
    last_i = i

    out_of_time = (time() - t0) / 60 > MAX_MIN
    if i % DIAG == 0 || out_of_time
        vb, st, fe, afe = (i % ORDER == 0 || out_of_time) ? orders(mc) : (NaN, NaN, NaN, NaN)
        @printf(logio, "%d,%s,%.6g,%.4g,%.4g,%.8g,%.6g,%.5g,%.5g,%.5g,%.5g,%d,%.4g,%.4g\n",
                i, stage, T, T * H0 / kB, bm, total_energy(mc) / N, length(mc.monomers) / N,
                vb, st, fe, afe, moved(mc), wch / max(nw, 1), wret / max(nw, 1))
        flush(logio)
    end
    if i % 500 == 0 || out_of_time
        el = time() - t0
        @printf("  %s %7d  %-4s T=%.2f K βμ=%6.2f  E=%.5f  n_mono=%.4f  sites moved=%d  worm changes/worm=%.3g retries/worm=%.3g  (%.0f s, %.4f s/sweep)\n",
                label, i, stage, T * H0 / kB, bm, total_energy(mc) / N, length(mc.monomers) / N,
                moved(mc), wch / max(nw, 1), wret / max(nw, 1), el, el / i)
        flush(stdout)
    end
    i % DIAG == 0 && (wch = 0; wret = 0; nw = 0)
    if i == N_RAMP || (stage == "hold" && i % SNAP == 0) || out_of_time
        snapshot!(mc, i, T, bm, stage)
    end
    out_of_time && break
end
close(logio)
validate_mc(mc)
@printf("%s done after %d sweeps: %d snapshots in %s (%.1f min), %d of %d sites moved\n", label, last_i, nsnap[], h5path, (time() - t0) / 60, moved(mc), N)
