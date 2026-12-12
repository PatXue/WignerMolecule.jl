# Anneal a DimerMC configuration from an ordered (VBS or zigzag) start into a
# target (T, βμ), following a two-leg path that stays inside the ordered,
# fully packed region of Patrick's vbs / afm-fe-zigzag data:
#   leg 1 ("cool"): T goes linearly T0 -> T_target at fixed βμ0 (deep dimer side)
#   leg 2 ("ramp"): βμ goes linearly βμ0 -> βμ_target at fixed T_target
#   leg 3 ("hold"): stay at the target, saving a snapshot every SNAP_EVERY sweeps
# Cooling first and moving βμ second matters: at T0 the targets' βμ values
# (e.g. -15) are on the monomer side of the dimer/monomer boundary.
#
# Uses the same moves as Carlo.sweep!(::DimerMC{:Heatbath}) (dimer, monomer,
# η sweeps), but drives T and fug directly instead of going through Carlo,
# so βμ can change during the anneal. Nothing in src/ is modified.
#
# Usage:  julia anneal.jl <vbs|zigzag> <betamu> <T_kelvin> <label> [seed]
# Env:    SMOKE=1 (tiny test), L, N_COOL, N_RAMP, N_HOLD, SNAP_EVERY,
#         DIAG_EVERY, ORDER_EVERY, OUT (output folder, default ./out)

import Pkg
Pkg.activate(joinpath(@__DIR__, ".."); io=devnull)   # same env as dimer-jobs/*.jl

using WignerMolecule
using WignerMolecule: init_vbs_s!, init_vbs_eta!, init_zigzag_s!, init_zigzag_eta!,
    update_fourier!, sweep_dimer!, sweep_monomer!, sweep_η!, total_energy
import Carlo
using HDF5, JLD2, LinearAlgebra, Printf, Random, StaticArrays

const kB = 8.617333262e-2          # meV/K, as in analysis/crit-fig.jl
const PARAMFILE = joinpath(@__DIR__, "..", "dimer-jobs", "all_params.jld2")

# Couplings and starting points, as in dimer-jobs/vbs.jl and afm-fe-zigzag.jl.
# T0/βμ0 sit inside the ordered, n_monomer ≈ 0 region of Patrick's results:
#   vbs:    order lost between T = 0.048 and 0.054 at βμ = -5   -> start at 0.040
#   zigzag: order lost between T = 0.06 and 0.07 near βμ = 0     -> start at 0.045
const PHASES = Dict(
    "vbs"    => (er=10, am=7,  init=:vbs,    T0=0.040, bm0=-5.0),
    "zigzag" => (er=11, am=10, init=:zigzag, T0=0.045, bm0=0.0),
)

envint(k, d) = parse(Int, get(ENV, k, string(d)))
const SMOKE = get(ENV, "SMOKE", "0") == "1"
const L      = envint("L",           SMOKE ? 12  : 72)
const N_COOL = envint("N_COOL",      SMOKE ? 200 : 20_000)
const SNAP   = envint("SNAP_EVERY",  SMOKE ? 100 : 2_000)
const N_HOLD = envint("N_HOLD",      SMOKE ? 200 : 20_000)
const DIAG   = envint("DIAG_EVERY",  SMOKE ? 10  : 100)
const ORDER  = envint("ORDER_EVERY", SMOKE ? 50  : 1_000)

length(ARGS) >= 4 || error("usage: julia anneal.jl <vbs|zigzag> <betamu> <T_kelvin> <label> [seed]")
const phase = ARGS[1]
haskey(PHASES, phase) || error("phase must be vbs or zigzag, got $phase")
const bm_t  = parse(Float64, ARGS[2])
const T_K   = parse(Float64, ARGS[3])
const label = ARGS[4]
const seed  = length(ARGS) >= 5 ? parse(Int, ARGS[5]) : 1
const outdir = get(ENV, "OUT", joinpath(@__DIR__, "out"))
mkpath(outdir)
const p = PHASES[phase]
const N_RAMP = bm_t == p.bm0 ? 0 : envint("N_RAMP", SMOKE ? 100 : 10_000)

raw = load_object(PARAMFILE)[(45, p.er, 20, p.am)]
const H0 = norm([raw[i] for i in 1:8])          # meV
const wp = WignerParams(PARAMFILE, p.er, p.am)  # couplings / H0
const T_t = T_K * kB / H0
T_t < p.T0 || error("target T = $T_t (dimensionless) is not below the start T0 = $(p.T0)")

function schedule(i)
    if i <= N_COOL
        return (p.T0 + (T_t - p.T0) * i / N_COOL, p.bm0, "cool")
    elseif i <= N_COOL + N_RAMP
        return (T_t, p.bm0 + (bm_t - p.bm0) * (i - N_COOL) / N_RAMP, "ramp")
    else
        return (T_t, bm_t, "hold")
    end
end

# Same definitions (and corr_rad = 2 k-space boxes) as Carlo.measure!(::DimerMC)
# and the notebook's VBS dimer order, so numbers compare with results.json.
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

# --- set up the ordered start (what Carlo.init! does for init_type = :vbs / :zigzag)
mc = DimerMC(; T=T_t, init_T=p.T0, wigparams=wp, fug=exp(p.bm0), Lx=L, Ly=L, corr_rad=2)
empty!(mc.monomers)
if p.init == :vbs
    init_vbs_s!(mc); init_vbs_eta!(mc)
else
    init_zigzag_s!(mc); init_zigzag_eta!(mc)
end
validate_mc(mc)
const rng = Xoshiro(seed)
const N = L^2

const h5path = joinpath(outdir, "$label.h5")
h5open(h5path, "w") do f
    a = attributes(f)
    a["phase"] = phase; a["eps_r"] = p.er; a["a_M"] = p.am; a["H0_meV"] = H0
    a["T_K"] = T_K; a["T"] = T_t; a["betamu"] = bm_t; a["L"] = L; a["seed"] = seed
    a["T0"] = p.T0; a["betamu0"] = p.bm0
    a["N_cool"] = N_COOL; a["N_ramp"] = N_RAMP; a["N_hold"] = N_HOLD
    create_group(f, "snapshots")
end
const nsnap = Ref(0)
function snapshot!(mc, sweep, T, bm, stage)
    nsnap[] += 1
    h5open(h5path, "r+") do f
        g = create_group(f["snapshots"], lpad(nsnap[], 4, "0"))
        Carlo.write_checkpoint(mc, g)          # spins, monospins, etas, betamu (Patrick's dump layout)
        a = attributes(g)
        a["sweep"] = sweep; a["stage"] = stage; a["T"] = T; a["T_K"] = T * H0 / kB; a["betamu"] = bm
        a["energy_per_site"] = total_energy(mc) / N
        a["n_monomer"] = length(mc.monomers) / N
    end
end

Ntot = N_COOL + N_RAMP + N_HOLD
@printf("%s: %s couplings (eps_r=%d, a_M=%d), H0=%.3f meV, L=%d\n", label, phase, p.er, p.am, H0, L)
@printf("  path: (T=%.4f [%.2f K], βμ=%.2f) -cool %d-> (T=%.5f [%.2f K]) -ramp %d-> βμ=%.2f, hold %d, snapshot every %d\n",
        p.T0, p.T0 * H0 / kB, p.bm0, N_COOL, T_t, T_K, N_RAMP, bm_t, N_HOLD, SNAP)

logio = open(joinpath(outdir, "$label.log.csv"), "w")
println(logio, "sweep,stage,T,T_K,betamu,E_per_site,n_monomer,vbs_dimer,eta_stripe,eta_afm_fe,eta_afm_afe")
snapshot!(mc, 0, p.T0, p.bm0, "init")
t0 = time()
for i in 1:Ntot
    T, bm, stage = schedule(i)
    mc.T = T
    mc.fug = exp(bm)
    sweep_dimer!(mc, T, rng)
    sweep_monomer!(mc, T, rng)
    sweep_η!(mc, T, rng)

    if i % DIAG == 0
        vb, st, fe, afe = i % ORDER == 0 ? orders(mc) : (NaN, NaN, NaN, NaN)
        @printf(logio, "%d,%s,%.6g,%.4g,%.4g,%.8g,%.6g,%.5g,%.5g,%.5g,%.5g\n",
                i, stage, T, T * H0 / kB, bm, total_energy(mc) / N, length(mc.monomers) / N, vb, st, fe, afe)
        flush(logio)
    end
    if i == N_COOL || i == N_COOL + N_RAMP || (stage == "hold" && (i - N_COOL - N_RAMP) % SNAP == 0)
        snapshot!(mc, i, T, bm, stage)
    end
    if i % max(1, Ntot ÷ 20) == 0
        el = time() - t0
        @printf("  %s %6d/%d  %-4s T=%.2f K βμ=%6.2f  E=%.5f  n_mono=%.4f  (%.0f s, %.3f s/sweep, ETA %.0f min)\n",
                label, i, Ntot, stage, T * H0 / kB, bm, total_energy(mc) / N, length(mc.monomers) / N,
                el, el / i, el / i * (Ntot - i) / 60)
        flush(stdout)
    end
end
close(logio)
validate_mc(mc)
@printf("%s done: %d snapshots in %s (%.1f min)\n", label, nsnap[], h5path, (time() - t0) / 60)
