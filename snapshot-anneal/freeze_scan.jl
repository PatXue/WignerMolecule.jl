# Where do the dimers freeze? Start from one replica of Patrick's dumps, and at
# each temperature on a ladder run N_SWEEPS of the ordinary local moves
# (sweep_dimer!, sweep_monomer!, sweep_η!) at fixed βμ. Measure the fraction of
# sites whose dimer partner has changed since the start ("mobility"), plus n_monomer.
# Then refine the ladder: put NREFINE new points between the highest frozen T and the
# lowest mobile T, and repeat for ROUNDS rounds (or until the bracket is < TOL_K).
#
# Each temperature starts independently from the same dump configuration
# (a sudden quench from the dump's T), so points don't contaminate each other.
# "Frozen" means: less than THRESH of the sites moved within N_SWEEPS sweeps,
# so the freezing temperature depends (weakly) on N_SWEEPS.
#
# Usage:  julia -t 4 freeze_scan.jl <vbs|zigzag> <task_dir> <child> <betamu> <label> [T_K list, e.g. 5,6,7,8,9,10]
# Env:    N_SWEEPS (5000), CHECK_EVERY (500), THRESH (0.01), ROUNDS (3), NREFINE (3),
#         TOL_K (0.03), OUT (default ./out_freeze)

import Pkg
Pkg.activate(joinpath(@__DIR__, ".."); io=devnull)

using WignerMolecule
using WignerMolecule: sweep_dimer!, sweep_monomer!, sweep_η!, total_energy
import Carlo
using HDF5, JLD2, JSON, LinearAlgebra, Printf, Random, StaticArrays

const kB = 8.617333262e-2
const PARAMFILE = joinpath(@__DIR__, "..", "dimer-jobs", "all_params.jld2")
const COUPLINGS = Dict("vbs" => (10, 7), "zigzag" => (11, 10))

envint(k, d) = parse(Int, get(ENV, k, string(d)))
envflt(k, d) = parse(Float64, get(ENV, k, string(d)))
const N_SWEEPS = envint("N_SWEEPS", 5_000)
const CHECK    = envint("CHECK_EVERY", 500)
const THRESH   = envflt("THRESH", 0.01)
const ROUNDS   = envint("ROUNDS", 3)
const NREFINE  = envint("NREFINE", 3)
const TOL_K    = envflt("TOL_K", 0.03)

length(ARGS) >= 5 || error("usage: julia -t 4 freeze_scan.jl <vbs|zigzag> <task_dir> <child> <betamu> <label> [T_K list]")
const phase   = ARGS[1]
const taskdir = ARGS[2]
const child   = parse(Int, ARGS[3])
const bm      = parse(Float64, ARGS[4])
const label   = ARGS[5]
const TK0     = length(ARGS) >= 6 ? parse.(Float64, split(ARGS[6], ",")) : collect(5.0:0.5:10.0)
const outdir  = get(ENV, "OUT", joinpath(@__DIR__, "out_freeze"))
mkpath(outdir)

er, am = COUPLINGS[phase]
raw = load_object(PARAMFILE)[(45, er, 20, am)]
const H0 = norm([raw[i] for i in 1:8])
const wp = WignerParams(PARAMFILE, er, am)
taskpar = JSON.parsefile(joinpath(taskdir, "results.json"); allownan=true)["parameters"]
jp = taskpar["wigparams"]
for (name, v) in (("J_SS", wp.J_SS), ("J_EzEz_SS", wp.J_EzEz_SS), ("J_EMEM", wp.J_EMEM))
    abs(complex(jp[name]["re"], jp[name]["im"]) - v) < 1e-8 ||
        error("dump couplings ($name) don't match $phase couplings (ε_r=$er, a_M=$am)")
end
const T_dump = Float64(taskpar["T"])

const dumpfile = joinpath(taskdir, "run0001.dump.h5")
L, bm_dump = h5open(dumpfile, "r") do f
    g = f["simulation/child_mcs/$child"]
    size(read(g, "spins"), 1), read(g, "betamu")
end
const mc0 = DimerMC(; T=T_dump, init_T=T_dump, wigparams=wp, fug=exp(bm_dump), Lx=L, Ly=L, corr_rad=2)
empty!(mc0.monomers)
h5open(dumpfile, "r") do f
    Carlo.read_checkpoint!(mc0, f["simulation/child_mcs/$child"])
end
validate_mc(mc0)
const N = L^2
wrap(v) = mod.(v .- 1, L)
const spins0 = wrap.(copy(mc0.spins.array))
moved(mc) = count(i -> wrap(mc.spins.array[i]) != spins0[i], eachindex(spins0)) / N

function run_point(TK, seed)
    T = TK * kB / H0
    mc = deepcopy(mc0)
    mc.T = T
    mc.fug = exp(bm)
    rng = Xoshiro(seed)
    trace = Float64[]
    t0 = time()
    for i in 1:N_SWEEPS
        sweep_dimer!(mc, T, rng)
        sweep_monomer!(mc, T, rng)
        sweep_η!(mc, T, rng)
        i % CHECK == 0 && push!(trace, moved(mc))
    end
    return (TK=TK, T=T, moved=moved(mc), trace=trace, nmono=length(mc.monomers) / N,
            E=total_energy(mc) / N, secs=time() - t0, mc=mc)
end

function run_round(TKs, r)
    res = Vector{Any}(undef, length(TKs))
    Threads.@threads for k in eachindex(TKs)
        res[k] = run_point(TKs[k], 1000 * r + k)
    end
    return res
end

@printf("%s: %s couplings, H0=%.3f meV (1 K = T %.5f), L=%d, start: %s child %d (dump T=%.2f K, βμ=%.2f)\n",
        label, phase, H0, kB / H0, L, dumpfile, child, T_dump * H0 / kB, bm_dump)
@printf("  βμ=%.2f, %d sweeps per point, mobile if > %.1f%% of sites moved, %d threads\n",
        bm, N_SWEEPS, 100THRESH, Threads.nthreads())

results = []
TKs = TK0
csv = open(joinpath(outdir, "$label.csv"), "w")
println(csv, "round,T_K,T,moved_frac,n_monomer,E_per_site,seconds,moved_trace")
for r in 1:ROUNDS+1
    global TKs
    t0 = time()
    new = run_round(TKs, r)
    append!(results, new)
    println("  round $r ($(round(time() - t0, digits=1)) s):")
    for x in sort(new, by=x -> x.TK)
        @printf("    T = %6.3f K  moved = %7.4f  n_mono = %.4f  E = %.5f   %s\n",
                x.TK, x.moved, x.nmono, x.E, x.moved >= THRESH ? "MOBILE" : "frozen")
        @printf(csv, "%d,%.5f,%.6g,%.6g,%.6g,%.8g,%.1f,%s\n", r, x.TK, x.T, x.moved, x.nmono, x.E,
                x.secs, join(round.(x.trace, sigdigits=4), ";"))
    end
    flush(csv); flush(stdout)
    r == ROUNDS + 1 && break
    srt = sort(results, by=x -> x.TK)
    imob = findfirst(x -> x.moved >= THRESH, srt)
    if imob === nothing
        println("  no mobile temperature in the ladder; extend it upward"); break
    elseif imob == 1
        println("  lowest temperature is already mobile; extend the ladder downward"); break
    end
    Tlo, Thi = srt[imob-1].TK, srt[imob].TK
    if Thi - Tlo < TOL_K
        break
    end
    TKs = [Tlo + (Thi - Tlo) * j / (NREFINE + 1) for j in 1:NREFINE]
    @printf("  bracket [%.3f, %.3f] K -> refining at %s\n", Tlo, Thi, join(round.(TKs, digits=3), ", "))
end
close(csv)

srt = sort(results, by=x -> x.TK)
imob = findfirst(x -> x.moved >= THRESH, srt)
imono = findfirst(x -> x.nmono > 0.1, srt)
imob === nothing || imob == 1 ||
    @printf("%s: dimers freeze between %.3f K and %.3f K (T = %.5f–%.5f) at βμ = %.2f on a %d-sweep timescale\n",
            label, srt[imob-1].TK, srt[imob].TK, srt[imob-1].T, srt[imob].T, bm, N_SWEEPS)
imono === nothing || @printf("%s: monomer-rich (n_mono > 0.1) from %.3f K up\n", label, srt[imono].TK)

h5open(joinpath(outdir, "$label.h5"), "w") do f       # final configuration at every T, same format as anneal.jl
    a = HDF5.attributes(f)
    a["phase"] = phase; a["H0_meV"] = H0; a["betamu"] = bm; a["L"] = L; a["N_sweeps"] = N_SWEEPS
    a["source_dump"] = abspath(dumpfile); a["source_child"] = child
    g0 = create_group(f, "snapshots")
    for (k, x) in enumerate(srt)
        g = create_group(g0, lpad(k, 4, "0"))
        Carlo.write_checkpoint(x.mc, g)
        b = HDF5.attributes(g)
        b["sweep"] = N_SWEEPS; b["stage"] = "scan"; b["T"] = x.T; b["T_K"] = x.TK; b["betamu"] = bm
        b["energy_per_site"] = x.E; b["n_monomer"] = x.nmono; b["moved_frac"] = x.moved
    end
end
println("wrote $(joinpath(outdir, label)).csv and .h5")
