#!/usr/bin/env bash
# Adds the clock-torque measurement to EtaMC.
#
#   usage:  bash apply_torque_patch.sh [path/to/WignerMolecule.jl]
#           (default: the repo this script sits in, i.e. ../..)
#
# What it changes (all opt-in; old job files behave exactly as before):
#   src/EtaMC/mc.jl     new field EtaMC.lite::Bool, set from task param :lite_measure (default false)
#   src/EtaMC/common.jl init!:    :fe init takes optional param :init_theta (in-plane angle);
#                                 without it the old (0,1,0) state is used unchanged
#                       measure!: always measures the torque/clock observables below;
#                                 if lite, returns before the chirality / FFT block
#   src/EtaMC/energy.jl new function clock_torque(mc)
#
# Torque:  tau = dH(R_a eta)/da |_{a=0} = 4 J+ sum_<ij> Im(nu_ij eta+_i eta+_j)
# (same bond/nu convention as half_energy).  Exact identity F'(theta) = <tau | theta_m = theta>.
# New observables (theta = arg(m_x + i m_y), s6 = sin 6theta, c6 = cos 6theta):
#   torque, torque2, tq_s6, tq_c6, s6, c6, s6s6, c6c6, s6c6, m_abs
#
# Idempotent: refuses to patch a file twice.  Backups go to <file>.pre-torque.
set -euo pipefail
REPO="${1:-$(cd "$(dirname "$0")/../.." && pwd)}"
D="$REPO/src/EtaMC"
for f in mc.jl common.jl energy.jl; do [[ -f "$D/$f" ]] || { echo "missing $D/$f"; exit 1; }; done

python3 - "$D" <<'PY'
import sys, os, shutil
D = sys.argv[1]
MARK = "# [torque-patch]"

def patch(fname, edits):
    p = os.path.join(D, fname)
    src = open(p).read()
    if MARK in src:
        print(f"{fname}: already patched, skipping"); return
    for old, new in edits:
        n = src.count(old)
        if n != 1:
            sys.exit(f"{fname}: expected exactly one match for\n---\n{old}\n--- found {n}; aborting, nothing written for this file")
        src = src.replace(old, new)
    shutil.copy(p, p + ".pre-torque")
    open(p, "w").write(src)
    print(f"{fname}: patched (backup {fname}.pre-torque)")

patch("mc.jl", [
("""    chis::Matrix{ComplexF64}
    corr_rad::Int
end""",
"""    chis::Matrix{ComplexF64}
    corr_rad::Int
    lite::Bool      # [torque-patch] skip chirality/FFT observables in measure!
end"""),
("""    Lx=24, Ly=24, corr_rad=0)""",
"""    Lx=24, Ly=24, corr_rad=0, lite=false)"""),
("""        Matrix{ComplexF64}(undef, Lx, Ly),
        corr_rad
    )""",
"""        Matrix{ComplexF64}(undef, Lx, Ly),
        corr_rad, lite
    )"""),
("""    corr_rad = get(params, :corr_rad, 0)

    return EtaMC(; T, init_T, annealT, B, algtype, Lx, Ly, etaparams, corr_rad)""",
"""    corr_rad = get(params, :corr_rad, 0)
    lite = get(params, :lite_measure, false)    # [torque-patch]

    return EtaMC(; T, init_T, annealT, B, algtype, Lx, Ly, etaparams, corr_rad, lite)"""),
])

patch("common.jl", [
("""    elseif init_type == :fe
        for I in eachindex(mc.spins)
            mc.spins[I] = SpinVector(0, 1, 0)
        end""",
"""    elseif init_type == :fe
        θ0 = get(params, :init_theta, nothing)    # [torque-patch]
        s0 = isnothing(θ0) ? SpinVector(0, 1, 0) : SpinVector(cos(θ0), sin(θ0), 0)
        for I in eachindex(mc.spins)
            mc.spins[I] = s0
        end"""),
("""    measure!(ctx, :Energy4, E^4)
""",
"""    measure!(ctx, :Energy4, E^4)

    # [torque-patch] clock torque: F'(θ) = <τ | θ_m = θ>
    τ = clock_torque(mc)
    mp = complex(mag_v[1], mag_v[2])
    θm = angle(mp)
    s6, c6 = sincos(6θm)
    measure!(ctx, :torque, τ)
    measure!(ctx, :torque2, τ^2)
    measure!(ctx, :tq_s6, τ * s6)
    measure!(ctx, :tq_c6, τ * c6)
    measure!(ctx, :s6, s6)
    measure!(ctx, :c6, c6)
    measure!(ctx, :s6s6, s6^2)
    measure!(ctx, :c6c6, c6^2)
    measure!(ctx, :s6c6, s6 * c6)
    measure!(ctx, :m_abs, abs(mp))
    mc.lite && return nothing
"""),
])

patch("energy.jl", [
("""# Calculate the total energy of MC
function total_energy(mc::EtaMC)""",
"""# [torque-patch] dH(R_α η)/dα at α=0 for a global in-plane rotation R_α.
# Only the J+ term breaks U(1): η+η+ -> e^{2iα} η+η+, so
#   τ = 4 J+ Σ_<ij> Im(ν_ij η+_i η+_j)     (bonds/ν as in half_energy)
function clock_torque(mc::EtaMC)
    t = 0.0
    for I in eachindex(mc.spins)
        x, y = Tuple(I)
        s = mc.spins[x, y]
        sp = s[1] + 1.0im*s[2]
        nns = ((x+1, y), (x-1, y+1), (x, y-1))
        for j in eachindex(nns)
            sj = mc.spins[nns[j]...]
            t += imag(ω^(j-1) * sp * (sj[1] + 1.0im*sj[2]))
        end
    end
    return 4 * mc.params.Jp * t
end

# Calculate the total energy of MC
function total_energy(mc::EtaMC)"""),
])
PY
echo "done.  Check with:  julia --project=$REPO $(dirname "$0")/test_torque.jl"
