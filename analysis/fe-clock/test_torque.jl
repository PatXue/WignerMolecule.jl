# Check the patched clock_torque against a finite-difference derivative of
# total_energy under a global in-plane rotation.  Run after apply_torque_patch.sh:
#   julia --project=path/to/WignerMolecule.jl test_torque.jl
using WignerMolecule, Random
const WM = WignerMolecule

rot(s, a) = SpinVector(cos(a)*s[1] - sin(a)*s[2], sin(a)*s[1] + cos(a)*s[2], s[3])

ok = true
for (Jz, Jp, L) in ((0.42, 0.35, 8), (0.32, 0.9, 12), (1.3, 0.0, 6))
    mc = EtaMC(; Lx=L, Ly=L, etaparams=EtaParams(Jz, Jp), B=0.001)
    rng = MersenneTwister(7)
    for I in eachindex(mc.spins)
        v = randn(rng, 3); mc.spins[I] = SpinVector(v / sqrt(sum(abs2, v)))
    end
    s0 = copy(mc.spins.array)
    h = 1e-5
    mc.spins.array .= rot.(s0, h);  Ep = WM.total_energy(mc)
    mc.spins.array .= rot.(s0, -h); Em = WM.total_energy(mc)
    mc.spins.array .= s0
    fd, τ = (Ep - Em) / 2h, WM.clock_torque(mc)
    pass = isapprox(fd, τ; atol=1e-6 * L^2)
    global ok &= pass
    println("Jz=$Jz J+=$Jp L=$L   finite-diff $(round(fd, digits=8))   torque $(round(τ, digits=8))   ", pass ? "OK" : "MISMATCH")
end
# uniform in-plane state: torque must vanish (sum of nu = 0)
mc = EtaMC(; Lx=12, Ly=12, etaparams=EtaParams(0.42, 0.35))
fill!(mc.spins.array, SpinVector(cos(0.3), sin(0.3), 0))
println("uniform state torque: ", WM.clock_torque(mc), "  (should be ~1e-13)")
ok || error("torque test FAILED")
println("all OK")
