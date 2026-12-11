#!/usr/bin/env python3
"""Analysis of the fe-torque job (clock-torque measurement of the Z6 anisotropy).

usage:  python3 fe_torque_analysis.py RESULTS_JSON [OUT_DIR]
        e.g. python3 fe_torque_analysis.py ../../eta-jobs/fe-torque.results.json fe-torque-out

For each (T, Jz, J+, L), the 12 runs with different starting angles are pooled and
    tau = a_s sin 6theta + a_c cos 6theta
is fitted by least squares on the pooled second moments, so F(theta) = -V6 cos 6theta + W6 sin 6theta
with V6 = a_s/6, W6 = -a_c/6.  W6 should vanish if a mirror pins the clock phase (check).
Errors: jackknife over the runs.  Then, per point:
    beta V6(L) ~ L^y6,   <m^2>(L) ~ L^-eta,   RG: y6 = 2 - 18 eta.
Also reports measured seconds per site per step (sweep + measure) for calibrating the walltime model.
"""
import json, sys, os
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

res_path = sys.argv[1]
out = sys.argv[2] if len(sys.argv) > 2 else "fe-torque-out"
os.makedirs(out, exist_ok=True)
tasks = json.load(open(res_path))

OBS = ["torque", "torque2", "tq_s6", "tq_c6", "s6", "c6", "s6s6", "c6c6", "s6c6", "m_abs", "sk_corr_fe"]
groups = defaultdict(list)
for t in tasks:
    p, r = t["parameters"], t["results"]
    if "tq_s6" not in r:
        continue
    key = (round(p["T"], 6), round(p["Jz"], 6), round(p["Jp"], 6))
    groups[(key, int(p["Lx"]))].append({o: r[o]["mean"] for o in OBS} | {"theta0": p.get("init_theta", np.nan),
                                   "tau_err": r["torque"]["error"], "tq_s6_err": r["tq_s6"]["error"]})

def coeffs(runs):
    M = {o: np.mean([r[o] for r in runs]) for o in OBS}
    A = np.array([[M["s6s6"], M["s6c6"]], [M["s6c6"], M["c6c6"]]])
    a_s, a_c = np.linalg.solve(A, [M["tq_s6"], M["tq_c6"]])
    return a_s / 6, -a_c / 6, M

def jack(runs):
    V, W, M = coeffs(runs)
    n = len(runs)
    if n < 3:
        return V, np.nan, W, np.nan, M
    jv = np.array([coeffs(runs[:i] + runs[i+1:])[:2] for i in range(n)])
    err = np.sqrt((n - 1) / n * ((jv - jv.mean(0))**2).sum(0))
    return V, err[0], W, err[1], M

rows = []
for (key, L), runs in sorted(groups.items()):
    T, Jz, Jp = key
    V, sV, W, sW, M = jack(runs)
    m2 = np.array([r["sk_corr_fe"] for r in runs])
    cover = np.hypot(np.mean([r["c6"] for r in runs]), np.mean([r["s6"] for r in runs]))
    rows.append(dict(T=T, Jz=Jz, Jp=Jp, L=L, n=len(runs), bV=V/T, sbV=sV/T, bW=W/T, sbW=sW/T,
                     m2=m2.mean(), sm2=m2.std(ddof=1)/np.sqrt(len(m2)) if len(m2) > 1 else np.nan,
                     sig_tau=np.sqrt(max(M["torque2"] - M["torque"]**2, 0)), cover=cover,
                     runs=runs))

def wfit(x, y, s):
    w = 1 / s**2
    X = np.vstack([np.ones_like(x), x]).T
    C = np.linalg.inv(X.T @ (w[:, None] * X))
    b = C @ X.T @ (w * y)
    chi2 = float(np.sum(w * (y - X @ b)**2))
    return b, np.sqrt(np.diag(C)), chi2, len(x) - 2

lines = ["# beta V6 = V6/T ; F(theta) = -V6 cos6theta + W6 sin6theta ; T in units of |J|",
         "# cover = |<e^{6i theta_m}>| pooled over runs (0 = full period sampled evenly)",
         f"{'T':>5} {'Jz':>6} {'J+':>5} {'L':>4} {'n':>3} {'betaV6':>11} {'err':>9} {'SNR':>6} {'betaW6':>10} {'err':>9}"
         f" {'<m2>':>8} {'sd(tau)/T':>9} {'cover':>6}"]
points = sorted({(r["T"], r["Jz"], r["Jp"]) for r in rows})
summary = {}
for pt in points:
    R = sorted([r for r in rows if (r["T"], r["Jz"], r["Jp"]) == pt], key=lambda r: r["L"])
    for r in R:
        lines.append(f"{r['T']:5.2f} {r['Jz']:6.3f} {r['Jp']:5.2f} {r['L']:4d} {r['n']:3d} {r['bV']:11.4g} {r['sbV']:9.2g}"
                     f" {abs(r['bV'])/r['sbV'] if r['sbV'] > 0 else np.nan:6.1f} {r['bW']:10.3g} {r['sbW']:9.2g}"
                     f" {r['m2']:8.4f} {r['sig_tau']/r['T']:9.3g} {r['cover']:6.2f}")
    s = {}
    if len(R) >= 3:
        L = np.array([r["L"] for r in R], float)
        lm, slm = np.log([r["m2"] for r in R]), np.array([r["sm2"] / r["m2"] for r in R])
        b, sb, chi2, nu = wfit(np.log(L), lm, slm)
        s["eta"], s["seta"], s["eta_chi2nu"] = -b[1], sb[1], chi2 / max(nu, 1)
        s["eta_local"] = [(np.sqrt(L[i]*L[i+1]), -(lm[i+1]-lm[i]) / np.log(L[i+1]/L[i])) for i in range(len(L)-1)]
        # profile fit of signed beta V6 = A L^y (A linear): keeps sizes where V6 has sunk into the noise
        V = np.array([r["bV"] for r in R]); sV = np.array([r["sbV"] for r in R]); w = 1 / sV**2
        ys = np.arange(-5, 4.0001, 0.01); chi = []
        for y in ys:
            f = L**y; A = np.sum(w * V * f) / np.sum(w * f * f); chi.append(np.sum(w * (V - A * f)**2))
        chi = np.array(chi); i = chi.argmin(); inside = ys[chi <= chi[i] + 1]
        s["y6"], s["y6_lo"], s["y6_hi"], s["y6_chi2nu"] = ys[i], inside.min(), inside.max(), chi[i] / max(len(L) - 2, 1)
        s["y6_lo_open"], s["y6_hi_open"] = inside.min() <= ys[0], inside.max() >= ys[-1]
        s["y6_pred"] = 2 - 18 * s["eta"]
        s["sy6_pred"] = 18 * s["seta"]
    summary[pt] = s
    if s:
        txt = f"   -> eta = {s['eta']:.4f} +- {s['seta']:.4f} (chi2/nu {s['eta_chi2nu']:.2f}); RG y6 = 2-18 eta = {s['y6_pred']:.2f} +- {s['sy6_pred']:.2f}"
        lo = "<-5" if s["y6_lo_open"] else f"{s['y6_lo']:.2f}"
        hi = ">4" if s["y6_hi_open"] else f"{s['y6_hi']:.2f}"
        txt += f";  measured y6 = {s['y6']:.2f}  [1 sigma: {lo}, {hi}]  (chi2/nu {s['y6_chi2nu']:.2f})"
        lines.append(txt)
        lines.append("      local eta: " + ", ".join(f"L~{l:.0f}: {e:.4f}" for l, e in s["eta_local"]))
    lines.append("")

# timing (Carlo stores per-sweep wall times as observables)
tl = [(int(t["parameters"]["Lx"]), (t["results"]["_ll_sweep_time"]["mean"] + t["results"]["_ll_measure_time"]["mean"])
       / t["parameters"]["Lx"]**2) for t in tasks if "_ll_sweep_time" in t["results"] and "tq_s6" in t["results"]]
if tl:
    lines.append("# timing: seconds per site per (sweep + measure); the walltime model assumed 6e-7")
    for L in sorted({l for l, _ in tl}):
        v = [x for l, x in tl if l == L]
        lines.append(f"  L={L}: {np.median(v):.3g}  (n={len(v)})")

open(os.path.join(out, "report.txt"), "w").write("\n".join(lines) + "\n")
print("\n".join(lines))

# ---- figure
cols = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#8c564b"]
fig, ax = plt.subplots(1, 4, figsize=(17, 4.2), constrained_layout=True)
for c, pt in zip(cols, points):
    R = sorted([r for r in rows if (r["T"], r["Jz"], r["Jp"]) == pt], key=lambda r: r["L"])
    lab = rf"$T={pt[0]:g}|J|,\ J_z={pt[1]:.3f},\ J_+={pt[2]:g}$"
    L = np.array([r["L"] for r in R]); V = np.array([abs(r["bV"]) for r in R]); sV = np.array([r["sbV"] for r in R])
    ok = V > 2 * sV
    ax[0].errorbar(L[ok], V[ok], sV[ok], fmt="o-", color=c, label=lab, capsize=2)
    ax[0].errorbar(L[~ok], np.maximum(V[~ok], 2 * sV[~ok]), fmt="v", mfc="none", color=c)  # 2 sigma upper bound
    s = summary[pt]
    if s.get("eta_local"):
        x, e = zip(*s["eta_local"])
        ax[1].plot(x, e, "o-", color=c)
    if "y6" in s:
        ax[2].errorbar(s["y6_pred"], s["y6"], [[s["y6"] - max(s["y6_lo"], -2.5)], [min(s["y6_hi"], 2.5) - s["y6"]]],
                       s["sy6_pred"], fmt="o", color=c, capsize=3)
    big = R[-1]["runs"]
    ax[3].errorbar([r["s6"] for r in big], [r["torque"] / pt[0] for r in big], [r["tau_err"] / pt[0] for r in big],
                   fmt="o", color=c, ms=4, capsize=1, label=f"L={R[-1]['L']}")
ax[0].set(xscale="log", yscale="log", xlabel="$L$", ylabel=r"$|V_6|/T$", title="Z6 amplitude (open ▽: 2σ upper bound)")
ax[0].legend(fontsize=7)
ax[1].axhline(1/9, ls="--", color="k", lw=0.8); ax[1].axhline(1/4, ls=":", color="k", lw=0.8)
ax[1].text(ax[1].get_xlim()[0], 1/9, " 1/9", va="bottom", fontsize=8); ax[1].text(ax[1].get_xlim()[0], 1/4, " 1/4", va="bottom", fontsize=8)
ax[1].set(xscale="log", xlabel="$L$ (geometric mean of pair)", ylabel=r"local $\eta$ from $\langle m^2\rangle$", title=r"$\eta_{\rm eff}(L)$")
lim = [-2.5, 2.5]
ax[2].plot(lim, lim, "k--", lw=0.8); ax[2].axhline(0, color="grey", lw=0.5); ax[2].axvline(0, color="grey", lw=0.5)
ax[2].set(xlim=lim, ylim=lim, xlabel=r"RG prediction $2-18\eta$", ylabel=r"measured $y_6$", title=r"$y_6>0$: $\cos6\theta$ relevant")
ax[3].set(xlabel=r"run mean $\langle\sin6\theta_m\rangle$", ylabel=r"run mean $\langle\tau\rangle/T$", title="per-run torque, largest L")
Lall = sorted({r["L"] for r in rows})
for a in ax[:2]:
    a.set_xticks(Lall); a.set_xticklabels([str(l) for l in Lall]); a.minorticks_off()
fig.savefig(os.path.join(out, "fe_torque.png"), dpi=130)
print("wrote", out)
