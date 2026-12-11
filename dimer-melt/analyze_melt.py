#!/usr/bin/env python3
"""Analyse melt.jl output: crystal-start vs rand_dimer-start branches vs T.

    python3 analyze_melt.py out        (or out_smoke)

Writes <dir>/analysis/melt_summary.{pdf,png,txt}.  Reads every
melt-*.results.json in <dir>; tasks from partial (merged) runs are fine.

Per point and L, plots vs T (K): energy per site, crystal order parameter,
n_monomer, with both starts.  Crystal order parameter (same Fourier
correlators as dimer-jobs, summed over the three star members):
  VBS    : dimer S(3K/4)  (sk_corr_part_K{,2,3})
  zigzag : dimer S(M/2)   (sk_corr_half_M{,2,3})
(saturation depends on L and on which star members the domain picks; the
summary uses half of the crystal-start branch's maximum as the threshold)
The text summary gives, per branch, the lowest T where the order parameter
has fallen below half its maximum (crystal start: "melts") and the highest T
where it is above half its maximum (rand_dimer start: "orders").  If the two
branches agree within a grid step, that is T_melt; otherwise T_melt lies in
between (hysteresis).  Inside a hysteresis window the "lower E" column does
NOT decide which branch is in equilibrium (the crystal always has the lower
energy); that needs longer runs, or integrating E(T) to compare free energies.
"""
import glob, json, os, sys
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

KELVIN = {"fm": 114.37, "stripe": 436.0, "vbs": 478.0, "afmfe": 383.0}  # |J|/k_B per point
ORDER = {"vbs": ("sk_corr_part_K", "sk_corr_part_K2", "sk_corr_part_K3"),
         "zigzag": ("sk_corr_half_M", "sk_corr_half_M2", "sk_corr_half_M3")}
CRYSTAL = {"fm": "vbs", "stripe": "vbs", "vbs": "vbs", "afmfe": "zigzag"}
POINT_ORDER = ["fm", "stripe", "vbs", "afmfe"]


def cx(x):
    if isinstance(x, dict):
        return complex(x["re"], x["im"])
    if isinstance(x, list):
        return [cx(y) for y in x]
    return x


def scal(r, k):
    v = np.real(np.array(cx(r[k]["mean"]))).ravel()
    e = np.real(np.array(cx(r[k].get("error", 0.0)))).ravel()
    return float(v[0]), float(e[0]) if e.size else 0.0


def mat_order(r, keys):
    tot = 0.0
    for k in keys:
        a = np.real(np.array(cx(r[k]["mean"])))
        tot += float(np.max(np.diag(a))) if a.ndim == 2 else float(a)
    return tot


def load(d):
    rows = []
    files = sorted(glob.glob(os.path.join(d, "melt-*.results.json")))
    if not files:
        sys.exit(f"no melt-*.results.json in {d}  (run `./run_local.sh merge` for partial results)")
    for f in files:
        for t in json.load(open(f)):
            p, r = t["parameters"], t["results"]
            if "Energy" not in r:
                continue
            pt = p["point"]
            E, dE = scal(r, "Energy")
            nm, _ = scal(r, "n_monomer")
            rows.append(dict(point=pt, L=int(p["Lx"]), T=float(p["T"]),
                             TK=float(p["T"]) * KELVIN[pt], init=str(p["init_type"]),
                             E=E, dE=dE, nm=nm,
                             order=mat_order(r, ORDER[CRYSTAL[pt]])))
    return rows


def branch_summary(TK, op, rising, sat):
    """lowest T with op < sat/2 (falling) or highest T with op > sat/2 (rising);
    sat = saturated order of the crystal-start branch."""
    if len(op) == 0 or sat <= 0:
        return None
    half = 0.5 * sat
    if rising:
        above = TK[op > half]
        return above.max() if above.size else None
    below = TK[op < half]
    return below.min() if below.size else None


def main():
    d = sys.argv[1] if len(sys.argv) > 1 else "out"
    rows = load(d)
    groups = defaultdict(list)
    for r in rows:
        groups[(r["point"], r["L"])].append(r)
    keys = sorted(groups, key=lambda k: (POINT_ORDER.index(k[0]), k[1]))

    outd = os.path.join(d, "analysis")
    os.makedirs(outd, exist_ok=True)
    fig, axes = plt.subplots(len(keys), 3, figsize=(10, 2.4 * len(keys)), squeeze=False)
    lines = []
    for i, (pt, L) in enumerate(keys):
        g = groups[(pt, L)]
        cr = CRYSTAL[pt]
        lines.append(f"== {pt}  L={L}  (crystal = {cr}, {KELVIN[pt]} K per |J|)")
        lines.append(f"{'T [K]':>7} {'T/|J|':>7} | {'E ('+cr+' start)':>18} {'order':>6} {'n_m':>6} |"
                     f" {'E (rand_dimer)':>18} {'order':>6} {'n_m':>6} | lower E")
        by = {init: sorted([r for r in g if r["init"] == init], key=lambda r: r["T"])
              for init in (cr, "rand_dimer")}
        Ts = sorted({r["T"] for r in g})
        for T in Ts:
            a = next((r for r in by[cr] if r["T"] == T), None)
            b = next((r for r in by["rand_dimer"] if r["T"] == T), None)
            fa = f"{a['E']:9.5f}±{a['dE']:.1e} {a['order']:6.3f} {a['nm']:6.3f}" if a else " " * 32
            fb = f"{b['E']:9.5f}±{b['dE']:.1e} {b['order']:6.3f} {b['nm']:6.3f}" if b else " " * 32
            low = ""
            if a and b:
                diff = a["E"] - b["E"]
                err = np.hypot(a["dE"], b["dE"])
                low = "same" if abs(diff) < 3 * err + 1e-5 else (cr if diff < 0 else "rand_dimer")
            lines.append(f"{T * KELVIN[pt]:7.2f} {T:7.4f} | {fa} | {fb} | {low}")
        TKa = np.array([r["TK"] for r in by[cr]]); opa = np.array([r["order"] for r in by[cr]])
        TKb = np.array([r["TK"] for r in by["rand_dimer"]]); opb = np.array([r["order"] for r in by["rand_dimer"]])
        sat = float(np.max(opa)) if opa.size else 0.0
        m = branch_summary(TKa, opa, rising=False, sat=sat)
        o = branch_summary(TKb, opb, rising=True, sat=sat)
        lines.append(f"   {cr} start melts at (first T with order < sat/2): "
                     + (f"{m:.2f} K" if m is not None else "not within grid"))
        lines.append("   rand_dimer start orders up to (last T with order > sat/2): "
                     + (f"{o:.2f} K" if o is not None else "never orders"))
        lines.append("")

        for j, (key, lab) in enumerate([("E", "E / site [|J|]"), ("order", f"{cr} order"), ("nm", "$n_m$")]):
            ax = axes[i, j]
            for init, mk, c in ((cr, "o-", "C0"), ("rand_dimer", "s--", "C3")):
                rr = by[init]
                ax.plot([r["TK"] for r in rr], [r[key] for r in rr], mk, ms=3, color=c,
                        label=f"{init} start")
            ax.set_xlabel("T [K]")
            ax.set_ylabel(lab)
            if j == 0:
                ax.set_title(f"{pt}, L={L}", loc="left", fontsize=9)
            if i == 0 and j == 1:
                ax.legend(fontsize=7)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(outd, f"melt_summary.{ext}"), dpi=150)
    txt = "\n".join(lines)
    open(os.path.join(outd, "melt_summary.txt"), "w").write(txt + "\n")
    print(txt)
    print(f"wrote {outd}/melt_summary.{{pdf,png,txt}}")


if __name__ == "__main__":
    main()
