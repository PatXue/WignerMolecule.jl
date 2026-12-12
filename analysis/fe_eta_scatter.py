#!/usr/bin/env python3
"""
T=0.5 scatter over (J+, Jz): FE points classified by eta_eff (L=48..84)
relative to the JKKN boundaries 1/9 (cos 6theta relevant below) and 1/4
(vortices relevant above), with a 2-sigma band.  Non-FE points shown in grey
for context, labelled by their largest order parameter at L=84.

Usage: python3 fe_eta_scatter.py [T] [FE_JSON] [CACHE_JSON] [OUT_PNG]
"""
import json, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

T = float(sys.argv[1]) if len(sys.argv) > 1 else 0.5
FE = sys.argv[2] if len(sys.argv) > 2 else "fe-clock/T1_eta_full_diagram.json"
CACHE = sys.argv[3] if len(sys.argv) > 3 else "fe-clock/cache-full-diagram.json"
OUT = sys.argv[4] if len(sys.argv) > 4 else f"fe-clock/eta_scatter_T{T}.png"
LO, HI = 1 / 9, 1 / 4

fe = [x for x in json.load(open(FE)) if x["T"] == T]
fekeys = {(round(x["Jz"], 4), round(x["Jp"], 4)) for x in fe}

# context: all other points at this T, labelled by the largest OP at the largest L
rows = [r for r in json.load(open(CACHE)) if r["T"] == T]
best = {}
for r in rows:
    k = (round(r["Jz"], 4), round(r["Jp"], 4))
    if k not in best or r["L"] > best[k]["L"]:
        best[k] = r
ctx = []
for k, r in best.items():
    if k in fekeys:
        continue
    v = {o: r[f"sk_corr_{o}"][0] for o in ("fm", "stripe", "fe")}
    o = max(v, key=v.get)
    ctx.append((k[1], k[0], o if v[o] > 0.05 else "dis"))

def cls(x):
    e, s = x["eta"], 2 * x["seta"]
    if x["Jp"] == 0:
        return r"$J_+=0$: exact U(1), critical at any $\eta<1/4$"
    if e > HI + s:
        return "above 1/4: not critical FE (boundary / disordered)"
    if e + s < LO:
        return r"$\eta<1/9$: $\cos6\theta$ relevant ($\mathbb{Z}_6$ order as $L\to\infty$)"
    if e - s > LO:
        return r"$1/9<\eta<1/4$: critical window (emergent U(1))"
    return r"$\eta$ within $2\sigma$ of 1/9"

style = {
    r"$J_+=0$: exact U(1), critical at any $\eta<1/4$": ("#9467bd", "h"),
    r"$\eta<1/9$: $\cos6\theta$ relevant ($\mathbb{Z}_6$ order as $L\to\infty$)": ("#1f4e9c", "o"),
    r"$\eta$ within $2\sigma$ of 1/9": ("#e6a100", "D"),
    r"$1/9<\eta<1/4$: critical window (emergent U(1))": ("#d62728", "s"),
    "above 1/4: not critical FE (boundary / disordered)": ("0.35", "^"),
}
ctxstyle = {"fm": ("FM", "+"), "stripe": ("stripe", "x"), "dis": ("disordered", "."), "fe": ("FE but $\\langle m^2\\rangle_{84}<0.2$, not fitted", "1")}

fig, ax = plt.subplots(figsize=(8, 6.2), layout="constrained")
for o, (lab, mk) in ctxstyle.items():
    q = [c for c in ctx if c[2] == o]
    if q:
        ax.scatter([c[0] for c in q], [c[1] for c in q], marker=mk, s=28, color="0.7", lw=0.8,
                   label=f"not FE: {lab}")
for lab, (col, mk) in style.items():
    q = [x for x in fe if cls(x) == lab]
    if not q:
        continue
    bad = [x for x in q if x["chi2nu"] > 3]
    good = [x for x in q if x["chi2nu"] <= 3]
    ax.scatter([x["Jp"] for x in good], [x["Jz"] for x in good], marker=mk, s=60, color=col,
               edgecolor="k", lw=0.5, label=f"{lab}  (n={len(q)})")
    ax.scatter([x["Jp"] for x in bad], [x["Jz"] for x in bad], marker=mk, s=60, facecolor="none",
               edgecolor=col, lw=1.4)
ax.scatter([], [], marker="o", s=60, facecolor="none", edgecolor="k", lw=1.2,
           label=r"open marker: power-law fit $\chi^2/\nu>3$")
ax.set(xlabel="$J_+$", ylabel="$J_z$", xlim=(-0.08, 2.0), ylim=(-0.08, 2.08),
       title=rf"$T={T}$: FE points by $\eta_{{\rm eff}}$ ($\langle m^2_{{\rm FE}}\rangle\sim L^{{-\eta}}$, $L=48$–84)")
ax.legend(fontsize=7.5, loc="upper left", framealpha=0.95)
fig.savefig(OUT, dpi=150)
from collections import Counter
print("wrote", OUT, Counter(cls(x) for x in fe))
