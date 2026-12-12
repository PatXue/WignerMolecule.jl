#!/usr/bin/env python3
"""
Map of the effective exponent eta_eff = -dln<m_FE^2>/dlnL (L = 48..84,
full-diagram) over the FE region.  Reads fe-clock/T1_eta_full_diagram.json,
written by fe_clock_tests.py.

Left: cell map at T=0.5 (cells drawn on the actual (J+, Jz) grid, value
printed; hatched = power-law fit chi2/nu > 3).  Right: eta_eff vs J+ for
each Jz at T=0.5 and T=1.0, with the 1/9 and 1/4 lines and the bare
spin-wave value T/(2 pi sqrt3 J) of the J+=0 model.

Usage: python3 fe_eta_map.py [IN_JSON] [OUT_PNG]
"""
import json, math, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm

IN = sys.argv[1] if len(sys.argv) > 1 else "fe-clock/T1_eta_full_diagram.json"
OUT = sys.argv[2] if len(sys.argv) > 2 else "fe-clock/eta_map.png"
d = json.load(open(IN))

fig = plt.figure(figsize=(14, 5.6), layout="constrained")
gs = fig.add_gridspec(1, 3, width_ratios=[1.35, 1, 1])

# ---- cell map, T = 0.5
ax = fig.add_subplot(gs[0])
o = [x for x in d if x["T"] == 0.5]
Jps = np.array(sorted(set(round(x["Jp"], 4) for x in o)))
Jzs = np.array(sorted(set(round(x["Jz"], 4) for x in o)))
# cells are drawn on an index grid (the J+ spacing is very uneven), labelled by value
E = np.full((len(Jzs), len(Jps)), np.nan)
C = np.full_like(E, np.nan)
for x in o:
    i, j = np.searchsorted(Jzs, round(x["Jz"], 4)), np.searchsorted(Jps, round(x["Jp"], 4))
    E[i, j], C[i, j] = x["eta"], x["chi2nu"]
levels = [0, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10, 1 / 9, 0.13, 0.16, 0.2, 0.25, 0.5, 1.0]
cmap = plt.get_cmap("viridis", len(levels) - 1)
norm = BoundaryNorm(levels, cmap.N)
m = ax.pcolormesh(np.arange(len(Jps) + 1) - 0.5, np.arange(len(Jzs) + 1) - 0.5,
                  np.ma.masked_invalid(E), cmap=cmap, norm=norm, edgecolors="w", linewidth=0.5)
for i in range(len(Jzs)):
    for j in range(len(Jps)):
        if np.isfinite(E[i, j]):
            ax.text(j, i, f"{E[i,j]:.3f}".lstrip("0"), ha="center", va="center", fontsize=6.5,
                    color="w" if E[i, j] < 0.13 else "k")
            if C[i, j] > 3:
                ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, hatch="///",
                                           edgecolor="0.85", lw=0))
ax.set_xticks(range(len(Jps)), [f"{v:g}" for v in Jps], rotation=60, fontsize=8)
ax.set_yticks(range(len(Jzs)), [f"{v:.2f}" for v in Jzs], fontsize=8)
ax.set(xlabel="$J_+$ (grid index; uneven spacing)", ylabel="$J_z$",
       title=r"$T=0.5$: $\eta_{\rm eff}$ from $\langle m_{\rm FE}^2\rangle\sim L^{-\eta}$, $L=48$–84"
             "\nhatched: power-law $\\chi^2/\\nu>3$; blank: not FE")
cb = fig.colorbar(m, ax=ax, ticks=levels, shrink=0.9)
cb.ax.set_yticklabels([f"{v:.3g}" if v != 1 / 9 else "1/9" for v in levels], fontsize=7)

# ---- eta vs J+ curves
for k, T in enumerate([0.5, 1.0]):
    ax = fig.add_subplot(gs[1 + k])
    o = [x for x in d if x["T"] == T]
    zs = sorted(set(round(x["Jz"], 4) for x in o))
    cm = plt.get_cmap("plasma")
    for n, z in enumerate(zs):
        q = sorted([x for x in o if round(x["Jz"], 4) == z], key=lambda x: x["Jp"])
        ax.errorbar([x["Jp"] for x in q], [x["eta"] for x in q], [x["seta"] for x in q],
                    fmt="o-", ms=3, lw=1, capsize=1.5, color=cm(n / max(1, len(zs) - 1) * 0.9),
                    label=f"$J_z$={z:.2f}")
    ax.axhspan(1 / 9, 1 / 4, color="0.88", zorder=0)
    ax.axhline(1 / 9, color="0.5", lw=0.7, ls="--"); ax.axhline(1 / 4, color="0.5", lw=0.7, ls="--")
    ax.text(0.02, 1 / 9, " 1/9", va="bottom", fontsize=8, color="0.4", transform=ax.get_yaxis_transform())
    ax.text(0.02, 1 / 4, " 1/4", va="bottom", fontsize=8, color="0.4", transform=ax.get_yaxis_transform())
    sw = T / (2 * math.pi * math.sqrt(3))
    ax.axhline(sw, color="k", lw=0.8, ls=":")
    ax.text(0.98, sw, r"$T/(2\pi\sqrt{3})$ (bare spin wave, $J_+=0$) ", ha="right", va="top", fontsize=7,
            transform=ax.get_yaxis_transform())
    ax.set(xlabel="$J_+$", ylabel=r"$\eta_{\rm eff}$", title=f"T={T}", ylim=(0, 0.3 if T == 0.5 else 0.45))
    ax.legend(fontsize=6.5, ncol=2, loc="upper left" if T == 0.5 else "upper right")
fig.savefig(OUT, dpi=150)
print("wrote", OUT)
