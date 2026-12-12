"""FM-point beta*mu - T phase diagram, v4 (v3 + PM -> liquid gradient = 1 - n_m(beta*mu) measured at 12.58 K,
fm-anneal L = 72, pchip in beta*mu).
v3 (v2 + no triple-point marker, solid/dotted FM-PM line,
PM -> liquid drawn as a colour gradient; coexistence-point errors in beta*mu, 0.06-0.47, are below marker size).
v2 notes:  Temperatures in K only.
Inputs: fm_phase_map_v2.npy (fm_phase_diagram_v4.py: stable phase of M / L / C on a grid; liquid
beta*mu-integral sign fixed relative to v1) and fm_phase_points.npy (fm_phase_points.py: exact
boundary points at the anneal temperatures, where the n_d row integrals are data).
  * points: computed M/C (T < T_m) and M/L (T > T_m) coexistence; line: the grid boundary through them
    (interpolates the anneal rows in T), solid up to the last first-order point (9.15 K), dotted to the end point.
  * T_m = 4.08 K (TI, ti_free_energy.py) with an asymmetric error bar: +0.07 K (quadrature/finite size),
    -1.9 K (if the annealed liquid is glassy below ~3 K, its energy is too high; uniform shift up to -0.01 |J|).
  * end point (TCP / critical end point / critical point, unresolved) between 9.15 and 12.58 K; FM T_c = 11.55 K
    (pure spin model) bent into it; dotted PM / liquid crossover through n_m = 1/2 at 12.58 K (beta*mu = -0.88).
Usage: python3 plot_fm_phase_diagram_v4.py fm_phase_map_v2.npy fm_phase_points.npy OUTDIR
"""
import sys, os, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
src, srcp, out = sys.argv[1:4]
for ext in ('pdf', 'png'):
    p = os.path.join(out, 'fm_phase_diagram_v4.' + ext)
    if os.path.exists(p): sys.exit('refusing to overwrite ' + p)
d = np.load(src, allow_pickle=True).item(); P = np.load(srcp)
T = d['T'] * d['TK']; X = d['x']; S = d['stable']
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'cm', 'font.size': 8,
                     'axes.linewidth': .6, 'xtick.major.size': 2, 'ytick.major.size': 2, 'pdf.fonttype': 42})
cM, cL, cC = (0, .620, .451), (.902, .624, 0), (0, .447, .698)
x0, x1, y1 = -20, 50, 13.4
TTOP = 9.15                                   # last anneal T with a first-order n_m jump
TM, TM_HI, TM_LO = 4.08, 4.15, 2.16
EPT = (-0.6, 10.6)                            # end point: placed mid-bracket (9.15-12.58 K), position uncertain
TC = 11.55; NMH = (-0.88, 12.58)
# grid boundary of the monomer region
xb, tb = [], []
for i, t in enumerate(T):
    if t > TTOP + 1e-6: break
    j = np.where(S[i] != 0)[0]
    if len(j) == 0 or j[0] == 0: continue
    j = j[0]; xb.append(0.5 * (X[j - 1] + X[j])); tb.append(t)
xb, tb = np.array(xb), np.array(tb)
xb = np.convolve(np.r_[[xb[0]] * 4, xb, [xb[-1]] * 4], np.ones(9) / 9, 'valid')
# pin the curve to the exact points (remove grid offset): piecewise correction through them
pT, px, pC = P[:, 0], P[:, 1], P[:, 2]
use = pT <= TTOP + 1e-6
corr = np.interp(tb, pT[use], px[use] - np.interp(pT[use], tb, xb))
xb = xb + corr
lo = xb <= x1
fig, ax = plt.subplots(figsize=(3.4, 2.65))
# ---- background: one RGBA image (FM, crystal, and a PM -> liquid gradient above the end point)
from matplotlib.colors import to_rgb
def tint(c, a=.2): return 1 - a * (1 - np.array(to_rgb(c)))
cPM = np.array([.93, .93, .93])
xi = np.linspace(x0, EPT[0], 300)
Tord = TC - (TC - EPT[1]) * np.exp((xi - EPT[0]) / 2.3)          # FM / PM boundary bent into the end point
GX, GY = np.meshgrid(np.linspace(x0, x1, 900), np.linspace(0, y1, 600))
xbd = np.where(GY <= TTOP, np.interp(GY, tb, xb), EPT[0] + (xb[-1] - EPT[0]) * (EPT[1] - GY) / (EPT[1] - TTOP))
xbd = np.where(GY < tb[lo][0], x1 + 1, xbd)
below_ep = GY <= EPT[1]
fm = np.where(below_ep, GX < xbd, (GX < EPT[0]) & (GY < np.interp(GX, xi, Tord)))
cr = (~fm) & (GY < TM)
from scipy.interpolate import PchipInterpolator
BM_A = np.linspace(-20, 20, 20)                                   # fm-anneal beta*mu grid, T = 0.11 |J| = 12.58 K
NM_A = np.array([1, 1, 1, 1, 1, 1, .999, .99, .917, .529, .167, .055, .019, .007, .002, .001, 0, 0, 0, 0])
prof = 1 - PchipInterpolator(BM_A, NM_A)(np.clip(GX, -20, 20))   # 1 - n_m: liquid weight of the colour
s_y = np.clip((GY - EPT[1]) / 1.2, 0, 1); s_y = s_y * s_y * (3 - 2 * s_y)
w = 1 - (1 - prof) * s_y                                          # 1 = liquid colour, 0 = PM colour
img = (w[..., None] * tint(cL) + (1 - w[..., None]) * cPM)
img[fm] = tint(cM); img[cr] = tint(cC)
ax.imshow(img, extent=(x0, x1, 0, y1), origin='lower', aspect='auto', interpolation='bilinear', zorder=0)
# ---- lines
xl_, tl_ = xb[lo], tb[lo]
t_edge = tl_[0] + (tl_[1] - tl_[0]) * (x1 - xl_[0]) / (xl_[1] - xl_[0])   # extend the last bit to the axis edge
ax.plot(np.r_[x1, xl_], np.r_[t_edge, tl_], color='k', lw=1.0, zorder=3)
ax.plot([xb[-1], EPT[0]], [tb[-1], EPT[1]], color='k', lw=1.0, ls=(0, (1, 1.3)), zorder=3)
ks = xi <= -5
ax.plot(xi[ks], Tord[ks], color=cM, lw=.7, zorder=3)                     # FM/PM, n_m ~ 1: pure-spin T_c
ax.plot(xi[~ks], Tord[~ks], color=cM, lw=.9, ls=(0, (1, 1.3)), zorder=3)  # bend into the end point (inferred)
xt = float(np.interp(TM, tb, xb))
ax.plot([xt, x1], [TM, TM], color='k', lw=1.0, zorder=3)
ax.errorbar([45], [TM], yerr=[[TM - TM_LO], [TM_HI - TM]], fmt='none', ecolor=cC, elinewidth=.9, capsize=2, capthick=.9, zorder=5)
# ---- points
m = (px <= x1) & (pT <= TTOP + 1e-6)
ax.plot(px[m], pT[m], 'o', ms=3, color='k', zorder=6)
ax.plot(*EPT, 'o', ms=4, mfc='white', mec='k', mew=.8, zorder=7)
ax.annotate('?', EPT, xytext=(3, 1), textcoords='offset points', fontsize=7)
# ---- labels
ax.text(-10, 5.0, 'FM\n(monomers)', ha='center', va='center', color=(0, .42, .3))
ax.text(28, 2.4, 'VBS dimer\ncrystal', ha='center', va='center', color=(0, .3, .5))
ax.text(28, 8.0, 'dimer liquid', ha='center', va='center', color=(.6, .4, 0))
ax.text(-10, 12.5, 'PM', ha='center', va='center', color='.3')
ax.text(46.5, TM + 0.15, '$T_m$', fontsize=7, color=cC, va='bottom')
ax.set(xlim=(x0, x1), ylim=(0, y1), xlabel=r'$\beta\mu$', ylabel=r'$T$ (K)')
fig.tight_layout(pad=.3)
for ext in ('pdf', 'png'):
    fig.savefig(os.path.join(out, 'fm_phase_diagram_v4.' + ext), dpi=300)
print('triple point beta*mu ~ %.1f; points plotted:' % xt, np.round(np.c_[pT[m], px[m]], 2).tolist())
