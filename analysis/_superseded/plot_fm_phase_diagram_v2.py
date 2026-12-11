"""FM-point beta*mu - T phase diagram, v2.  Temperatures in K only.
Inputs: fm_phase_map_v2.npy (fm_phase_diagram_v2.py: stable phase of M / L / C on a grid; liquid
beta*mu-integral sign fixed relative to v1) and fm_phase_points.npy (fm_phase_points.py: exact
boundary points at the anneal temperatures, where the n_d row integrals are data).
  * points: computed M/C (T < T_m) and M/L (T > T_m) coexistence; line: the grid boundary through them
    (interpolates the anneal rows in T), solid up to the last first-order point (9.15 K), dotted to the end point.
  * T_m = 4.08 K (TI, ti_free_energy.py) with an asymmetric error bar: +0.07 K (quadrature/finite size),
    -1.9 K (if the annealed liquid is glassy below ~3 K, its energy is too high; uniform shift up to -0.01 |J|).
  * end point (TCP / critical end point / critical point, unresolved) between 9.15 and 12.58 K; FM T_c = 11.55 K
    (pure spin model) bent into it; dotted PM / liquid crossover through n_m = 1/2 at 12.58 K (beta*mu = -0.88).
Usage: python3 plot_fm_phase_diagram_v2.py fm_phase_map_v2.npy fm_phase_points.npy OUTDIR
"""
import sys, os, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
src, srcp, out = sys.argv[1:4]
for ext in ('pdf', 'png'):
    p = os.path.join(out, 'fm_phase_diagram_v2.' + ext)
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
# ---- fills
k_ep = np.argmin(abs(tb - TTOP))
xi = np.linspace(x0, EPT[0], 200)
Tord = TC - (TC - EPT[1]) * np.exp((xi - EPT[0]) / 2.3)          # FM / PM boundary bent into the end point
cross_y = np.linspace(EPT[1], y1, 50)
cross_x = EPT[0] + (NMH[0] - EPT[0]) * (cross_y - EPT[1]) / (NMH[1] - EPT[1])
tmin = tb[lo][0]
polyM = np.r_[np.c_[[x0, x1, x1], [0, 0, tmin]], np.c_[xb[lo], tb[lo]], [[EPT[0], EPT[1]]], np.c_[xi[::-1], Tord[::-1]]]
ax.fill(*polyM.T, color=cM, alpha=.2, lw=0)
cr = lo & (tb <= TM); lq = tb >= TM
ax.fill(*np.r_[np.c_[xb[cr], tb[cr]], [[x1, TM], [x1, tmin]]].T, color=cC, alpha=.2, lw=0)
ax.fill(*np.r_[np.c_[xb[lq], tb[lq]], [list(EPT)], np.c_[cross_x, cross_y], [[x1, y1], [x1, TM]]].T,
        color=cL, alpha=.2, lw=0)
# ---- lines
ax.plot(xb[lo], tb[lo], color='k', lw=1.0, zorder=3)
ax.plot([xb[-1], EPT[0]], [tb[-1], EPT[1]], color='k', lw=1.0, ls=(0, (1, 1.3)), zorder=3)
ax.plot(xi, Tord, color=cM, lw=1.0, ls=(0, (3, 1.6)), zorder=3)
ax.plot(cross_x, cross_y, color='.4', lw=.8, ls=(0, (1, 1.3)), zorder=3)
xt = float(np.interp(TM, tb, xb))
ax.plot([xt, x1], [TM, TM], color='k', lw=1.0, zorder=3)
ax.errorbar([45], [TM], yerr=[[TM - TM_LO], [TM_HI - TM]], fmt='none', ecolor=cC, elinewidth=.9, capsize=2, capthick=.9, zorder=5)
# ---- points
m = (px <= x1) & (pT <= TTOP + 1e-6)
ax.plot(px[m & (pC == 1)], pT[m & (pC == 1)], 'o', ms=3, color='k', zorder=6)
ax.plot(px[m & (pC == 0)], pT[m & (pC == 0)], 'o', ms=3, color='k', zorder=6)
ax.plot(*NMH, 's', ms=2.8, color='.4', zorder=6)
ax.plot(*EPT, 'o', ms=4, mfc='white', mec='k', mew=.8, zorder=7)
ax.annotate('?', EPT, xytext=(3, 1), textcoords='offset points', fontsize=7)
ax.plot([xt], [TM], 'D', ms=3.3, mfc='white', mec='k', mew=.8, zorder=7)
ax.annotate('?', (xt, TM), xytext=(-8, 2), textcoords='offset points', fontsize=7)
# ---- labels
ax.text(-10, 5.0, 'FM\n(monomers)', ha='center', va='center', color=(0, .42, .3))
ax.text(28, 2.4, 'VBS dimer\ncrystal', ha='center', va='center', color=(0, .3, .5))
ax.text(28, 8.0, 'dimer liquid', ha='center', va='center', color=(.6, .4, 0))
ax.text(-10, 12.5, 'PM', ha='center', va='center', color='.3')
ax.text(46.5, TM + 0.15, '$T_m$', fontsize=7, color=cC, va='bottom')
ax.set(xlim=(x0, x1), ylim=(0, y1), xlabel=r'$\beta\mu$', ylabel=r'$T$ (K)')
fig.tight_layout(pad=.3)
for ext in ('pdf', 'png'):
    fig.savefig(os.path.join(out, 'fm_phase_diagram_v2.' + ext), dpi=300)
print('triple point beta*mu ~ %.1f; points plotted:' % xt, np.round(np.c_[pT[m], px[m]], 2).tolist())
