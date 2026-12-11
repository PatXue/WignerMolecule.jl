"""VBS-point phase diagram (tentative), in (beta*mu, T) and (mu, T); T and mu in K (1 |J| = 478 K).  Same style as plot_fm_phase_diagrams_v6.py.
Data = those of phase_cartoons_all4_v3.py (vbs-anneal, L = 72, TI along beta*mu, ti_report.txt; the TI used the crystal itself):
  * monomer (AFM-AFE) / dimer coexistence: TI points (black), pchip in T; below 3.59 K dotted low-T asymptote
    beta*mu_c = a/t + 2 ln t + b (t = T/|J|, a, b fitted to the two lowest points); dotted from the last point (25.83 K) to the end point.
  * crystal melting: brackets from the VBS structure factor on the anneal rows, (beta*mu, T range):
    (-11.3, 20.08-22.94 K), (-5.0, 22.94-25.81 K) (bars); worm run (L = 24) shows the crystal survives to > 36 K at beta*mu = 33 (arrow).
  * end point NOT located: the data stop at T_ref = 28.7 K (n_m step there is as steep as at 25.8 K), so the line is drawn dotted to 28.7 K with an arrow.  AFM-AFE ordering T_c = 18.8 K (bracket 17.53-20.08 K) flat on the monomer side,
    meeting the first-order line.  Shading above the end point is a plain gradient.
Usage: python3 plot_vbs_phase_diagrams.py OUTDIR      (writes vbs_phase_diagram.{pdf,png}, vbs_phase_diagram_mu.{pdf,png}; no overwrite)
"""
import sys, os, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from scipy.interpolate import PchipInterpolator
out = sys.argv[1]
NAMES = ['vbs_phase_diagram_v2', 'vbs_phase_diagram_mu_v2']
for n in NAMES:
    for e in ('pdf', 'png'):
        if os.path.exists(os.path.join(out, n + '.' + e)): sys.exit('refusing to overwrite')
TK = 478.0
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'cm', 'font.size': 8,
                     'axes.linewidth': .6, 'xtick.major.size': 2, 'ytick.major.size': 2, 'pdf.fonttype': 42})
cM, cLiq, cC = (.8, .475, .655), (.902, .624, 0), (0, .447, .698)   # AFM-AFE purple, dimer liquid yellow, crystal blue
cPM = np.array([.93, .93, .93])
def tint(c, a=.25): return 1 - a * (1 - np.array(to_rgb(c)))
ti = np.array([(3.59, -68.21), (3.90, -63.16), (4.27, -58.05), (4.71, -52.89), (5.26, -47.81), (5.96, -42.76), (6.86, -37.68),
               (8.09, -32.26), (9.86, -27.20), (12.63, -22.04), (14.83, -19.15), (17.54, -16.42), (20.09, -14.22), (22.96, -12.31), (25.83, -10.79)])
Tt, Bt = ti[:, 0], ti[:, 1]
Pc = PchipInterpolator(Tt, Bt * Tt)                                   # mu_c(T) in K
t1, t2 = Tt[0] / TK, Tt[1] / TK
A = np.array([[1 / t1, 1], [1 / t2, 1]]); a, b = np.linalg.solve(A, [Bt[0] - 2 * np.log(t1), Bt[1] - 2 * np.log(t2)])
def mu_low(T): t = T / TK; return (a / t + 2 * np.log(t) + b) * T
EP = (-9.7, 28.7); EPmu = EP[0] * EP[1]      # top of the data (T_ref = 28.7 K): line continues, end point NOT located
BMA = np.linspace(-35, -5, 20)
NMA = np.array([1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, .99, .97, .86, .49, .16, .06, .02])   # n_m at 28.7 K (vbs-anneal)
from scipy.interpolate import PchipInterpolator as _P
_nm = _P(BMA, NMA)
def nm_of(x): return _nm(np.clip(x, -35, -5))
TCO = 18.8                                                           # AFM-AFE ordering T_c (flat) ; meets the line at:
TM_BR = [(-11.3, 20.08, 22.94), (-5.0, 22.94, 25.81)]
LOW = (33.3, 35.85)
def coex_mu(T):
    T = np.asarray(T, float)
    seg = Pc(Tt[-1]) + (EPmu - Pc(Tt[-1])) * (T - Tt[-1]) / (EP[1] - Tt[-1])
    return np.where(T < Tt[0], mu_low(np.maximum(T, 1e-3)), np.where(T <= Tt[-1], Pc(np.clip(T, Tt[0], Tt[-1])), seg))
# crystal melting curve T_m(beta*mu): from the coexistence line at the first bracket, through the bracket mid-points, to the lower bound
xm = [float(Pc(21.5) / 21.5)] + [p[0] for p in TM_BR] + [LOW[0]]
Tm_ = [21.5] + [(p[1] + p[2]) / 2 for p in TM_BR] + [LOW[1] + 1.5]
def Tmelt_bm(x): return np.interp(x, xm, Tm_)
def draw(mode, name):
    if mode == 'bm': x0, x1, y1 = -90, 40, 40; X = lambda mu, T: mu / T
    else:            x0, x1, y1 = -450, 120, 40; X = lambda mu, T: mu
    fig, ax = plt.subplots(figsize=(3.4, 2.65))
    GX, GY = np.meshgrid(np.linspace(x0, x1, 1000), np.linspace(.05, y1, 700))
    BM = GX if mode == 'bm' else GX / GY
    bd = coex_mu(np.minimum(GY, EP[1])) / GY
    sharp = (BM >= bd).astype(float)                                  # 1 = dimer side of the first-order line
    s_y = np.clip((GY - EP[1]) / 3.0, 0, 1); s_y = s_y * s_y * (3 - 2 * s_y)
    wl = (1 - s_y) * sharp + s_y * np.clip(1 - nm_of(BM), 0, 1)       # liquid weight: sharp line, then n_m(beta*mu) gradient
    img = wl[..., None] * tint(cLiq) + (1 - wl[..., None]) * tint(cPM, 1.0)
    ordered = (BM < bd) & (GY < TCO) & (GY <= EP[1])
    img = np.where(ordered[..., None], tint(cM), img)
    cr = (sharp > .5) & (GY < Tmelt_bm(BM))
    img = np.where(cr[..., None], tint(cC), img)
    ax.imshow(img, extent=(x0, x1, 0, y1), origin='lower', aspect='auto', interpolation='bilinear', zorder=0)
    ts = np.linspace(Tt[0], Tt[-1], 300)
    ax.plot(X(Pc(ts), ts), ts, 'k', lw=1.0, zorder=3)
    tl = np.linspace(0.6, Tt[0], 100); ax.plot(X(mu_low(tl), tl), tl, 'k', lw=1.0, ls=(0, (1, 1.3)), zorder=3)
    te = np.linspace(Tt[-1], EP[1], 20); ax.plot(X(coex_mu(te), te), te, 'k', lw=1.0, ls=(0, (1, 1.3)), zorder=3)
    ax.plot(X(Pc(Tt), Tt), Tt, 'o', ms=3, color='k', zorder=6)
    # AFM-AFE ordering: flat at T_c on the monomer side, meets the first-order line
    tcm = float(np.interp(TCO, Tt, Pc(Tt)))
    xs = np.array([x0, X(tcm, TCO) if mode == 'bm' else tcm])
    ax.plot(xs, [TCO, TCO], color=cM, lw=.9, zorder=3)
    ax.fill_between(xs, 17.53, 20.08, color=cM, alpha=.4, lw=0, zorder=2)
    # crystal melting: brackets, curve, lower-bound arrow
    xx = np.linspace(xm[0], xm[-1], 200); Tmm = Tmelt_bm(xx)
    mm = lambda xb, T: xb * T if mode == 'mu' else xb
    ax.plot(mm(xx, Tmm) if mode == 'mu' else xx, Tmm, color=cC, lw=1.0, zorder=3)
    for (xb, lo, hi) in TM_BR:
        c = (lo + hi) / 2; ax.errorbar(mm(xb, c), c, yerr=(hi - lo) / 2, fmt='o', ms=2.6, color=cC, capsize=1.5, lw=.9, zorder=6)
    lx = mm(LOW[0], LOW[1])
    if lx <= x1:
        ax.annotate('', (lx, LOW[1] + 3.5), (lx, LOW[1]), arrowprops=dict(arrowstyle='->', color=cC, lw=.9)); ax.plot(lx, LOW[1], '_', ms=6, mew=1.2, color=cC, zorder=6)
    ax.annotate('', (X(EPmu, EP[1] + 3.5), EP[1] + 3.5), (X(EPmu, EP[1]), EP[1]), arrowprops=dict(arrowstyle='->', color='k', lw=.8, ls=(0, (1, 1.3))), zorder=7)
    ax.text(x0 + (.22 if mode == 'bm' else .12) * (x1 - x0), 9, 'AFM-AFE\n(monomers)', ha='center', va='center', color=(.45, .2, .38))
    ax.text(x0 + .82 * (x1 - x0), 31, 'dimer liquid', ha='center', va='center', color=(.6, .4, 0))
    ax.text(x0 + (.22 if mode == 'bm' else .12) * (x1 - x0), 33, 'PM', ha='center', va='center', color='.3')
    ax.text(x0 + .80 * (x1 - x0), 9, 'VBS dimer\ncrystal', ha='center', va='center', color=(0, .3, .5))
    ax.set(xlim=(x0, x1), ylim=(0, y1), xlabel=r'$\beta\mu$' if mode == 'bm' else r'$\mu$ (K)', ylabel=r'$T$ (K)')
    fig.tight_layout(pad=.3)
    for e in ('pdf', 'png'): fig.savefig(os.path.join(out, name + '.' + e), dpi=300)
    plt.close(fig)
draw('bm', NAMES[0]); draw('mu', NAMES[1])
print('asymptote a=%.3f b=%.3f ; mu_c(T=0) = %.1f K' % (a, b, a * TK))
