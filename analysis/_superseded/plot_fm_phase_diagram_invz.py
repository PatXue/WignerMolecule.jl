"""FM-point phase diagram with 1/z = exp(-beta*mu) on a LINEAR horizontal axis (for fun; copy of plot_fm_phase_diagram_z.py); otherwise identical to
plot_fm_phase_diagrams_v5.py.  Writes fm_phase_diagram_invz.{pdf,png}.
Original header:
FM-point phase diagram v5, in (beta*mu, T) and in (mu, T); temperatures and mu in K.
Changes from v4 / mu-v1 (after the beta*mu-tempering scan bmpt_scan.jl, L = 24 and 48, 9.5-12 K):
  * FM / PM line from data: Binder-cumulant crossings (L = 24 vs 48), U* ~ 0.6 (2D Ising):
      9.5 K -> beta*mu = -1.21, 10.0 -> -1.48, 10.5 -> -1.99, 11.0 -> -2.84 (11.5 K: below -3).
    Curve: T = Tc - A exp(beta*mu / w) fitted to them (Tc = 11.55 K, pure spin model), pchip through the points.
  * no first-order behaviour at 9.5-12 K: <n_m>(beta*mu) identical at L = 24 and 48, var(n_m) ratio 3.8-4.4 (= N ratio).
    So the end point (TCP or CEP) is below 9.5 K; placed (open circle, "?") at 8.2 K between the last first-order
    point (6.86 K) and the lowest continuous FM point (9.5 K).  The 9.15 K "coexistence" point (coarse anneal grid) is dropped.
  * M boundary: pchip in T of mu_c through the exact TI points (fm_phase_points), low-T asymptote below 0.29 K
    (mu_c = 2 de + 2 T ln T + b T, de = e_C - e_M), solid to 6.86 K, dotted to the end point.
  * PM -> liquid shading: 1 - n_m(beta*mu, T) measured (bmpt L = 48 at 9.5-12 K inside beta*mu in [-3, 1.5];
    fm-anneal 12.58 K row outside and above).
  * T_m = 4.08 K, error bar +0.07 / -1.92 K as before.
Usage: python3 plot_fm_phase_diagrams_v5.py fm_phase_points.npy BMPT48_DIR OUTDIR
Writes fm_phase_diagram_v5.{pdf,png} (beta*mu) and fm_phase_diagram_mu_v2.{pdf,png} (mu); refuses to overwrite.
"""
import sys, os, glob, re, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from scipy.interpolate import PchipInterpolator
srcp, bdir, out = sys.argv[1:4]
NAMES = ['fm_phase_diagram_invz']
for nm_ in NAMES:
    for ext in ('pdf', 'png'):
        p = os.path.join(out, nm_ + '.' + ext)
        if os.path.exists(p): sys.exit('refusing to overwrite ' + p)
TK = 114.37
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'cm', 'font.size': 8,
                     'axes.linewidth': .6, 'xtick.major.size': 2, 'ytick.major.size': 2, 'pdf.fonttype': 42})
cM, cL, cC = (0, .620, .451), (.902, .624, 0), (0, .447, .698)
cPM = np.array([.93, .93, .93])
def tint(c, a=.2): return 1 - a * (1 - np.array(to_rgb(c)))
TM, TM_HI, TM_LO = 4.08, 4.15, 2.16
TC = 11.55
TSOL = 0.06 * TK                             # 6.862 K: last first-order M/L point kept
FMP = np.array([(-2.84, 11.0), (-1.99, 10.5), (-1.48, 10.0), (-1.21, 9.5)])   # Binder crossings (beta*mu, T)
EPTb = (-0.3, 8.2)                           # end point, placed between 6.86 and 9.5 K (unresolved)
DE = -0.284174 - (-0.4999); MU0 = 2 * DE * TK
# ---- M boundary mu_b(T)
P = np.load(srcp); pT, px = P[:, 0], P[:, 1]
use = pT <= TSOL + 1e-6
pp = np.argsort(pT[use]); Tp, Mp = pT[use][pp], (px[use] * pT[use])[pp]
Pb = PchipInterpolator(Tp, Mp)
t1, m1 = Tp[0], Mp[0]; tj, mj = t1 / TK, m1 / TK
bb = (mj - 2 * DE - 2 * tj * np.log(tj)) / tj
ta = np.linspace(1e-6, t1, 200); ma = (2 * DE + 2 * (ta / TK) * np.log(ta / TK) + bb * ta / TK) * TK
tsol = np.linspace(t1, TSOL, 400)
tb_all = np.r_[0.0, ta[1:-1], tsol]; mb_all = np.r_[MU0, ma[1:-1], Pb(tsol)]
EPT_mu = EPTb[0] * EPTb[1]; MSOL = float(Pb(TSOL))
def mu_bd(T):                               # boundary below the end point (solid part + dotted segment)
    T = np.asarray(T, float)
    seg = MSOL + (EPT_mu - MSOL) * (T - TSOL) / (EPTb[1] - TSOL)
    return np.where(T <= TSOL, np.interp(T, tb_all, mb_all), seg)
# ---- FM / PM line T(beta*mu)
c = np.polyfit(FMP[:, 0], np.log(TC - FMP[:, 1]), 1); w, A = 1 / c[0], np.exp(c[1])
print('FM line fit: Tc - T = %.3f exp(bm / %.3f); residuals (K):' % (A, w),
      np.round(TC - A * np.exp(FMP[:, 0] / w) - FMP[:, 1], 3).tolist(), '; T(bm=-3) = %.2f K' % (TC - A * np.exp(-3 / w)))
xfit = np.linspace(-60, -3.4, 60)
Pfm = PchipInterpolator(np.r_[xfit, FMP[:, 0]], np.r_[TC - A * np.exp(xfit / w), FMP[:, 1]])
xs_fm = np.linspace(-60, FMP[-1, 0], 1500); Ts_fm = Pfm(xs_fm)
xs_dot = np.linspace(FMP[-1, 0], EPTb[0], 50); Ts_dot = FMP[-1, 1] + (EPTb[1] - FMP[-1, 1]) * (xs_dot - FMP[-1, 0]) / (EPTb[0] - FMP[-1, 0])
xo = np.r_[xs_fm, xs_dot[1:]]; To = np.r_[Ts_fm, Ts_dot[1:]]            # whole FM / PM curve, x increasing
# ---- measured n_m(beta*mu, T) above the end point
BM_A = np.linspace(-20, 20, 20)
NM_A = np.array([1, 1, 1, 1, 1, 1, .999, .99, .917, .529, .167, .055, .019, .007, .002, .001, 0, 0, 0, 0])   # 12.58 K anneal
rows_T, rows = [], []
for f in sorted(glob.glob(os.path.join(bdir, 'bmpt-fm-T*K-L48.csv')), key=lambda s: float(re.search(r'T([\d.]+)K', s).group(1))):
    hdr = [l for l in open(f) if l.startswith('sweep')][0].strip().split(',')
    Ad = np.array([[float(x) for x in l.split(',')] for l in open(f) if l[0].isdigit()])
    bm = np.array([float(x) for l in open(f) if l.startswith('# betamu') for x in l.split('=')[1].split()])
    nm = np.array([Ad[:, hdr.index('nm_%d' % k)].mean() for k in range(1, len(bm) + 1)])
    out_ = (BM_A < bm[0] - 1) | (BM_A > bm[-1] + 1)
    xx = np.r_[BM_A[out_ & (BM_A < 0)], bm, BM_A[out_ & (BM_A > 0)]]; yy = np.r_[NM_A[out_ & (BM_A < 0)], nm, NM_A[out_ & (BM_A > 0)]]
    rows_T.append(float(re.search(r'T([\d.]+)K', f).group(1))); rows.append(PchipInterpolator(xx, yy))
rows_T.append(12.58); rows.append(PchipInterpolator(BM_A, NM_A))
rows_T = np.array(rows_T)
def nm_of(x, T):
    x = np.clip(x, -20, 20); V = np.array([r(x) for r in rows])            # (nrows, ...)
    Tc_ = np.clip(T, rows_T[0], rows_T[-1]); i = np.clip(np.searchsorted(rows_T, Tc_) - 1, 0, len(rows_T) - 2)
    f = (Tc_ - rows_T[i]) / (rows_T[i + 1] - rows_T[i])
    lo = np.take_along_axis(V, i[None], 0)[0]; hi = np.take_along_axis(V, (i + 1)[None], 0)[0]
    return np.clip(lo + f * (hi - lo), 0, 1)

def draw(mode, fname):
    if mode == 'z': x0, x1, y1, X = 0, 20, 13.4, lambda m, T: np.exp(np.clip(-m / np.maximum(T, 1e-9), -700, 700))
    elif mode == 'bm': x0, x1, y1, X = -20, 50, 13.4, lambda m, T: m / np.maximum(T, 1e-9)
    else:            x0, x1, y1, X = -70, 60, 13.4, lambda m, T: m
    fig, ax = plt.subplots(figsize=(3.4, 2.65))
    GX, GY = np.meshgrid(np.linspace(x0, x1, 1000), np.linspace(1e-3, y1, 700))
    BMg = -np.log(np.maximum(GX, 1e-300)) if mode == 'z' else (GX if mode == 'bm' else GX / GY)                                  # beta*mu of each pixel
    below = GY <= EPTb[1]
    bd = mu_bd(np.minimum(GY, EPTb[1])) / GY                              # boundary in beta*mu
    fm_below = BMg < bd
    fm_above = (BMg < EPTb[0]) & (GY < np.interp(BMg, xo, To, left=TC))
    fm = np.where(below, fm_below, fm_above)
    cr = (~fm) & (GY < TM)
    prof = 1 - nm_of(BMg, np.maximum(GY, EPTb[1]))
    s_y = np.clip((GY - EPTb[1]) / 1.2, 0, 1); s_y = s_y * s_y * (3 - 2 * s_y)
    wgt = 1 - (1 - prof) * s_y
    img = wgt[..., None] * tint(cL) + (1 - wgt[..., None]) * cPM
    img[fm] = tint(cM); img[cr] = tint(cC)
    ax.imshow(img, extent=(x0, x1, 0, y1), origin='lower', aspect='auto', interpolation='bilinear', zorder=0)
    # M boundary: solid to TSOL, dotted to EPT; low-T asymptote dotted
    ts = np.linspace(t1, TSOL, 400)
    ax.plot(X(Pb(ts), ts), ts, color='k', lw=1.0, zorder=3)
    tl = ta[ta > 0.05 if mode == 'mu' else ta > 0.15]
    ax.plot(X(np.interp(tl, tb_all, mb_all), tl), tl, color='k', lw=1.0, ls=(0, (1, 1.3)), zorder=3)
    if mode == 'mu': ax.plot([MU0, X(np.interp(tl[0], tb_all, mb_all), tl[0])], [0, tl[0]], color='k', lw=1.0, ls=(0, (1, 1.3)), zorder=3)
    te = np.linspace(TSOL, EPTb[1], 30)
    ax.plot(X(mu_bd(te), te), te, color='k', lw=1.0, ls=(0, (1, 1.3)), zorder=3)
    # FM / PM: solid through the data, dotted from 9.5 K to the end point
    ax.plot(X(xs_fm * Ts_fm, Ts_fm), Ts_fm, color=cM, lw=.8, zorder=3)
    ax.plot(X(xs_dot * Ts_dot, Ts_dot), Ts_dot, color=cM, lw=.9, ls=(0, (1, 1.3)), zorder=3)
    ax.plot(X(FMP[:, 0] * FMP[:, 1], FMP[:, 1]), FMP[:, 1], 'o', ms=3, mfc=cM, mec='k', mew=.4, zorder=6)
    # T_m
    mt = float(np.interp(TM, tb_all, mb_all))
    ax.plot([X(mt, TM), x0 if mode == 'z' else x1], [TM, TM], color='k', lw=1.0, zorder=3)
    xe = 950 if mode == 'z' else (45 if mode == 'bm' else 57.5)
    if mode != 'z': ax.errorbar([xe], [TM], yerr=[[TM - TM_LO], [TM_HI - TM]], fmt='none', ecolor=cC, elinewidth=.9, capsize=2, capthick=.9, zorder=5)
    if mode != 'z': ax.text(xe, TM_HI + 0.12, '$T_m$', fontsize=7, color=cC, va='bottom', ha='center')
    # points
    m = (pT <= TSOL + 1e-6)
    xp = X(px[m] * pT[m], pT[m]); k = xp <= x1
    ax.plot(xp[k], pT[m][k], 'o', ms=3, color='k', zorder=6, clip_on=False)
    if mode == 'mu': ax.plot([MU0], [0], 's', ms=3.5, mfc='white', mec='k', mew=.8, zorder=7, clip_on=False)
    ex = X(EPT_mu, EPTb[1])
    ax.plot(ex, EPTb[1], 'o', ms=4, mfc='white', mec='k', mew=.8, zorder=7)
    ax.annotate('?', (ex, EPTb[1]), xytext=(3, 1), textcoords='offset points', fontsize=7)
    if mode == 'z':
        ax.annotate('dimer liquid', (0.03, 5.5), xytext=(5, 7.0), fontsize=7, color=(.6, .4, 0), va='center',
                    arrowprops=dict(arrowstyle='-', color=(.6, .4, 0), lw=.6))
        ax.annotate('VBS crystal ($1/z < e^{-4.7} = 0.009$)', (0.002, 3.9), xytext=(3, 2.4), fontsize=7, color=(0, .3, .5), va='center',
                    arrowprops=dict(arrowstyle='-', color=(0, .3, .5), lw=.6))
        ax.text(13, 5.5, 'FM (monomers)', ha='center', va='center', color=(0, .42, .3))
        ax.text(17, 12.6, 'PM', ha='center', va='center', color='.3')
        ax.set_xlabel(r'$1/z = e^{-\beta\mu}$'); ax.set_xticks([0, 5, 10, 15, 20])
    elif mode == 'bm':
        ax.text(-12, 5.0, 'FM\n(monomers)', ha='center', va='center', color=(0, .42, .3))
        ax.text(30, 2.2, 'VBS dimer\ncrystal', ha='center', va='center', color=(0, .3, .5), fontsize=7)
        ax.text(28, 8.0, 'dimer liquid', ha='center', va='center', color=(.6, .4, 0))
        ax.text(-12, 12.6, 'PM', ha='center', va='center', color='.3')
        ax.set_xlabel(r'$\beta\mu$')
    else:
        ax.text(-35, 5.0, 'FM\n(monomers)', ha='center', va='center', color=(0, .42, .3))
        ax.text(46.5, 2.5, 'VBS dimer\ncrystal', ha='center', va='center', color=(0, .3, .5), fontsize=7)
        ax.text(30, 8.0, 'dimer liquid', ha='center', va='center', color=(.6, .4, 0))
        ax.text(-55, 12.6, 'PM', ha='center', va='center', color='.3')
        ax.set_xlabel(r'$\mu$ (K)')
    ax.set(xlim=(x0, x1), ylim=(0, y1), ylabel=r'$T$ (K)')
    fig.tight_layout(pad=.3)
    for ext in ('pdf', 'png'): fig.savefig(os.path.join(out, fname + '.' + ext), dpi=300)
    plt.close(fig)
draw('z', NAMES[0])
print('triple point: beta*mu = %.2f, mu = %.1f K' % (np.interp(TM, tb_all, mb_all) / TM, np.interp(TM, tb_all, mb_all)))
