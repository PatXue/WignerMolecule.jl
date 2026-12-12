"""FM-point phase diagram in the (mu, T) plane, mu = T * (beta*mu), both in K.  Same content as plot_fm_phase_diagram_v4.py.
Inputs: fm_phase_map.npy + fm_phase_points.npy from point_phase_diagram.py (fm, XMAX=400 NX=1681; identical points to
fm_phase_points.py).
  * M boundary: pchip in T through the exact points (black), solid up to 9.15 K, dotted to the end point.
  * below the lowest anneal T (0.29 K): low-T asymptote  mu_c = 2 de + 2 T ln T + b T  (|J| units), de = e_C - e_M at T = 0
    (e_M = -0.4999, e_C = -0.284174), b fixed by the 0.29 K point; T = 0 end mu_c = 2 de = 0.4315 |J| = 49.35 K (open square).
  * T_m = 4.08 K, error bar +0.07 / -1.92 K as in v4; end point (-0.6, 10.6) in beta*mu -> mu = -6.4 K; FM T_c = 11.55 K.
  * PM -> liquid gradient: 1 - n_m(beta*mu = mu/T) with n_m measured at 12.58 K.
Usage: python3 plot_fm_phase_diagram_mu.py fm_phase_map.npy fm_phase_points.npy OUTDIR
"""
import sys, os, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from scipy.interpolate import PchipInterpolator
src, srcp, out = sys.argv[1:4]
for ext in ('pdf', 'png'):
    p = os.path.join(out, 'fm_phase_diagram_mu.' + ext)
    if os.path.exists(p): sys.exit('refusing to overwrite ' + p)
d = np.load(src, allow_pickle=True).item(); P = np.load(srcp)
TK = d['TK']; T = d['T'] * TK; X = d['x']; S = d['stable']
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'cm', 'font.size': 8,
                     'axes.linewidth': .6, 'xtick.major.size': 2, 'ytick.major.size': 2, 'pdf.fonttype': 42})
cM, cL, cC = (0, .620, .451), (.902, .624, 0), (0, .447, .698)
x0, x1, y1 = -70, 60, 13.4
TTOP = 9.15
TM, TM_HI, TM_LO = 4.08, 4.15, 2.16
EPTb = (-0.6, 10.6); EPT = (EPTb[0] * EPTb[1], EPTb[1])
TC = 11.55
DE = -0.284174 - (-0.4999); MU0 = 2 * DE * TK
# grid boundary in beta*mu, pinned to the exact points, then mu = T * beta*mu
xb, tb = [], []
for i, t in enumerate(T):
    if t > TTOP + 1e-6: break
    j = np.where(S[i] != 0)[0]
    if len(j) == 0 or j[0] == 0: continue
    j = j[0]; xb.append(0.5 * (X[j - 1] + X[j])); tb.append(t)
xb, tb = np.array(xb), np.array(tb)
pT, px = P[:, 0], P[:, 1]
use = pT <= TTOP + 1e-6
xb = xb + np.interp(tb, pT[use], px[use] - np.interp(pT[use], tb, xb))
mb = xb * tb
# low-T asymptote below the lowest point
t1 = pT[use].min(); m1 = float(px[use][np.argmin(pT[use])]) * t1
tj, mj = t1 / TK, m1 / TK
bb = (mj - 2 * DE - 2 * tj * np.log(tj)) / tj
ta = np.linspace(1e-6, t1, 200)
ma = (2 * DE + 2 * (ta / TK) * np.log(ta / TK) + bb * ta / TK) * TK
# smooth boundary: pchip in T through the exact points (the grid only interpolates the anneal rows linearly in T)
pp = np.argsort(pT[use]); Pb = PchipInterpolator(pT[use][pp], (px[use] * pT[use])[pp])
tb = np.linspace(t1, TTOP, 400); mb = Pb(tb)
tb_all = np.r_[0.0, ta[1:-1], tb]; mb_all = np.r_[MU0, ma[1:-1], mb]
def mu_b(t): return np.interp(t, tb_all, mb_all)
# FM / PM line, parametrized in beta*mu as in v4
xi = np.linspace(-60, EPTb[0], 600)
Tord = TC - (TC - EPTb[1]) * np.exp((xi - EPTb[0]) / 2.3); mord = xi * Tord
fig, ax = plt.subplots(figsize=(3.4, 2.65))
def tint(c, a=.2): return 1 - a * (1 - np.array(to_rgb(c)))
cPM = np.array([.93, .93, .93])
GX, GY = np.meshgrid(np.linspace(x0, x1, 1000), np.linspace(0, y1, 700))
xbd = np.where(GY <= TTOP, mu_b(np.minimum(GY, TTOP)),
               EPT[0] + (mb[-1] - EPT[0]) * (EPT[1] - GY) / (EPT[1] - TTOP))
fm = np.where(GY <= EPT[1], GX < xbd, (GX < EPT[0]) & (GY < np.interp(GX, mord, Tord)))
cr = (~fm) & (GY < TM)
BM_A = np.linspace(-20, 20, 20)
NM_A = np.array([1, 1, 1, 1, 1, 1, .999, .99, .917, .529, .167, .055, .019, .007, .002, .001, 0, 0, 0, 0])
prof = 1 - PchipInterpolator(BM_A, NM_A)(np.clip(GX / np.maximum(GY, 1e-3), -20, 20))
s_y = np.clip((GY - EPT[1]) / 1.2, 0, 1); s_y = s_y * s_y * (3 - 2 * s_y)
w = 1 - (1 - prof) * s_y
img = (w[..., None] * tint(cL) + (1 - w[..., None]) * cPM)
img[fm] = tint(cM); img[cr] = tint(cC)
ax.imshow(img, extent=(x0, x1, 0, y1), origin='lower', aspect='auto', interpolation='bilinear', zorder=0)
ax.plot(mb, tb, color='k', lw=1.0, zorder=3)
ax.plot(np.r_[MU0, ma[1:]], np.r_[0, ta[1:]], color='k', lw=1.0, ls=(0, (1, 1.3)), zorder=3)
ax.plot([mb[-1], EPT[0]], [tb[-1], EPT[1]], color='k', lw=1.0, ls=(0, (1, 1.3)), zorder=3)
ks = xi <= -5
ax.plot(mord[ks], Tord[ks], color=cM, lw=.7, zorder=3)
ax.plot(mord[~ks], Tord[~ks], color=cM, lw=.9, ls=(0, (1, 1.3)), zorder=3)
mt = float(mu_b(TM))
ax.plot([mt, x1], [TM, TM], color='k', lw=1.0, zorder=3)
ax.errorbar([57.5], [TM], yerr=[[TM - TM_LO], [TM_HI - TM]], fmt='none', ecolor=cC, elinewidth=.9, capsize=2, capthick=.9, zorder=5)
m = (pT <= TTOP + 1e-6)
ax.plot(px[m] * pT[m], pT[m], 'o', ms=3, color='k', zorder=6, clip_on=False)
ax.plot([MU0], [0], 's', ms=3.5, mfc='white', mec='k', mew=.8, zorder=7, clip_on=False)
ax.plot(*EPT, 'o', ms=4, mfc='white', mec='k', mew=.8, zorder=7)
ax.annotate('?', EPT, xytext=(3, 1), textcoords='offset points', fontsize=7)
ax.text(-35, 5.0, 'FM\n(monomers)', ha='center', va='center', color=(0, .42, .3))
ax.text(46.5, 2.5, 'VBS dimer\ncrystal', ha='center', va='center', color=(0, .3, .5), fontsize=7)
ax.text(30, 8.0, 'dimer liquid', ha='center', va='center', color=(.6, .4, 0))
ax.text(-55, 12.6, 'PM', ha='center', va='center', color='.3')
ax.text(57.5, TM_HI + 0.12, '$T_m$', fontsize=7, color=cC, va='bottom', ha='center')
ax.set(xlim=(x0, x1), ylim=(0, y1), xlabel=r'$\mu$ (K)', ylabel=r'$T$ (K)')
fig.tight_layout(pad=.3)
for ext in ('pdf', 'png'):
    fig.savefig(os.path.join(out, 'fm_phase_diagram_mu.' + ext), dpi=300)
print('mu_c(T=0) = %.2f K; triple point mu ~ %.1f K; points (T, mu):' % (MU0, mt), np.round(np.c_[pT[m], px[m] * pT[m]], 2).tolist())
