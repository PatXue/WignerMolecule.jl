"""Stripe-point beta*mu - T phase diagram (VERY TENTATIVE), styled like plot_fm_phase_diagram_v4.py. Temperatures in K.
Inputs from point_phase_diagram.py (stripe, out_ti_stripe24 L=24 only, out_worm, stripe-anneal; XMAX=320 NX=1361).
  * points: exact M/C (T < T_m) and M/L coexistence at the anneal T (first-order up to 26.16 K);
    line = grid boundary through them; dotted from 26.16 K to the end point (bracket 26.16-39.24 K:
    n_m jumps 0.998 -> 0.005 at 26.16 K, smooth at 39.24 K).
  * T_m = 3.84 K (= 0.0088 |J|), triple point beta*mu ~ 73.  Error bar 2.8-4.9 K = quadrature only
    (pchip vs trapezoid on the thinned TI grid, mixed per branch); a glassy anneal liquid below 13 K
    would lower T_m further (not in the bar).  The liquid below 13.1 K is the heat-bath anneal (beta mu = 20).
  * stripe (monomer) order: 0.77 at 26.16 K, 0.02 at 39.24 K on the monomer columns; T_c of the pure
    spin model not computed here -> stripe/PM line dotted at mid-bracket, bracket bar shown.
  * PM -> liquid gradient: 1 - n_m(beta*mu) measured at 39.24 K (stripe-anneal, L = 72).
Usage: python3 plot_stripe_phase_diagram.py stripe_phase_map.npy stripe_phase_points.npy OUTDIR
"""
import sys, os, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from scipy.interpolate import PchipInterpolator
src, srcp, out = sys.argv[1:4]
for ext in ('pdf', 'png'):
    p = os.path.join(out, 'stripe_phase_diagram.' + ext)
    if os.path.exists(p): sys.exit('refusing to overwrite ' + p)
d = np.load(src, allow_pickle=True).item(); P = np.load(srcp)
T = d['T'] * d['TK']; X = d['x']; S = d['stable']
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'cm', 'font.size': 8,
                     'axes.linewidth': .6, 'xtick.major.size': 2, 'ytick.major.size': 2, 'pdf.fonttype': 42})
cS, cL, cC = (.8, .475, .655), (.902, .624, 0), (0, .447, .698)
x0, x1, y1 = -10, 160, 44
TTOP = 26.16
TM, TM_LO, TM_HI = 3.84, 2.8, 4.9
EPT = (2.5, 32.5)                     # end point, placed mid-bracket (26.16-39.24 K)
TCB = (26.16, 39.24)                  # stripe ordering bracket on the monomer side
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
fig, ax = plt.subplots(figsize=(3.4, 2.65))
def tint(c, a=.2): return 1 - a * (1 - np.array(to_rgb(c)))
cPM = np.array([.93, .93, .93])
GX, GY = np.meshgrid(np.linspace(x0, x1, 900), np.linspace(0, y1, 600))
xbd = np.where(GY <= TTOP, np.interp(GY, tb, xb), EPT[0] + (xb[-1] - EPT[0]) * (EPT[1] - GY) / (EPT[1] - TTOP))
xbd = np.where(GY < tb[0], x1 + 1, xbd)
st = np.where(GY <= EPT[1], GX < xbd, False)
cr = (~st) & (GY < TM)
BM_A = np.linspace(-20, 20, 20)
NM_A = np.array([1, 1, 1, 1, 1, 1, 1, 1, .998, .983, .531, .032, .008, .003, .001, 0, 0, 0, 0, 0])   # 39.24 K
prof = 1 - PchipInterpolator(BM_A, NM_A)(np.clip(GX, -20, 20))
s_y = np.clip((GY - EPT[1]) / 3.0, 0, 1); s_y = s_y * s_y * (3 - 2 * s_y)
w = 1 - (1 - prof) * s_y
img = (w[..., None] * tint(cL) + (1 - w[..., None]) * cPM)
img[st] = tint(cS); img[cr] = tint(cC)
ax.imshow(img, extent=(x0, x1, 0, y1), origin='lower', aspect='auto', interpolation='bilinear', zorder=0)
lo = xb <= x1
ax.plot(xb[lo], tb[lo], color='k', lw=1.0, zorder=3)
ax.plot([xb[-1], EPT[0]], [tb[-1], EPT[1]], color='k', lw=1.0, ls=(0, (1, 1.3)), zorder=3)
ax.plot([x0, EPT[0]], [EPT[1], EPT[1]], color=cS, lw=.9, ls=(0, (1, 1.3)), zorder=3)   # stripe / PM: unknown T_c
ax.errorbar([-6], [np.mean(TCB)], yerr=[[np.mean(TCB) - TCB[0]], [TCB[1] - np.mean(TCB)]], fmt='none',
            ecolor=cS, elinewidth=.8, capsize=2, capthick=.8, zorder=5)
xt = float(np.interp(TM, tb, xb))
ax.plot([xt, x1], [TM, TM], color='k', lw=1.0, zorder=3)
ax.errorbar([150], [TM], yerr=[[TM - TM_LO], [TM_HI - TM]], fmt='none', ecolor=cC, elinewidth=.9, capsize=2, capthick=.9, zorder=5)
m = (px <= x1) & (pT <= TTOP + 1e-6)
ax.plot(px[m], pT[m], 'o', ms=3, color='k', zorder=6)
ax.plot(*EPT, 'o', ms=4, mfc='white', mec='k', mew=.8, zorder=7)
ax.annotate('?', EPT, xytext=(3, 1), textcoords='offset points', fontsize=7)
ax.text(31, 2.4, 'stripe\n(monomers)', ha='center', va='center', color=(.55, .25, .45), fontsize=7)
ax.annotate('VBS dimer crystal', (118, 3.0), xytext=(112, 9), ha='center', va='center', color=(0, .3, .5), fontsize=7,
            arrowprops=dict(arrowstyle='-', color=(0, .3, .5), lw=.6, shrinkA=1, shrinkB=0))
ax.text(100, 20, 'dimer liquid', ha='center', va='center', color=(.6, .4, 0))
ax.text(-1, 41, 'PM', ha='center', va='center', color='.3')
ax.text(141, TM + 0.4, '$T_m$', fontsize=7, color=cC, va='bottom', ha='right')
ax.set(xlim=(x0, x1), ylim=(0, y1), xlabel=r'$\beta\mu$', ylabel=r'$T$ (K)')
fig.tight_layout(pad=.3)
for ext in ('pdf', 'png'):
    fig.savefig(os.path.join(out, 'stripe_phase_diagram.' + ext), dpi=300)
print('triple point beta*mu ~ %.1f' % xt, np.round(np.c_[pT[m], px[m]], 2).tolist())
