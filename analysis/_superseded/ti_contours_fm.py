"""Integration contours for the FM-point crystal/liquid free energies, drawn on the FM cartoon.
Left: beta*mu - T plane (cartoon from phase_cartoons_all4_v2.py) with the earlier monomer/dimer
coexistence contours and where the full-packing results feed back in.
Right: the full-packing (n_m = 0) column, log T from 0.5 K to T = infinity, with the three paths.
Usage: python3 ti_contours_fm.py CARTOON_SCRIPT OUTDIR
"""
import sys, os, numpy as np
src = open(sys.argv[1]).read().split('\nfig, axs =')[0]
sys.argv = [sys.argv[0], '/tmp'] + sys.argv[2:]
exec(src)                                    # defines P, panel(), styles (no figure is made)
outdir = sys.argv[2]
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
TK = P['fm']['TK']
LIQ, FRZ, CRY, OLD = wong['verm'], wong['purple'], wong['blue'], '0.15'

fig = plt.figure(figsize=(17.8 / 2.54, 9.2 / 2.54))
gs = fig.add_gridspec(1, 2, width_ratios=[2.1, 1.0], wspace=0.42)
ax = fig.add_subplot(gs[0]); panel(ax, 'fm')
ax.set_title('FM point: $\\beta\\mu$–$T$ plane', fontsize=8, pad=3)

# ---- earlier monomer/dimer coexistence TI (dimer_ti.py): reference row, two columns, rows in beta*mu
Tref = 0.11 * TK
kw = dict(color=OLD, lw=1.0, zorder=8)
def arrow(a, xy0, xy1, col, lw=1.0, ls='-'):
    a.add_patch(FancyArrowPatch(xy0, xy1, arrowstyle='-|>', mutation_scale=7, color=col, lw=lw,
                                ls=ls, zorder=9, shrinkA=0, shrinkB=0))
arrow(ax, (-19.5, Tref), (19.5, Tref), OLD)                       # across the crossover at T_ref
arrow(ax, (-19.5, Tref), (-19.5, 2.4), OLD); arrow(ax, (19.5, Tref), (19.5, 2.4), OLD)
for T_, xc in [(6.86, 0.63)]:                                      # one example row
    arrow(ax, (-19.5, T_), (xc - 0.4, T_), OLD, ls=(0, (2, 1.2)))
    arrow(ax, (19.5, T_), (xc + 0.4, T_), OLD, ls=(0, (2, 1.2)))
ax.text(-8, Tref - 0.45, r'$T_{\rm ref}$: smooth crossover', fontsize=5.5, color=OLD)
ax.text(-14, 7.1, r'$\int n_d\,d(\beta\mu)$', fontsize=6, color=OLD)
ax.text(20.3, 5.2, r'$\int e\,d\beta$', fontsize=6, color=OLD, ha='left')
ax.text(-19.2, 5.2, r'$\int e\,d\beta$', fontsize=6, color=OLD, ha='left')
# ---- feedback of the crystal free energy: shift of the line below T_m
for T_ in (2.6, 4.6):
    x0_ = float(np.interp(T_, [p[0] for p in P['fm']['ti']], [p[1] for p in P['fm']['ti']]))
    arrow(ax, (x0_ + 0.5, T_), (x0_ - 4.5, T_), CRY, lw=1.3)
ax.text(9.0, 4.0, r'$\delta(\beta\mu_c)=2\beta\,\Delta f$', fontsize=6, color=CRY)
# ---- the full-packing column lives at the right edge (n_m < 1e-3 for beta*mu >~ 12)
ax.axvspan(36.5, 40, color='white', alpha=0.55, lw=0, zorder=5)
ax.text(38.25, 13.3, '$n_m\\!=\\!0$\n→', fontsize=6, ha='center', va='top', zorder=9)

# ---- right panel: the n_m = 0 column
bx = fig.add_subplot(gs[1])
T_INF = 3000.0
lg = lambda a, b, n: np.exp(np.linspace(np.log(a), np.log(b), n))
paths = [  # x position, colour, label, sampled T (|J|), anchor at infinity?
    (0.0, LIQ, 'liquid\n(worm)',
     np.r_[lg(0.09, 10, 30), [0.07, 0.075, 0.08, 0.085]], True),
    (1.4, FRZ, 'auxiliary:\nfrozen VBS,\n$\\eta$ only', lg(0.005, 10, 40), True),
    (2.8, CRY, 'crystal\n(worm)', np.arange(0.005, 0.0651, 0.005), False)]
for x, col, lab, Ts, inf in paths:
    tk = np.sort(Ts) * TK
    bx.plot([x] * len(tk), tk, 'o', ms=2.2, color=col, zorder=4)
    if inf:
        bx.plot([x, x], [tk[-1], T_INF], color=col, lw=1, ls=(0, (2, 1.5)))
        arrow(bx, (x, T_INF), (x, tk[0] * 1.02), col, lw=1.1)
        bx.plot(x, T_INF, marker='*', ms=7, color=col, clip_on=False, zorder=6)
    else:
        arrow(bx, (x, tk[0]), (x, tk[-1]), col, lw=1.1)
    bx.text(x, 0.36, lab, fontsize=5.3, ha='center', va='top', color=col)
bx.text(0, T_INF * 1.25, r'$-s_{\rm dim}-\ln\Omega_\eta$', fontsize=5.5, ha='center', color=LIQ)
bx.text(1.4, T_INF * 1.25, r'$-\ln\Omega_\eta$', fontsize=5.5, ha='center', color=FRZ)
# matching between auxiliary and crystal at low T, and the melting band
bx.annotate('', (1.4, 0.57), (2.8, 0.57), arrowprops=dict(arrowstyle='<->', color='0.3', lw=.8))
bx.text(2.1, 0.66, r'$e_{\rm cr}=e_{\rm fr}$', fontsize=5.5, ha='center', color='0.3')
bx.axhspan(7.4, 8.6, color=CRY, alpha=0.18, lw=0)
bx.text(3.6, 8.0, 'heating\nmelts', fontsize=5.3, va='center', ha='right', color=CRY)
bx.axhline(TK * 0.065, color='0.5', lw=.5, ls=':')
bx.set_yscale('log'); bx.set_ylim(0.5, T_INF); bx.set_xlim(-0.7, 3.7)
bx.set_xticks([]); bx.set_ylabel('$T$ (K)', labelpad=1)
bx.set_yticks([1, 10, 100, 1000, T_INF]); bx.set_yticklabels(['1', '10', '100', '1000', r'$\infty$'])
sec = bx.secondary_yaxis('right', functions=(lambda t: t / TK, lambda u: u * TK))
sec.set_ylabel(r'$T$ ($|J|$)', labelpad=2, fontsize=7); sec.tick_params(labelsize=6)
bx.set_title('full packing, $n_m=0$', fontsize=8, pad=16)
for s_ in ('top', 'bottom'): bx.spines[s_].set_visible(False)

fig.subplots_adjust(left=0.07, right=0.93, top=0.86, bottom=0.17)
os.makedirs(outdir, exist_ok=True)
for ext in ('pdf', 'png'):
    p = os.path.join(outdir, f'ti_contours_fm.{ext}')
    if os.path.exists(p): raise SystemExit(f'{p} exists; refusing to overwrite')
    fig.savefig(p, dpi=250); print('wrote', p)
