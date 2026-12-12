"""Integration contours for the FM-point crystal/liquid free energies, drawn on the FM cartoon.  v2: real data.
Points in the middle panel are the temperatures actually simulated (out_ti_fm, out_worm, fm-anneal);
right panel: beta*Delta f = beta f_cr - beta f_liq from ti_free_energy.py.
Left: beta*mu - T plane (cartoon from phase_cartoons_all4_v2.py) with the earlier monomer/dimer
coexistence contours and where the full-packing results feed back in.
Right: the full-packing (n_m = 0) column, log T from 0.5 K to T = infinity, with the three paths.
Usage: python3 ti_contours_fm_v2.py CARTOON_SCRIPT_V3 OUTDIR TI_RESULTS.npy
"""
import sys, os, numpy as np
src = open(sys.argv[1]).read().split('\nfig, axs =')[0]
TIRES = sys.argv[3]
sys.argv = [sys.argv[0], '/tmp', TIRES]
exec(src)                                    # defines P, panel(), styles (no figure is made)
outdir = os.environ.get('OUTDIR_V2')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
TK = P['fm']['TK']
LIQ, FRZ, CRY, OLD = wong['verm'], wong['purple'], wong['blue'], '0.15'

fig = plt.figure(figsize=(17.8 / 2.54, 9.6 / 2.54))
gs = fig.add_gridspec(1, 3, width_ratios=[1.7, 1.15, 1.1], wspace=0.62)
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
for T_ in (1.14, 2.29):
    x0_ = float(np.interp(T_, [p[0] for p in P['fm']['ti']], [p[1] for p in P['fm']['ti']]))
    d_ = float(fm_shift(T_))
    arrow(ax, (x0_ + 3, T_ + 0.25), (x0_ + d_, T_ + 0.25), CRY, lw=1.1)
    ax.text(x0_ + 1.5 + d_ / 2, T_ + 0.4, f'{d_:+.1f}', fontsize=5.5, color=CRY, va='bottom', ha='center')
ax.text(14.0, 0.35, r'$\delta(\beta\mu_c)=2\beta\,\Delta f$', fontsize=6, color=CRY)
# ---- the full-packing column lives at the right edge (n_m < 1e-3 for beta*mu >~ 12)
ax.axvspan(36.5, 40, color='white', alpha=0.55, lw=0, zorder=5)
ax.text(38.25, 13.3, '$n_m\\!=\\!0$\n→', fontsize=6, ha='center', va='top', zorder=9)

# ---- right panel: the n_m = 0 column
bx = fig.add_subplot(gs[1])
T_INF = 3000.0
lg = lambda a, b, n: np.exp(np.linspace(np.log(a), np.log(b), n))
AN_T = np.array([0.0025, 0.005, 0.0075, 0.01, 0.02, 0.03, 0.06])   # fm-anneal used below 0.07 |J|
paths = [  # x position, colour, label, sampled T (|J|), anchor at infinity?
    (0.0, LIQ, 'liquid\n(worm;\n$\\circ$ anneal)',
     np.r_[lg(0.09, 10, 30), [0.07, 0.075, 0.08, 0.085]], True),
    (1.6, FRZ, 'aux.:\nfrozen\nVBS', lg(0.005, 10, 40), True),
    (3.2, CRY, 'crystal\n(worm)', np.arange(0.05, 0.0651, 0.005), False)]
for x, col, lab, Ts, inf in paths:
    tk = np.sort(Ts) * TK
    bx.plot([x] * len(tk), tk, 'o', ms=2.2, color=col, zorder=4)
    if inf:
        bx.plot([x, x], [tk[-1], T_INF], color=col, lw=1, ls=(0, (2, 1.5)))
        arrow(bx, (x, T_INF), (x, tk[0] * 1.02), col, lw=1.1)
        bx.plot(x, T_INF, marker='*', ms=7, color=col, clip_on=False, zorder=6)
    else:
        arrow(bx, (x, tk[0]), (x, tk[-1]), col, lw=1.1)
    if x == 0.0:
        bx.plot([0] * len(AN_T), AN_T * TK, 'o', ms=2.4, mfc='white', mec=col, mew=.7, zorder=4)
        bx.plot([0, 0], [AN_T[0] * TK, tk[0]], color=col, lw=.8, ls=(0, (1, 1.2)))
    bx.text(x, 0.24, lab, fontsize=5.3, ha='center', va='top', color=col)
bx.text(0, T_INF * 1.25, r'$-s_{\rm dim}-\ln\Omega_\eta$', fontsize=5.5, ha='center', color=LIQ)
bx.text(1.6, T_INF * 1.25, r'$-\ln\Omega_\eta$', fontsize=5.5, ha='center', color=FRZ)
# matching between auxiliary and crystal at low T, and the melting band
bx.annotate('', (1.6, 0.05 * TK), (3.2, 0.05 * TK), arrowprops=dict(arrowstyle='<->', color='0.3', lw=.8))
bx.text(2.6, 0.05 * TK * 0.45, '$e_{\\rm cr}=e_{\\rm fr}$\nbelow 0.05$|J|$', fontsize=5, ha='center', color='0.3')
bx.axhspan(7.43, 8.58, color=CRY, alpha=0.15, lw=0)
bx.text(4.2, 9.3, 'heating\nmelts', fontsize=5, va='bottom', ha='right', color=CRY)
bx.axhline(4.08, color=CRY, lw=1.0)
bx.text(4.2, 3.7, '$T_m$', fontsize=6, va='top', ha='right', color=CRY)
bx.set_yscale('log'); bx.set_ylim(0.25, T_INF); bx.set_xlim(-0.8, 4.2)
bx.set_xticks([]); bx.set_ylabel('$T$ (K)', labelpad=1)
bx.set_yticks([1, 10, 100, 1000, T_INF]); bx.set_yticklabels(['1', '10', '100', '1000', r'$\infty$'])
sec = bx.secondary_yaxis('right', functions=(lambda t: t / TK, lambda u: u * TK))
sec.tick_params(labelsize=6)
bx.set_title('full packing, $n_m=0$:\nintegration paths', fontsize=8, pad=14)
for s_ in ('top', 'bottom'): bx.spines[s_].set_visible(False)

# ---- right panel: beta*Delta f(T)
cx_ = fig.add_subplot(gs[2])
R = np.load(TIRES, allow_pickle=True).item()
for L, ls_ in ((24, (0, (3, 1.5))), (48, '-')):
    c = R['curves'][L]; cx_.plot(c['T'] * TK, c['Delta'], color='k', lw=1 if L == 48 else .8, ls=ls_,
                                label=f'worm liquid, $L={L}$')
lo = R['low'][48]
cx_.plot(lo['T'] * TK, lo['Delta'], color=CRY, lw=1.1, label='liquid from anneal ($L=72$)')
cx_.axhline(0, color='0.4', lw=.5)
cx_.axvline(4.08, color=CRY, lw=.7, ls=':'); cx_.axvspan(7.43, 8.58, color=CRY, alpha=.15, lw=0)
cx_.plot(4.08, 0, 'o', ms=3.5, color=CRY, zorder=5)
cx_.annotate('$T_m=4.08$ K\n$=0.0357|J|$', (4.08, 0), xytext=(6, -26), textcoords='offset points',
             fontsize=5.5, color=CRY, arrowprops=dict(arrowstyle='-', color=CRY, lw=.5))
cx_.text(0.97, 0.45, '$\\beta\\Delta f(\\infty)=s_{\\rm dim}=0.4286$', transform=cx_.transAxes,
         fontsize=5.3, ha='right', va='top')
cx_.set_xscale('log'); cx_.set_xlim(0.28, 1200); cx_.set_ylim(-2.2, 0.5)
cx_.set_xlabel('$T$ (K)', labelpad=1)
cx_.set_ylabel(r'$\beta\Delta f=\beta(f_{\rm cr}-f_{\rm liq})$', labelpad=1)
cx_.legend(fontsize=5, frameon=False, loc='lower right', handlelength=1.8)
sx = cx_.secondary_xaxis('top', functions=(lambda t: t / TK, lambda u: u * TK))
sx.tick_params(labelsize=6); sx.set_xlabel('$T$ ($|J|$)', fontsize=6.5, labelpad=2)
cx_.set_title('crystal $-$ liquid', fontsize=8, pad=4)

fig.subplots_adjust(left=0.06, right=0.985, top=0.80, bottom=0.16)
os.makedirs(outdir, exist_ok=True)
for ext in ('pdf', 'png'):
    p = os.path.join(outdir, f'ti_contours_fm_v2.{ext}')
    if os.path.exists(p): raise SystemExit(f'{p} exists; refusing to overwrite')
    fig.savefig(p, dpi=250); print('wrote', p)
