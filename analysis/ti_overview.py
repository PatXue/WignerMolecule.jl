"""Overview: MC monomer fraction (heatmap) vs thermodynamic-integration coexistence line.
Usage: python ti_overview.py <outdir>   (after run_all_ti.py has written ti_all.pkl)"""
import sys, os, pickle, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
here = os.path.dirname(os.path.abspath(__file__))
R = pickle.load(open(os.path.join(here, 'ti_all.pkl'), 'rb'))
outdir = sys.argv[1]
plt.rcParams.update({'font.family': 'serif', 'font.serif': ['cmr10'], 'mathtext.fontset': 'cm',
                     'axes.formatter.use_mathtext': True, 'axes.unicode_minus': False, 'font.size': 8,
                     'axes.linewidth': 0.6, 'pdf.fonttype': 42})
titles = {'fm-anneal': 'FM point (fm-anneal)', 'stripe-anneal': 'Stripe point (stripe-anneal)',
          'vbs': 'AFM-AFE / VBS point (vbs)', 'afm-fe-zigzag': 'AFM-FE point (afm-fe-zigzag)',
          'afm-fe-nem': 'AFM-FE point (afm-fe-nem)'}
order = ['fm-anneal', 'stripe-anneal', 'vbs', 'afm-fe-zigzag', 'afm-fe-nem']
fig, axs = plt.subplots(3, 2, figsize=(7.0, 8.2))
axs = axs.ravel()
def edges(c):
    c = np.asarray(c, float); m = (c[1:] + c[:-1]) / 2
    return np.r_[c[0] - (m[0] - c[0]), m, c[-1] + (c[-1] - m[-1])]
for ax, name in zip(axs, order):
    r = R[name]; TK = r['TK']; bm = r['bm']; T = r['T']
    pc = ax.pcolormesh(edges(bm), edges(T * TK), r['nm'], cmap='Greys', vmin=0, vmax=1, shading='flat')
    rows = r['rows']
    Tt = np.array([q['T'] for q in rows]) * TK; x = np.array([q['bmc'] for q in rows])
    err = np.array([q['err'] for q in rows]); ex = np.array([q['extrapM'] or q['extrapD'] for q in rows])
    win = (bm[0], bm[-1]); span = win[1] - win[0]
    lo = min(win[0], np.nanmin(x)) - 0.05 * span; hi = max(win[1], np.nanmax(x)) + 0.05 * span
    hi = min(hi, win[1] + 1.0 * span); lo = max(lo, win[0] - 1.0 * span)
    on = (x >= lo) & (x <= hi)
    ax.plot(x[on], Tt[on], color='C3', lw=0.9, zorder=3)
    ax.errorbar(x[on & ~ex], Tt[on & ~ex], xerr=err[on & ~ex], fmt='o', ms=3, color='C3', capsize=1.5,
                lw=0.8, zorder=4, label='TI coexistence')
    if (on & ex).any():
        ax.errorbar(x[on & ex], Tt[on & ex], xerr=err[on & ex], fmt='o', ms=3, mfc='white', color='C3',
                    capsize=1.5, lw=0.8, zorder=4, label='TI (branch energy extrapolated)')
    for xi, ti in zip(x[~on], Tt[~on]):
        edge = hi if xi > hi else lo
        ax.annotate(f'{xi:.0f}', xy=(edge, ti), xytext=(edge - 0.1 * span * np.sign(xi - edge), ti),
                    fontsize=6.5, color='C3', va='center', ha='center',
                    arrowprops=dict(arrowstyle='->', color='C3', lw=0.7))
    ax.axvline(win[0], color='C0', lw=0.6, ls=':'); ax.axvline(win[1], color='C0', lw=0.6, ls=':')
    ax.set_xlim(lo, hi); ax.set_ylim(0, (T[-1] + 0.5 * (T[-1] - T[-2])) * TK)
    ax.set_title(titles[name], fontsize=8, pad=2)
    ax.set_xlabel(r'$\beta\mu$', labelpad=0); ax.set_ylabel(r'$T$ (K)', labelpad=1)
    ax.axhline(r['Tref'] * TK, color='C2', lw=0.6, ls='--')
axs[0].legend(fontsize=6, loc='upper right', framealpha=0.9)
axs[2].legend(fontsize=6, loc='lower right', framealpha=0.9)
ax = axs[5]; ax.axis('off')
cb = fig.colorbar(pc, ax=ax, orientation='horizontal', fraction=0.12, pad=0.0, aspect=25)
cb.set_label('MC monomer fraction $n_m$')
ax.text(0.0, 0.95,
        'Grey: MC monomer fraction (white = all dimers).\n'
        'Red: monomer/dimer coexistence from thermo-\n'
        'dynamic integration; error bars = quadrature +\n'
        'first-order steps along the integration paths\n'
        '+ extrapolation of branch energies.\n'
        'Arrows: crossing outside the plotted range.\n'
        'Blue dotted: simulated $\\beta\\mu$ window.\n'
        'Green dashed: reference temperature.', transform=ax.transAxes, va='top', fontsize=7)
fig.tight_layout(pad=0.4, h_pad=0.8, w_pad=0.8)
for ext in ('pdf', 'png'):
    p = os.path.join(outdir, f'ti_overview.{ext}')
    if os.path.exists(p): raise SystemExit(f'{p} exists; refusing to overwrite')
    fig.savefig(p, dpi=200); print('wrote', p)
