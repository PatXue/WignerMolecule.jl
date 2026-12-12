"""Tentative beta*mu - T phase-diagram cartoons for the four dimer-model points.  v3: FM crystal from TI.

v3 changes (FM point): the crystal/liquid free-energy difference at full packing is now computed
(ti_free_energy.py, out_ti_fm + out_worm + fm-anneal): T_m = 0.0357 |J| = 4.08 K (systematic band
3.94-4.15 K, from shifting the extended liquid energy by up to -1e-3 |J|), and the crystal-corrected
coexistence line is beta*mu_c(liquid TI) + 2 Delta(T), Delta = beta f_cr - beta f_liq from that TI.
The heating-run melting at 7.4-8.6 K is superheating (crystal frozen: no worm dimer moves below 0.065 |J|).
Stripe T_m estimate rescaled with the FM entropy of melting from TI (0.445 per site).

Computed (solid lines, filled symbols, shaded bars):
  * monomer/dimer coexistence: thermodynamic integration of Patrick's beta*mu-tempering runs
    (analysis/dimer_ti.py -> dimer-plots/ti_report.txt), points + pchip; below the lowest point the
    low-T asymptote  beta*mu_c = 2*(e_D - e_M)/T + 2 ln T + b,  e_D, e_M = T->0 energies from the
    same report, b fixed by the lowest point.
  * monomer-phase ordering: bracket from the order parameter on the monomer columns of the same runs
    (flat in beta*mu on the monomer side); FM: Tc = 11.55 K of the pure spin model (paper Table II).
  * dimer-crystal melting: brackets from the VBS / zigzag structure factors in the same runs
    (VBS, AFM-FE points); FM: full-packing worm runs (L = 48, heating: order 0.119 at 7.43 K, 0.048 at 8.01 K, 0 at 8.58 K;
    upper bound because of possible superheating).
Inferred (dashed / dotted lines, open symbols, hatched):
  * FM, stripe: the TI used the dimer LIQUID (MC never formed the crystal); the VBS crystal is the
    true full-packing ground state (blossom check), so a crystal pocket is drawn with the line shifted
    by delta(beta*mu_c) = -2 beta df, df = de0 (1 - T/T_m), de0 = liquid - crystal energy at T = 0.
    Stripe T_m is NOT computed: estimated from T_m ~ de0/ds with ds from the FM point; heating runs
    (worm, L = 48) cannot melt it: zero accepted dimer changes up to 0.045 |J| = 19.6 K.
  * end points of first-order lines (TCP / CEP / critical points), crossovers, joins of lines.
Temperatures in K on the left axis, |J| of each point on the right.
Usage: python3 phase_cartoons_all4_v3.py OUTDIR TI_RESULTS.npy
"""
import sys, os, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.colors import to_rgba
from scipy.interpolate import PchipInterpolator

outdir = sys.argv[1]
wong = dict(blue=(0, .447, .698), orange=(.902, .624, 0), green=(0, .620, .451),
            verm=(.835, .369, 0), sky=(.337, .706, .914), purple=(.8, .475, .655))
DASH, DOT = (0, (3, 1.6)), (0, (1, 1.5))
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'cm', 'font.size': 8,
                     'axes.linewidth': .6, 'xtick.major.size': 2, 'ytick.major.size': 2,
                     'xtick.major.width': .6, 'ytick.major.width': .6, 'pdf.fonttype': 42})

# ---------------------------------------------------------------- per-point data
P = {
 'fm': dict(title='FM point', TK=114.37,
     ti=[(0.29, 171.54), (0.57, 80.26), (0.86, 50.16), (1.14, 35.32), (2.29, 13.66), (3.43, 6.82),
         (6.86, 0.63), (9.15, -0.47)],
     eM=-0.4999, eD=-0.2682, ti_branch='liquid', e_cryst=-0.284174,
     mono=('FM\n(monomers)', 11.55, (9.15, 12.58), wong['green']),
     Tm=dict(kind='computed_flat', T=4.08, band=(3.94, 4.15), x_from=12, superheat=(7.43, 8.58)),
     top=(0.29, 0.43), cp=(-0.6, 10.2), cp_label='TCP / CEP?', nmhalf=(-0.88, 12.6),
     cryst=('VBS dimer\ncrystal', wong['blue']), xlim=(-20, 40), ylim=(0, 14)),
 'stripe': dict(title='Stripe point', TK=436.0,
     ti=[(1.09, 290.75), (2.18, 138.43), (3.27, 86.84), (4.36, 62.41), (8.72, 25.77),
         (13.08, 14.46), (17.43, 9.02), (26.15, 3.88)],
     eM=-0.7033, eD=-0.3401, ti_branch='liquid', e_cryst=-0.343784,
     mono=('stripe\n(monomers)', 32.0, (26.16, 39.24), wong['purple']),
     Tm=dict(kind='estimate'), cp=(0.4, 32.0), cp_label='TCP / CEP?', nmhalf=(1.1, 39.2),
     cryst=('VBS crystal?', wong['blue']), xlim=(-20, 100), ylim=(0, 45)),
 'vbs': dict(title='VBS point', TK=478.0,
     ti=[(3.59, -68.21), (3.90, -63.16), (4.27, -58.05), (4.71, -52.89), (5.26, -47.81),
         (5.96, -42.76), (6.86, -37.68), (8.09, -32.26), (9.86, -27.20), (12.63, -22.04),
         (14.83, -19.15), (17.54, -16.42), (20.09, -14.22), (22.96, -12.31), (25.83, -10.79)],
     eM=-0.3198, eD=-0.5460, ti_branch='crystal',
     mono=('AFM-AFE\n(monomers)', 18.8, (17.53, 20.08), wong['orange']),
     Tm=dict(kind='brackets', pts=[(-11.3, 20.08, 22.94), (-5.0, 22.94, 25.81)],
             lower=(33.3, 35.85)),
     cp=(-9.6, 27.5), cp_label='critical pt?', nmhalf=None,
     cryst=('VBS dimer\ncrystal', wong['blue']), xlim=(-90, 40), ylim=(0, 40)),
 'afmfe': dict(title='AFM-FE point', TK=383.0,
     ti=[(3.83, -68.77), (7.66, -36.89), (11.48, -25.90), (15.31, -20.18), (19.14, -16.68),
         (22.97, -14.21), (26.79, -12.14)],
     eM=-0.4605, eD=-0.7636, ti_branch='crystal',
     mono=('AFM-FE\n(monomers)', 21.0, (19.15, 22.98), wong['verm']),
     Tm=dict(kind='brackets', pts=[(-0.8, 22.98, 26.81), (15.0, 22.98, 26.81)], lower=None),
     cp=(-11.0, 28.6), cp_label='critical pt?', nmhalf=None,
     cryst=('zigzag dimer\ncrystal', wong['blue']), xlim=(-90, 30), ylim=(0, 35)),
}
DS_FM = 0.0159 / 0.0357                 # entropy of melting at the FM point from TI (latent heat / T_m)
TI = np.load(sys.argv[2], allow_pickle=True).item()      # ti_free_energy.py output
_lo = TI['low'][48]
_TKD = np.r_[_lo['T'][::-1]] * 114.37; _D = np.r_[_lo['Delta'][::-1]]
def fm_shift(t):
    """2*Delta(T) (T in K), from the TI; 0 above T_m; linear in beta below the lowest computed T."""
    t = np.asarray(t, float); b = 114.37 / np.maximum(t, 1e-6)
    bl = 114.37 / _TKD[0]; slope = (_D[1] - _D[0]) / (114.37 / _TKD[1] - bl)
    v = np.where(t >= _TKD[0], np.interp(t, _TKD, _D), _D[0] + slope * (b - bl))
    return np.where(t < 4.08, 2 * np.minimum(v, 0), 0.0)


def coex_fun(d):
    """liquid/crystal TI coexistence beta*mu_c(T in K): pchip in the computed range, asymptote below."""
    TK = d['TK']; tk = np.array([p[0] for p in d['ti']]); xb = np.array([p[1] for p in d['ti']])
    a = 2 * (d['eD'] - d['eM'])
    t0 = tk[0] / TK
    b = xb[0] - a / t0 - 2 * np.log(t0)
    pch = PchipInterpolator(tk, xb)
    def f(t):
        t = np.asarray(t, float)
        low = a / (t / TK) + 2 * np.log(t / TK) + b
        return np.where(t >= tk[0], pch(np.clip(t, tk[0], tk[-1])), low)
    return f, tk, xb


def panel(ax, key):
    d = P[key]; TK = d['TK']; f, tk, xb = coex_fun(d)
    (x0, x1), (y0, y1) = d['xlim'], d['ylim']
    mlab, Tc, Tcb, mcol = d['mono']; clab, ccol = d['cryst']
    tcp_x, tcp_T = d['cp']

    # ---- crystal pocket & melting line
    if d['ti_branch'] == 'liquid':
        de0 = d['eD'] - d['e_cryst']                       # liquid - crystal at T = 0
        if d['Tm']['kind'] == 'computed_flat':
            Tm = d['Tm']['T']
        else:                                              # stripe: estimate only
            Tm = de0 / DS_FM * TK
        def shift(t):
            if key == 'fm': return fm_shift(t)
            return -2 * de0 * np.clip(1 - t / Tm, 0, None) / (t / TK)
        tt = np.linspace(0.05 * Tm, 0.999 * Tm, 400)
        xcr = f(tt) + shift(tt)                            # crystal / monomer line (inferred)
        T3 = 0.97 * Tm; x3 = float(f(T3) + shift(T3))
        def coex(t):                                       # the line used for shading
            t = np.asarray(t, float)
            return np.where(t < T3, f(t) + shift(np.minimum(t, T3)), f(t))
        if d['Tm']['kind'] == 'computed_flat':
            xm_c0 = d['Tm']['x_from']
            def Tmelt(x):
                s = np.clip((x - x3) / (xm_c0 - x3), 0, 1)
                return np.where(x < x3, -1, np.where(x >= xm_c0, Tm, T3 + (Tm - T3) * (1 - (1 - s) ** 3)))
        else:
            def Tmelt(x):
                return np.where(x < x3, -1, Tm)
    else:                                                  # TI already used the crystal
        coex = f
        pts = d['Tm']['pts']
        xs = [p[0] for p in pts]; Ts = [(p[1] + p[2]) / 2 for p in pts]
        # join to the coexistence line: where the first bracket mid-T meets it
        tq = np.linspace(tk[0], tk[-1], 2000)
        T3 = Ts[0]; x3 = float(f(T3))
        mx = [x3] + xs; mT = [T3] + Ts
        if d['Tm']['lower']:
            mx += [d['Tm']['lower'][0]]; mT += [d['Tm']['lower'][1] + 1.5]
        else:
            mx += [x1]; mT += [Ts[-1]]
        def Tmelt(x):
            return np.where(x < x3, T3, np.interp(x, mx, mT))

    # ---- shading on a grid
    X, Y = np.meshgrid(np.linspace(x0, x1, 700), np.linspace(max(y0, 1e-3), y1, 500))
    xc = coex(Y)
    below_cp = Y < tcp_T
    # above the end point: soft split along the crossover (straight line from cp upward)
    xcross = tcp_x + 0.15 * (Y - tcp_T) * np.sign(1)
    mono_side = np.where(below_cp, X < xc, X < xcross)
    img = np.zeros(X.shape + (4,))
    def paint(mask, col, a):
        img[mask] = to_rgba(col, a)
    if Tc > tcp_T:
        Tord = Tc - (Tc - tcp_T) * np.exp((np.minimum(X, tcp_x) - tcp_x) / ((x1 - x0) / 30))
    else:
        Tord = np.full(X.shape, Tc)
    paint(mono_side & (Y >= Tord), '0.80', 1)                     # PM
    paint(~mono_side, '0.88', 1)                                  # dimer liquid
    paint(mono_side & (Y < Tord), mcol, .40)
    crys = (~mono_side) & (Y < Tmelt(X))
    paint(crys, ccol, .33)
    ax.imshow(img, extent=(x0, x1, y0, y1), origin='lower', aspect='auto', zorder=0,
              interpolation='bilinear')

    # ---- monomer ordering line (computed bracket, flat on the monomer side)
    tt = np.linspace(y0 + 1e-3, y1, 2000)
    x_at_Tc = float(np.interp(Tc, tt, coex(tt)))
    if Tc < tcp_T:   # ordering line meets the first-order line
        ax.fill_between([x0, x_at_Tc], *Tcb, color=mcol, alpha=.30, lw=0, zorder=1)
        ax.plot([x0, x_at_Tc], [Tc, Tc], color=mcol, lw=1.0, zorder=3)
    else:            # FM / stripe: ordering line runs into the TCP / CEP (inferred bend)
        xi = np.linspace(x0, tcp_x, 200)
        yi = Tc - (Tc - tcp_T) * np.exp((xi - tcp_x) / ((x1 - x0) / 30))
        ax.fill_between([x0, x0 + 0.35 * (tcp_x - x0)], *Tcb, color=mcol, alpha=.30, lw=0, zorder=1)
        ax.plot(xi, yi, color=mcol, lw=1.0, ls=DASH, zorder=3)
    ax.plot([x0], [Tc], marker='>', ms=4.5, color=mcol, clip_on=False, zorder=7)

    # ---- coexistence: computed TI part
    t_c = np.linspace(tk[0], tk[-1], 300)
    ax.plot(f(t_c), t_c, color='k', lw=1.1, zorder=4)
    ax.plot(xb, tk, 'o', ms=2.6, color='k', zorder=6)
    t_lo = np.geomspace(max(0.25 * tk[0], 1e-3), tk[0], 100)
    ax.plot(f(t_lo), t_lo, color='k', lw=1.1, ls=DASH, zorder=4)          # asymptote (eqns)
    # beyond the last TI point: to the end point (inferred)
    ax.plot([xb[-1], tcp_x], [tk[-1], tcp_T], color='k', lw=.9, ls=DASH, zorder=4)
    ax.plot(*d['cp'], 'o', ms=4, mfc='white', mec='k', mew=.8, zorder=7)
    ax.annotate(d['cp_label'], d['cp'], xytext=(4, 2), textcoords='offset points', fontsize=6)
    yc = np.linspace(tcp_T, y1, 40)
    ax.plot(tcp_x + 0.15 * (yc - tcp_T), yc, color='0.35', lw=.8, ls=DOT, zorder=3)
    if d['nmhalf']:
        ax.plot(*d['nmhalf'], 's', ms=2.8, color='0.35', zorder=6)

    # ---- crystal: melting and the crystal-corrected line
    if d['ti_branch'] == 'liquid':
        tt2 = np.linspace(0.25 * tk[0], T3, 300)
        ax.plot(f(tt2) + shift(tt2), tt2, color='k', lw=.8, ls=DASH, zorder=4)
        xx = np.linspace(x3, x1, 300)
        if d['Tm']['kind'] == 'computed_flat':
            xm_c0 = d['Tm']['x_from']
            ax.fill_between([xm_c0, x1], *d['Tm']['band'], color=ccol, alpha=.30, lw=0, zorder=2)
            ax.plot([xm_c0, x1], [Tm, Tm], color=ccol, lw=1.1, zorder=3)
            ax.annotate(rf'$T_m={Tm:.2f}$ K (TI, $n_m\!=\!0$)', (x1, Tm), xytext=(-2, 2.5),
                        textcoords='offset points', ha='right', fontsize=5.5, color=ccol)
            if 'superheat' in d['Tm']:
                lo_, hi_ = d['Tm']['superheat']
                ax.fill_between([xm_c0 + 8, x1], lo_, hi_, facecolor='none', edgecolor=ccol, hatch='////',
                                lw=0, alpha=.5, zorder=2)
                ax.annotate('heating MC melts here\n(superheated, crystal frozen)', (x1, hi_), xytext=(-2, 2),
                            textcoords='offset points', ha='right', fontsize=5.3, color=ccol)
            xi_ = np.linspace(x3, xm_c0, 100)
            ax.plot(xi_, Tmelt(xi_), color=ccol, lw=1, ls=DOT, zorder=3)
        else:
            ax.plot(xx, Tmelt(xx), color=ccol, lw=1.1, ls=DASH, zorder=3)
            ax.annotate(rf'$T_m\!\sim\!{Tm:.0f}$ K? (estimate)', (x1, Tm), xytext=(-2, 14),
                        textcoords='offset points', ha='right', fontsize=5.5, color=ccol)
            ax.annotate('heating MC: crystal frozen\n(no dimer moves) up to 19.6 K', (x1, 19.6),
                        xytext=(-2, 0), textcoords='offset points', ha='right', va='center',
                        fontsize=5.5, color=ccol)
            ax.plot([33, x1], [19.6, 19.6], color=ccol, lw=.6, ls=DOT, zorder=3)
        ax.plot(x3, T3, 'D', ms=3.4, mfc='white', mec='k', mew=.8, zorder=7)
    else:
        for (x, lo, hi) in d['Tm']['pts']:
            ax.errorbar(x, (lo + hi) / 2, yerr=(hi - lo) / 2, fmt='o', ms=2.6, color=ccol,
                        capsize=1.5, lw=.9, zorder=6)
        xx = np.linspace(x3, d['Tm']['pts'][-1][0], 100)
        ax.plot(xx, Tmelt(xx), color=ccol, lw=1.1, zorder=3)
        if d['Tm']['lower']:
            lx, lT = d['Tm']['lower']
            ax.annotate('', (lx, lT + 4), (lx, lT), arrowprops=dict(arrowstyle='->', color=ccol, lw=.9))
            ax.plot(lx, lT, '_', ms=6, mew=1.2, color=ccol, zorder=6)
            xx = np.linspace(d['Tm']['pts'][-1][0], lx, 100)
            ax.plot(xx, Tmelt(xx), color=ccol, lw=1, ls=DOT, zorder=3)
            ax.text(lx + 4, lT - 9, '$T_m>36$ K\nat $n_m\\!=\\!0$\n(worm, $L{=}24$)', ha='right',
                    va='top', fontsize=5.5, color=ccol)
        ax.plot(x3, T3, 'D', ms=3.4, mfc='white', mec='k', mew=.8, zorder=7)

    # ---- labels
    ax.text(x0 + 0.17 * (x1 - x0), 0.33 * min(Tc, tcp_T), mlab, ha='center', va='center', fontsize=7)
    ax.text(x0 + 0.10 * (x1 - x0), y0 + 0.94 * (y1 - y0), 'PM', ha='center', va='center', fontsize=7)
    ax.text(x0 + 0.70 * (x1 - x0), y0 + 0.94 * (y1 - y0), 'dimer liquid', ha='center', va='center', fontsize=7)
    cy = {'stripe': 0.72, 'fm': 0.72}.get(key, 0.4) * (Tm if d['ti_branch'] == 'liquid' else T3)
    ax.text(x0 + (0.86 if key == 'stripe' else 0.80) * (x1 - x0), cy, clab, ha='center', va='center', fontsize=6.5,
            color=tuple(0.6 * np.array(ccol)))
    ax.set_xlim(x0, x1); ax.set_ylim(y0, y1)
    ax.set_title(f"{d['title']}  (1 $|J|$ = {TK:.0f} K)", fontsize=8, pad=3)
    ax.set_xlabel(r'$\beta\mu$', labelpad=1); ax.set_ylabel(r'$T$ (K)', labelpad=1)
    sec = ax.secondary_yaxis('right', functions=(lambda t: t / TK, lambda u: u * TK))
    sec.set_ylabel(r'$T$ ($|J|$)', labelpad=2, fontsize=7); sec.tick_params(labelsize=6)


fig, axs = plt.subplots(2, 2, figsize=(17.8 / 2.54, 15.5 / 2.54))
for ax, key in zip(axs.flat, ['fm', 'stripe', 'vbs', 'afmfe']):
    panel(ax, key)
h = [Line2D([], [], color='k', lw=1.1, marker='o', ms=2.6, label='monomer/dimer coexistence, TI (computed)'),
     Line2D([], [], color='k', lw=1.1, ls=DASH, label='low-$T$ asymptote / continuation (inferred)'),
     Line2D([], [], color='k', lw=.8, ls=DASH, label='FM: crystal-corrected line, $+2\\beta\\Delta f$ from TI'),
     Patch(fc=(0, 0, 0, .18), label='ordering / melting bracket from MC (computed)'),
     Line2D([], [], color='0.4', lw=0, marker='>', ms=4.5, label=r'monomer $T_c$ (computed)'),
     Line2D([], [], color=wong['blue'], lw=1, ls=DOT, label='melting line (inferred)'),
     Line2D([], [], color='0.35', lw=.8, ls=DOT, label='crossover (inferred)'),
     Line2D([], [], color='k', lw=0, marker='o', mfc='white', mec='k', ms=4, label='end point (inferred)'),
     Line2D([], [], color='k', lw=0, marker='D', mfc='white', mec='k', ms=3.4, label='triple point (inferred)')]
fig.legend(handles=h, loc='upper center', ncol=3, fontsize=6.3, frameon=False, bbox_to_anchor=(0.5, 1.0),
           handlelength=2.2, columnspacing=1.0)
fig.tight_layout(rect=(0, 0, 1, 0.92), h_pad=1.0, w_pad=1.2)
os.makedirs(outdir, exist_ok=True)
for ext in ('pdf', 'png'):
    p = os.path.join(outdir, f'phase_cartoons_all4_v3.{ext}')
    if os.path.exists(p): raise SystemExit(f'{p} exists; refusing to overwrite')
    fig.savefig(p, dpi=250); print('wrote', p)
for k in P:
    d = P[k]
    if d['ti_branch'] == 'liquid' and d['Tm']['kind'] == 'estimate':
        print(k, 'estimated T_m =', (d['eD'] - d['e_cryst']) / DS_FM * d['TK'], 'K')
