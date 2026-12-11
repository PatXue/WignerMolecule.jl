"""FM-point (WignerParams(5, 9)) beta*mu - T phase diagram, v2: adds the VBS dimer crystal.

Computed (solid / filled symbols):
  * monomer/dimer coexistence from thermodynamic integration of fm-anneal (fm_ti.py),
    using the dimer-LIQUID branch; points + pchip between them (T = 1.1 ... 9.2 K)
  * VBS-crystal melting at full packing (n_m ~ 0), worm MC, L = 24, heating from the VBS
    state: order 0.116 at 8.0 K, 0.062 at 8.6 K, 0.002 at 9.7 K (upper bound: superheating;
    cooling runs never nucleate).  Drawn for beta*mu >= 12, where fm-anneal has n_m < 1e-3.
  * Tc = 11.55 K of the pure FM spin model (beta*mu -> -inf), paper Table II
Inferred (dashed / dotted / open symbols):
  * melting line continued down to the FM line, triple point FM / VBS / liquid
  * shift of the coexistence line by the crystal free-energy gain,
      delta(beta*mu_c) = -2 beta df,  df = 0.016 |J| (1 - T/T_m)  (linear guess)
  * Ising line from Tc, where it meets the first-order line (TCP or CEP + critical point),
    PM <-> dimer-liquid crossover (n_m = 1/2 at 12.6 K from data)
Usage: python fm_phase_cartoon_v2.py <fm-anneal.results.json> <outdir>
"""
import sys, os, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.interpolate import PchipInterpolator
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fm_ti import load, coexistence

json_path, outdir = sys.argv[1], sys.argv[2]
TK = 9.85559574331755 / 8.617333262e-2       # K per |J| (~114.4 K)

T, bm, E, Eerr, nm = load(json_path)
r = coexistence(T, bm, E, nm, len(T) - 1, 0, 15, 'pchip')
Tti, bmc = r[:, 0], r[:, 1]
keep = Tti <= 0.08 + 1e-9                    # 0.11 K is the reference row, not a transition
Tti, bmc = Tti[keep], bmc[keep]

xmin, xmax, ymax = -20, 40, 14.0
Tm_lo, Tm_mid, Tm_hi = 8.0, 8.6, 9.7         # K, crystal melting at full packing (L = 24)
Tc_ising = 11.55
tcp = (-0.6, 10.2)
x_cross_hi = -0.88
df0, Tm_u = 0.016, Tm_mid / TK               # crystal - liquid energy gap at T -> 0, |J|

wong = [(0/255, 114/255, 178/255), (230/255, 159/255, 0), (0, 158/255, 115/255),
        (213/255, 94/255, 0)]
snow3 = (205/255, 201/255, 201/255)
plt.rcParams.update({'font.family': 'serif', 'font.serif': ['cmr10'], 'mathtext.fontset': 'cm',
                     'axes.formatter.use_mathtext': True, 'axes.unicode_minus': False, 'font.size': 9,
                     'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
                     'xtick.major.size': 2, 'ytick.major.size': 2, 'xtick.direction': 'out',
                     'ytick.direction': 'out', 'pdf.fonttype': 42})

# computed first-order line: pchip through TI points (x as a function of T)
o = np.argsort(Tti)
tK = Tti[o] * TK; xb = bmc[o]
_p = PchipInterpolator(tK, xb)
a_fit, b_fit = 0.463, -1.718                 # low-T fit beta*mu_c = a/T + 2 ln T + b (T in |J|)
def f_ti(tK_):
    tK_ = np.asarray(tK_, float)
    lo = a_fit / (tK_ / TK) + 2 * np.log(tK_ / TK) + b_fit
    return np.where(tK_ >= tK[0], _p(np.clip(tK_, tK[0], None)), lo)
t_ti = np.linspace(tK[0], tK[-1], 400)       # computed range
x_ti = f_ti(t_ti)
t_lo = np.geomspace(0.75, tK[0], 100)        # below lowest plotted TI point: fit (asymptotics)
x_lo = f_ti(t_lo)

# inferred crystal correction below the triple point
def shift(tK_):
    t = tK_ / TK
    df = df0 * np.clip(1 - t / Tm_u, 0, None)
    return -2 * df / t

# triple point: where the corrected line reaches the melting line (taken slightly below Tm_mid)
T3 = 7.8
x3 = float(f_ti(T3) + shift(T3))

# melting line: computed at full packing for x >= 12, inferred bend down to the triple point
xm_c = np.linspace(12, xmax, 50)
xm_i = np.linspace(x3, 12, 100)
s = (xm_i - x3) / (12 - x3)
ym_i = T3 + (Tm_mid - T3) * (1 - (1 - s) ** 3)

# Ising line (inferred) from Tc at x -> -inf to the TCP
xi = np.linspace(xmin, tcp[0], 200)
yi = Tc_ising - (Tc_ising - tcp[1]) * np.exp((xi - tcp[0]) / 2.0)
# first-order line above the last TI point up to the TCP (inferred)
t_up = np.linspace(tK[-1], tcp[1], 50)
x_up = np.interp(t_up, [tK[-1], tcp[1]], [xb[-1], tcp[0]])


def make(fname):
    w = 8.5 / 2.54
    fig, ax = plt.subplots(figsize=(w, 0.92 * w))
    ax.set_facecolor(snow3)

    # FM region
    Xb = np.r_[xi, x_up[::-1], x_ti[::-1], x_lo[::-1]]
    Yb = np.r_[yi, t_up[::-1], t_ti[::-1], t_lo[::-1]]
    m = Xb <= xmax
    ax.fill(np.r_[xmin, Xb[m], xmax, xmax], np.r_[0, Yb[m], Yb[m][-1], 0],
            color=wong[2], alpha=0.35, lw=0)

    # VBS crystal region: right of the FM line, below the melting line
    xx = np.linspace(x3, xmax, 400)
    ytop = np.where(xx >= 12, Tm_mid, np.interp(xx, xm_i, ym_i))
    tt = np.linspace(0.75, T3, 400)
    xl = f_ti(tt) + shift(tt)
    ybot = np.interp(xx, xl[::-1], tt[::-1], left=T3, right=0)
    ybot = np.minimum(ybot, ytop)
    ax.fill_between(xx, ybot, ytop, color=wong[0], alpha=0.28, lw=0)

    # computed melting band at full packing
    ax.fill_between([12, xmax], Tm_lo, Tm_hi, color=wong[0], alpha=0.30, lw=0)
    ax.plot(xm_c, np.full_like(xm_c, Tm_mid), color=wong[0], lw=1.1)
    # inferred melting continuation
    ax.plot(xm_i, ym_i, color=wong[0], lw=1.0, ls=(0, (1.2, 1.2)))

    # computed TI line + points
    ax.plot(x_ti, t_ti, color='k', lw=1.1)
    ax.plot(xb, tK, 'o', ms=3, mfc='k', mec='k', zorder=6)
    ax.plot(x_lo, t_lo, color='k', lw=1.1, ls=(0, (3, 1.6)))   # asymptotic fit, below plotted points
    # inferred: crystal-corrected line below T3, extension to TCP, Ising line, crossover
    tc = np.linspace(0.75, T3, 300)
    ax.plot(f_ti(tc) + shift(tc), tc, color='k', lw=0.8, ls=(0, (3, 1.6)))
    ax.plot(x_up, t_up, color='k', lw=0.9, ls=(0, (3, 1.6)))
    ax.plot(xi, yi, color='k', lw=0.9, ls=(0, (3, 1.6)))
    yc = np.linspace(tcp[1], ymax, 50)
    xc = tcp[0] + (x_cross_hi - tcp[0]) * (yc - tcp[1]) / (12.6 - tcp[1])
    ax.plot(xc, yc, color='0.3', lw=0.8, ls=(0, (1, 1.5)))
    # computed anchors: Tc of spin model, n_m = 1/2 at 12.6 K
    ax.plot([xmin], [Tc_ising], marker='>', ms=5, color='k', clip_on=False, zorder=7)
    ax.plot([x_cross_hi], [12.6], marker='s', ms=3, mfc='0.3', mec='0.3', zorder=6)
    # inferred special points
    ax.plot(*tcp, 'o', ms=4.2, mfc='white', mec='k', mew=0.8, zorder=7)
    ax.plot(x3, T3, 'D', ms=3.8, mfc='white', mec='k', mew=0.8, zorder=7)

    # labels
    ax.text(-11.5, 4.5, 'FM\n(monomers)', ha='center', va='center')
    ax.text(-11.5, 13.0, 'PM', ha='center', va='center')
    ax.text(24, 11.6, 'dimer liquid', ha='center', va='center')
    ax.text(25, 4.6, 'VBS dimer\ncrystal', ha='center', va='center', color=(0, 0.25, 0.45))
    ax.text(tcp[0] + 1.0, tcp[1] + 0.1, 'TCP / CEP?', fontsize=6.5, va='bottom')
    ax.text(x3 - 1.0, T3 - 0.1, 'triple pt?', fontsize=6.5, va='top', ha='right')
    ax.text(xmin + 0.8, Tc_ising - 0.25, r'$T_c$', fontsize=7, va='top')

    ax.set_xlim(xmin, xmax); ax.set_ylim(0, ymax)
    ax.set_xlabel(r'$\beta\mu$', labelpad=1); ax.set_ylabel(r'$T$ (K)', labelpad=1)

    h = [Line2D([], [], color='k', lw=1.1, marker='o', ms=3, label='coexistence, TI (computed)'),
         Patch(fc=(*wong[0], 0.45), ec=wong[0], lw=0.8,
               label=r'VBS melting at $n_m\!\approx\!0$, $L{=}24$ (computed)'),
         Line2D([], [], color='k', lw=0, marker='>', ms=5, label=r'$T_c$ at $\beta\mu\to-\infty$ (computed)'),
         Line2D([], [], color='0.3', lw=0, marker='s', ms=3, label=r'$n_m{=}1/2$ at 12.6 K (computed)'),
         Line2D([], [], color='k', lw=0.9, ls=(0, (3, 1.6)), label='transition lines (inferred)'),
         Line2D([], [], color=wong[0], lw=1.0, ls=(0, (1.2, 1.2)), label='melting line (inferred)'),
         Line2D([], [], color='0.3', lw=0.8, ls=(0, (1, 1.5)), label='crossover (inferred)')]
    ax.legend(handles=h, loc='upper center', bbox_to_anchor=(0.5, 1.30), ncol=2, fontsize=6,
              frameon=False, handlelength=2.2, columnspacing=0.8, labelspacing=0.3)
    fig.tight_layout(pad=0.2)
    for ext in ('pdf', 'png'):
        p = os.path.join(outdir, f'{fname}.{ext}')
        if os.path.exists(p): raise SystemExit(f'{p} exists; refusing to overwrite')
        fig.savefig(p, dpi=300)
        print('wrote', p)


os.makedirs(outdir, exist_ok=True)
print('TI points (T K, beta*mu):', np.round(np.c_[tK, xb], 2).tolist())
print('triple point (inferred):', round(x3, 2), T3)
make('fm_phase_cartoon_v2')
