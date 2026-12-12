"""Schematic beta*mu - T phase diagram at the FM point (WignerParams(5, 9)).
Solid line: monomer/dimer first-order coexistence from thermodynamic integration (fm_ti.py)
of the fm-anneal data; points are the integrated crossings, the curve below 3.4 K is the fit
beta*mu_c = a/T + 2 ln T + b (a = 0.463, b = -1.72, T in units of |J|).
Everything else (Ising line, tricritical point, crossover, dimer crystal) is schematic.
Usage: python fm_phase_cartoon.py <fm-anneal.results.json> <outdir>
"""
import sys, os, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.interpolate import PchipInterpolator
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fm_ti import load, coexistence

json_path, outdir = sys.argv[1], sys.argv[2]
H0 = 9.85559574331755          # norm of all_params[(45,5,20,9)] in meV
KB = 8.617333262e-2            # meV/K
TK = H0 / KB                   # 1 simulation unit of T in K  (~114.4 K)

T, bm, E, Eerr, nm = load(json_path)
r = coexistence(T, bm, E, nm, len(T) - 1, 0, 15, 'pchip')
Tti, bmc = r[:, 0], r[:, 1]
keep = Tti <= 0.08 + 1e-9                     # 0.11 is the reference (PM crossover), not a transition
Tti, bmc = Tti[keep], bmc[keep]
a, b = 0.463, -1.718
fit = lambda t: a / t + 2 * np.log(t) + b

# schematic anchors (K, beta*mu)
Tc_ising = 11.55                              # paper Table II, FM point
tcp = (-0.6, 10.2)                            # tricritical point: between TI(9.2 K, first order) and 12.6 K (smooth)
x_cross_hi = -0.88                            # n_m = 1/2 at 12.6 K from data
xmin, xmax, ymax = -20, 40, 14.0

wong = [(0/255, 114/255, 178/255), (230/255, 159/255, 0), (0, 158/255, 115/255)]
snow3 = (205/255, 201/255, 201/255)

plt.rcParams.update({'font.family': 'serif', 'font.serif': ['cmr10'], 'mathtext.fontset': 'cm',
                     'axes.formatter.use_mathtext': True, 'axes.unicode_minus': False, 'font.size': 9,
                     'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
                     'xtick.major.size': 2, 'ytick.major.size': 2, 'xtick.direction': 'out',
                     'ytick.direction': 'out', 'pdf.fonttype': 42})

def make(show_mc, fname):
    w = 8.5 / 2.54
    fig, ax = plt.subplots(figsize=(w, 0.72 * w))
    ax.set_facecolor(snow3)

    # first-order line: fit below 0.03, then pchip through TI points up to the TCP
    t_low = np.geomspace(0.004, 0.03, 200)
    x_low = fit(t_low)
    hiT = np.r_[Tti[Tti >= 0.03] * TK, tcp[1]]
    hiX = np.r_[bmc[Tti >= 0.03], tcp[0]]
    o = np.argsort(hiT)
    t_hi = np.linspace(hiT[o][0], hiT[o][-1], 100)
    x_hi = PchipInterpolator(hiT[o], hiX[o])(t_hi)
    X1 = np.r_[x_low, x_hi]; Y1 = np.r_[t_low * TK, t_hi]

    # Ising line (schematic): flat at Tc for very negative beta*mu, bending into the TCP
    xi = np.linspace(xmin, tcp[0], 200)
    yi = Tc_ising - (Tc_ising - tcp[1]) * np.exp((xi - tcp[0]) / 2.0)

    # FM region: bounded by the Ising line (left -> TCP) and the first-order line (TCP -> low T)
    bx = np.r_[xi, X1[::-1]]; by = np.r_[yi, Y1[::-1]]
    m = bx <= xmax
    bx, by = bx[m], by[m]
    ax.fill(np.r_[xmin, bx, xmax, xmax], np.r_[0, by, by[-1], 0], color=wong[2], alpha=0.35, lw=0)

    # dimer crystal (expected at low T, not observed): between the first-order line and T = tx
    tx = 3.7
    xx = np.linspace(np.interp(tx, Y1, X1), xmax, 300)
    order = np.argsort(X1)
    ylow = np.interp(xx, X1[order], Y1[order])
    ax.fill_between(xx, ylow, tx, facecolor=(*wong[0], 0.15), edgecolor=(*wong[0], 0.55),
                    hatch='////', lw=0)
    ax.plot(xx, np.full_like(xx, tx), ls=(0, (2, 2)), color=wong[0], lw=0.8)

    # lines
    ax.plot(X1, Y1, color='k', lw=1.1, solid_capstyle='butt')
    ax.plot(xi, yi, color='k', lw=0.9, ls=(0, (4, 2)))
    yc = np.linspace(tcp[1], ymax, 50)
    xc = tcp[0] + (x_cross_hi - tcp[0]) * (yc - tcp[1]) / (12.6 - tcp[1])
    ax.plot(xc, yc, color='0.25', lw=0.8, ls=(0, (1, 1.5)))
    ax.plot(Tti * 0 + bmc, Tti * TK, 'o', ms=2.6, mfc='k', mec='k', zorder=5)
    ax.plot(*tcp, 'o', ms=4, mfc='white', mec='k', mew=0.8, zorder=6)

    if show_mc:
        ax.plot([2.1, 2.1], [0, 0.03 * TK], color='0.45', lw=0.8, ls=(0, (3, 1.5)))
        ax.annotate('MC jump\n(not equilibrated)', xy=(2.1, 2.2), xytext=(9, 6.6), fontsize=7,
                    color='0.3', arrowprops=dict(arrowstyle='-', color='0.45', lw=0.5))

    # labels
    ax.text(-12.5, 4.5, 'FM\n(monomers)', ha='center', va='center')
    ax.text(-12.5, 12.8, 'PM', ha='center', va='center')
    ax.text(22, 9.5, 'dimer liquid', ha='center', va='center')
    ax.text(27, 2.0, 'dimer\ncrystal?', ha='center', va='center', fontsize=7.5,
            bbox=dict(fc=snow3, ec='none', pad=0.6))
    ax.text(tcp[0] + 0.9, tcp[1] - 0.15, 'TCP?', fontsize=7, va='top')
    ax.annotate(r'$\beta\mu_c \simeq 2\Delta e/T$', xy=(fit(0.0165), 0.0165 * TK), xytext=(23, 4.6),
                fontsize=8, arrowprops=dict(arrowstyle='-', lw=0.5))

    ax.set_xlim(xmin, xmax); ax.set_ylim(0, ymax)
    ax.set_xlabel(r'$\beta\mu$', labelpad=1); ax.set_ylabel(r'$T$ (K)', labelpad=1)
    ax.set_title('FM point: monomer/dimer phases', fontsize=9, pad=3)
    fig.tight_layout(pad=0.2)
    for ext in ('pdf', 'png'):
        p = os.path.join(outdir, f'{fname}.{ext}')
        if os.path.exists(p): raise SystemExit(f'{p} exists; refusing to overwrite')
        fig.savefig(p, dpi=300)
        print('wrote', p)

os.makedirs(outdir, exist_ok=True)
make(False, 'fm_phase_cartoon')
make(True, 'fm_phase_cartoon_with_mc')
