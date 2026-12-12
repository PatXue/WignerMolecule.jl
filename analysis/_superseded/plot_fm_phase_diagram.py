"""Clean FM-point beta*mu - T phase diagram, temperatures in K only.
Input: fm_phase_map.npy from fm_phase_diagram.py (stable phase of M / L / C on a (beta*mu, T) grid,
from the grand potentials of fm_thermo_sweeps.py: TI of the worm/frozen runs + Patrick's fm-anneal).
Computed (solid): M/L, M/C, C/L lines, T <= 9.15 K (highest anneal T with a first-order n_m jump).
Above: the M/L first-order line ends between 9.15 and 12.58 K (anneal: n_m jump 0.69 -> smooth 0.99/0.53/0.17;
FM order on the monomer column 0.58 -> 0.04); drawn dashed into a bracket.  FM ordering of the
monomer phase: Tc = 11.55 K (pure spin model), dotted.
Usage: python3 plot_fm_phase_diagram.py fm_phase_map.npy OUTDIR
"""
import sys, os, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
src, out = sys.argv[1:3]
for ext in ('pdf', 'png'):
    p = os.path.join(out, 'fm_phase_diagram.' + ext)
    if os.path.exists(p): sys.exit('refusing to overwrite ' + p)
d = np.load(src, allow_pickle=True).item()
T = d['T'] * d['TK']; X = d['x']; S = d['stable']
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'cm', 'font.size': 8,
                     'axes.linewidth': .6, 'xtick.major.size': 2, 'ytick.major.size': 2, 'pdf.fonttype': 42})
cM, cL, cC = (0, .620, .451), (.902, .624, 0), (0, .447, .698)
TTOP = 9.15
# boundary of the monomer region: first beta*mu where the stable phase leaves M
xb, tb, ph = [], [], []
for i, t in enumerate(T):
    if t > TTOP: break
    j = np.where(S[i] != 0)[0]
    if len(j) == 0: continue
    j = j[0]; xb.append(0.5 * (X[j - 1] + X[j])); tb.append(t); ph.append(S[i, j])
xb, tb, ph = map(np.array, (xb, tb, ph))
xb = np.convolve(np.r_[[xb[0]] * 4, xb, [xb[-1]] * 4], np.ones(9) / 9, 'valid')   # remove grid staircase
Tm = np.median([T[np.where(S[:, j] == 2)[0].max()] for j in range(len(X)) if (S[:, j] == 2).any()])
xt = X[[j for j in range(len(X)) if (S[:, j] == 2).any()][0]]          # triple point beta*mu
xt = float(np.interp(Tm, tb, xb))
x0, x1, y1 = -20, 40, 13.2
xb[0] = x1
TC, EP = 11.55, (-0.5, 9.15, 12.58)

fig, ax = plt.subplots(figsize=(3.4, 2.6))
# fills (single polygons, so no antialiasing seams)
polyM = np.c_[np.r_[x0, x1, xb, EP[0], EP[0], x0], np.r_[0, 0, tb, TTOP, TC, TC]]
ax.fill(*polyM.T, color=cM, alpha=.18, lw=0)
cr = tb <= Tm; lq = tb >= Tm
ax.fill(*np.c_[np.r_[xb[cr], x1, x1], np.r_[tb[cr], Tm, tb[0]]].T, color=cC, alpha=.18, lw=0)
ax.fill(*np.c_[np.r_[xb[lq], EP[0], EP[0], x0, x0, x1, x1], np.r_[tb[lq], TTOP, TC, TC, y1, y1, Tm]].T, color=cL, alpha=.18, lw=0)
# lines
k = 'k'
ax.plot(xb[cr], tb[cr], color=k, lw=1.1)
ax.plot(xb[lq], tb[lq], color=k, lw=1.1)
ax.plot([xt, x1], [Tm, Tm], color=k, lw=1.1)
ax.plot([xb[-1], EP[0]], [tb[-1], EP[1]], color=k, lw=1.1)
ax.errorbar([EP[0]], [0.5 * (EP[1] + EP[2])], yerr=[[0.5 * (EP[2] - EP[1])]], fmt='none', ecolor=k, elinewidth=.8, capsize=2.2, capthick=.8)
ax.plot([x0, EP[0]], [TC, TC], color=cM, lw=1.0, ls=(0, (1, 1.3)))
ax.plot([xt], [Tm], 'o', ms=3.2, color=k)
# labels
ax.text(-10, 5.5, 'FM\n(monomers)', ha='center', va='center', color=(0, .42, .3))
ax.text(24, 2.6, 'VBS dimer\ncrystal', ha='center', va='center', color=(0, .3, .5))
ax.text(24, 7.5, 'dimer liquid', ha='center', va='center', color=(.6, .4, 0))
ax.text(-19.3, 12.35, 'paramagnet', ha='left', va='center', fontsize=6, color='.35')
ax.text(-19, TC - 0.45, r'$T_c$', fontsize=6.5, color=cM)
ax.text(EP[0] + 1.6, 10.85, 'first-order line ends\nbetween 9.2 and 12.6 K', fontsize=6, va='center', color='.25')
ax.text(39, Tm + 0.2, f'$T_m={Tm:.1f}$ K', ha='right', va='bottom', fontsize=6.5)
ax.annotate(rf'$\beta\mu^*\approx{xt:.1f}$', (xt, Tm), (xt + 6.5, Tm + 1.7), fontsize=6.5,
            arrowprops=dict(arrowstyle='-', lw=.5))
ax.set(xlim=(x0, x1), ylim=(0, y1), xlabel=r'$\beta\mu$', ylabel=r'$T$ (K)')
fig.tight_layout(pad=.3)
for ext in ('pdf', 'png'):
    fig.savefig(os.path.join(out, 'fm_phase_diagram.' + ext), dpi=300)
print('T_m = %.2f K, triple point beta*mu = %.2f' % (Tm, xt))
