"""Analysis of slab.jl traces (crystal / liquid coexistence at full packing).

For every trace (one T, one seed): q_x(t) = fraction of column x's sites whose dimer partner is the
starting VBS one.  Crystal columns have q ~ 1, liquid ones q ~ 0.1-0.2.  A column counts as crystal
when q, averaged over 2 neighbouring columns (the VBS cell is 2 columns wide), exceeds 0.5.
Crystal width W(t) = number of crystal columns.  Interface velocity v = dW/dt from a straight-line fit
over the second half of the run, in columns per 10^6 sweeps (two interfaces, so each moves v/2).
v < 0: crystal melts (T > T_m);  v > 0: crystal grows (T < T_m).
Writes slab_summary.{pdf,png} (W(t), E(t), v(T)), slab_kymographs.{pdf,png} (q(x,t) per run) and
slab_summary.txt into OUTDIR (default: the trace directory).  Refuses to overwrite.
Usage: python3 analyze_slab.py TRACE_DIR [OUTDIR] [--tm-ti 0.0357]
"""
import sys, os, glob, re, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

args = [a for a in sys.argv[1:] if not a.startswith('--')]
TRACE_DIR = args[0]; OUT = args[1] if len(args) > 1 else TRACE_DIR
TM_TI = float(sys.argv[sys.argv.index('--tm-ti') + 1]) if '--tm-ti' in sys.argv else 0.0357
KPERJ = dict(fm=114.37, stripe=436.0, vbs=478.0, afmfe=383.0)

runs = []
for f in sorted(glob.glob(os.path.join(TRACE_DIR, 'slab-*.csv'))):
    m = re.search(r'slab-(\w+)-T([\d.]+)-L(\d+)x(\d+)-seed(\d+)\.csv', os.path.basename(f))
    if not m: continue
    point, T, LX, LY, seed = m.group(1), float(m.group(2)), int(m.group(3)), int(m.group(4)), int(m.group(5))
    d = np.genfromtxt(f, delimiter=',', comments='#', skip_header=2)
    if d.ndim == 1: d = d[None, :]
    if len(d) < 3: print('skip (too short):', f); continue
    sw, E, Q, q = d[:, 0], d[:, 1], d[:, 2], d[:, 3:]
    qs = 0.5 * (q + np.roll(q, -1, axis=1))
    W = (qs > 0.5).sum(1).astype(float)
    h = len(sw) // 2
    pv = np.polyfit(sw[h:] / 1e6, W[h:], 1); pe = np.polyfit(sw[h:] / 1e6, E[h:], 1)
    runs.append(dict(f=f, point=point, T=T, LX=LX, LY=LY, seed=seed, sw=sw, E=E, Q=Q, q=q, W=W,
                     v=pv[0], dEdt=pe[0]))
if not runs: raise SystemExit('no slab traces in ' + TRACE_DIR)
TK = KPERJ[runs[0]['point']]
Ts = sorted({r['T'] for r in runs})

lines = [f'slab runs in {TRACE_DIR}: point {runs[0]["point"]}, {len(runs)} traces',
         ' T (|J|)   T (K)  seed   sweeps    W0 -> W_end (of LX)   v (columns / 1e6 sweeps)   dE/dt (/1e6)']
for r in sorted(runs, key=lambda r: (r['T'], r['seed'])):
    lines.append(f" {r['T']:.4f}  {r['T']*TK:6.2f}  {r['seed']:4d}  {int(r['sw'][-1]):8d}   "
                 f"{r['W'][0]:4.0f} -> {r['W'][-1]:4.0f} (of {r['LX']})   {r['v']:+9.2f}   {r['dEdt']:+.2e}")
vT = np.array([np.mean([r['v'] for r in runs if r['T'] == T]) for T in Ts])
s = np.where(np.diff(np.sign(vT)) != 0)[0]
if len(s):
    i = s[0]; Tx = Ts[i] + (Ts[i + 1] - Ts[i]) * vT[i] / (vT[i] - vT[i + 1])
    lines.append(f'v changes sign between {Ts[i]:.4f} and {Ts[i+1]:.4f} |J| '
                 f'({Ts[i]*TK:.2f}-{Ts[i+1]*TK:.2f} K); linear interpolation T_m ~ {Tx:.4f} |J| = {Tx*TK:.2f} K')
else:
    lines.append('v does not change sign over the T range: ' +
                 ('crystal grows everywhere (T_m above the range)' if vT.min() > 0 else
                  'crystal shrinks everywhere (T_m below the range)' if vT.max() < 0 else 'mixed'))
lines.append(f'(TI value: T_m = {TM_TI:.4f} |J| = {TM_TI*TK:.2f} K)  A |v| comparable to the scatter between '
             'seeds means no measurable motion on this run length, not coexistence.')
print('\n'.join(lines))

os.makedirs(OUT, exist_ok=True)
def save(fig, name):
    for ext in ('pdf', 'png'):
        p = os.path.join(OUT, f'{name}.{ext}')
        if os.path.exists(p): raise SystemExit(f'{p} exists; refusing to overwrite')
        fig.savefig(p, dpi=200); print('wrote', p)
p = os.path.join(OUT, 'slab_summary.txt')
if os.path.exists(p): raise SystemExit(f'{p} exists; refusing to overwrite')
open(p, 'w').write('\n'.join(lines) + '\n')

plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'cm', 'font.size': 8})
cmap = plt.get_cmap('coolwarm')
col = {T: cmap(i / max(1, len(Ts) - 1)) for i, T in enumerate(Ts)}
fig, ax = plt.subplots(1, 3, figsize=(17.8 / 2.54, 6.2 / 2.54))
for r in runs:
    lab = f"{r['T']:.4f} |J| = {r['T']*TK:.2f} K" if r['seed'] == min(x['seed'] for x in runs if x['T'] == r['T']) else None
    ax[0].plot(r['sw'] / 1e6, r['W'] / r['LX'], color=col[r['T']], lw=.9, label=lab)
    ax[1].plot(r['sw'] / 1e6, r['E'], color=col[r['T']], lw=.9)
ax[0].set_xlabel('sweeps / $10^6$'); ax[0].set_ylabel('crystal fraction $W/L_x$'); ax[0].set_ylim(0, 1)
ax[0].legend(fontsize=5.5, frameon=False)
ax[1].set_xlabel('sweeps / $10^6$'); ax[1].set_ylabel('$E$ per site ($|J|$)')
for r in runs:
    ax[2].plot(r['T'] * TK, r['v'], 'o', ms=3, color=col[r['T']])
ax[2].plot(np.array(Ts) * TK, vT, 'k-', lw=.8)
ax[2].axhline(0, color='0.5', lw=.5); ax[2].axvline(TM_TI * TK, color='C0', ls=':', lw=.8)
ax[2].text(TM_TI * TK, ax[2].get_ylim()[1], ' TI $T_m$', color='C0', fontsize=6, va='top')
ax[2].set_xlabel('$T$ (K)'); ax[2].set_ylabel('$dW/dt$ (columns / $10^6$ sweeps)')
sx = ax[2].secondary_xaxis('top', functions=(lambda t: t / TK, lambda u: u * TK)); sx.set_xlabel('$T$ ($|J|$)')
fig.tight_layout(); save(fig, 'slab_summary')

n = len(runs); nc = min(4, n); nr = int(np.ceil(n / nc))
fig, axs = plt.subplots(nr, nc, figsize=(17.8 / 2.54, 4.2 / 2.54 * nr), squeeze=False)
for a, r in zip(axs.flat, sorted(runs, key=lambda r: (r['T'], r['seed']))):
    a.imshow(r['q'], aspect='auto', origin='lower', cmap='Blues', vmin=0, vmax=1,
             extent=(0.5, r['LX'] + 0.5, 0, r['sw'][-1] / 1e6))
    a.set_title(f"T = {r['T']:.4f} |J| = {r['T']*TK:.2f} K, seed {r['seed']}", fontsize=6.5)
    a.set_xlabel('column $x$', fontsize=7); a.set_ylabel('sweeps / $10^6$', fontsize=7)
for a in axs.flat[n:]: a.axis('off')
fig.tight_layout(); save(fig, 'slab_kymographs')
