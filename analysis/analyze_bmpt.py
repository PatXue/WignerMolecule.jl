"""Analysis of bmpt_scan.jl traces: is the end of the FM monomer/dimer first-order line a CEP or a TCP?

For every (T, L) and beta*mu slot: <n_m>, chi_n = N var(n_m) (= d<n_m>/d(beta*mu) up to sign), <|m|>,
Binder U4 = 1 - <m^4>/(3<m^2>^2) of the FM order m = sum(eta_z)/N.
Reading (per T, compare L = 24 and 48):
  first-order n_m jump:  chi_n/N at its peak ~ (Delta n)^2/4, roughly L-independent; n_m histogram
                         at the peak slot bimodal (if the run tunnels; otherwise hysteresis between slots)
  smooth crossover:      chi_n peak L-independent, so chi_n/N falls ~ 1/L^2
  CEP signature:         a T where the n_m jump persists but <|m|> is small and falls with L on BOTH sides
  TCP signature:         the n_m jump and the FM order vanish at the same T
Usage: python3 analyze_bmpt.py DIR [DIR ...] [--out OUTDIR]   (writes bmpt_summary.{pdf,png,txt}; no overwrite)
"""
import sys, os, glob, re, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

args = sys.argv[1:]
out = None
if '--out' in args:
    i = args.index('--out'); out = args[i + 1]; del args[i:i + 2]
dirs = args; out = out or dirs[-1]
for ext in ('pdf', 'png', 'txt'):
    p = os.path.join(out, 'bmpt_summary.' + ext)
    if os.path.exists(p): sys.exit('refusing to overwrite ' + p)

runs = []
for d in dirs:
    for f in sorted(glob.glob(os.path.join(d, 'bmpt-*.csv'))):
        hdr = [l for l in open(f) if l.startswith('#')]
        if not any(l.startswith('# done') for l in hdr):
            print('skipping unfinished', f); continue
        TK = float(re.search(r'-T([\d.]+)K-', f).group(1)); L = int(re.search(r'-L(\d+)\.csv', f).group(1))
        bm = np.array([float(x) for x in [l for l in hdr if l.startswith('# betamu')][0].split('=')[1].split()])
        accl = [l for l in hdr if l.startswith('# swap')][0].split(':')[1].split()
        D = np.array([l.split(',') for l in open(f) if l[0].isdigit()], float)
        nm, m, e = D[:, 1::3], D[:, 2::3], D[:, 3::3]
        N = L * L
        runs.append(dict(TK=TK, L=L, bm=bm, nm=nm, m=m, e=e, N=N, acc=np.array(accl, float),
                         nm_mean=nm.mean(0), chi=N * nm.var(0), am=np.abs(m).mean(0),
                         U=1 - (m ** 4).mean(0) / (3 * (m ** 2).mean(0) ** 2)))
if not runs: sys.exit('no finished traces')
TKs = sorted({r['TK'] for r in runs}); Ls = sorted({r['L'] for r in runs})
lines = ['bmpt summary: dirs ' + ' '.join(dirs),
         '  T(K)    L   bm*(chi max)  chi/N max   n_m [left, right of bm*+-0.5]   <|m|> [left, right]   U4 [left, right]   min swap acc']
for TK in TKs:
    for L in Ls:
        r = [x for x in runs if x['TK'] == TK and x['L'] == L]
        if not r: continue
        r = r[0]; k = int(np.argmax(r['chi'])); bm = r['bm']
        kl = int(np.argmin(abs(bm - (bm[k] - 0.5)))); kr = int(np.argmin(abs(bm - (bm[k] + 0.5))))
        lines.append(f"  {TK:5.2f}  {L:3d}   {bm[k]:+6.2f}        {r['chi'][k] / r['N']:.4f}      "
                     f"[{r['nm_mean'][kl]:.3f}, {r['nm_mean'][kr]:.3f}]                 "
                     f"[{r['am'][kl]:.3f}, {r['am'][kr]:.3f}]        [{r['U'][kl]:+.2f}, {r['U'][kr]:+.2f}]        {r['acc'].min():.2f}")
txt = '\n'.join(lines); print(txt)
open(os.path.join(out, 'bmpt_summary.txt'), 'w').write(txt + '\n')

plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'cm', 'font.size': 7})
fig, ax = plt.subplots(4, len(TKs), figsize=(1.9 * len(TKs) + 0.6, 7.2), squeeze=False)
sty = {L: dict(ls='-' if i == len(Ls) - 1 else '--', marker='o' if i == len(Ls) - 1 else 's', ms=2)
       for i, L in enumerate(Ls)}
for j, TK in enumerate(TKs):
    for r in [x for x in runs if x['TK'] == TK]:
        s = sty[r['L']]; lab = f"L={r['L']}"
        ax[0, j].plot(r['bm'], r['nm_mean'], label=lab, **s)
        ax[1, j].plot(r['bm'], r['chi'] / r['N'], label=lab, **s)
        ax[2, j].plot(r['bm'], r['am'], label=lab, **s)
        if r['L'] == max(Ls):
            k = int(np.argmax(r['chi']))
            ax[3, j].hist(r['nm'][:, k], bins=40, density=True, histtype='step', color='k')
            ax[3, j].set_xlabel(f"$n_m$ at $\\beta\\mu$={r['bm'][k]:+.2f}, L={r['L']}")
    ax[0, j].set_title(f'{TK:.2f} K')
ax[0, 0].set_ylabel(r'$\langle n_m\rangle$'); ax[1, 0].set_ylabel(r'$\mathrm{var}(n_m) = \chi_n/N$')
ax[2, 0].set_ylabel(r'$\langle|m|\rangle$ (FM)'); ax[3, 0].set_ylabel('histogram')
ax[0, 0].legend(fontsize=6, frameon=False)
for j in range(len(TKs)):
    ax[2, j].set_xlabel(r'$\beta\mu$')
fig.tight_layout(pad=.4)
for ext in ('pdf', 'png'):
    fig.savefig(os.path.join(out, 'bmpt_summary.' + ext), dpi=200)
print('wrote', os.path.join(out, 'bmpt_summary.{pdf,png,txt}'))
