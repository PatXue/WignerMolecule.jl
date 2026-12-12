"""Analyze vbs_melt.jl output: VBS order vs T per (beta*mu, L), heating (:vbs start) and cooling (:rand_dimer start).
Order = sum of max of sk_corr_part_K, K2, K3 (saturated value 0.125).  Per branch: crystal start melts at the first T with
order < sat/2; rand start orders up to the last T with order > sat/2 (hysteresis window brackets T_m).  Also tau-free sanity:
reports E(heating) - E(cooling) at each T (they must agree where both are equilibrated).
Usage: python3 analyze_vbs_melt.py DIR [DIR...] [--out OUTDIR]     writes vbs_melt_summary.{txt,png,pdf} (refuses to overwrite)
Temperatures in K (1 |J| = 478 K) and |J|.
"""
import sys, os, glob, json, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
args = sys.argv[1:]; out = '.'
if '--out' in args: i = args.index('--out'); out = args[i + 1]; del args[i:i + 2]
TK = 478.0
def cx(x):
    if isinstance(x, dict): return complex(x['re'], x['im'])
    if isinstance(x, list): return [cx(y) for y in x]
    return x
def val(r, k, f='mean'): return float(np.real(np.array(cx(r[k][f]), dtype=complex)).ravel()[0])
rows = []
for d in args:
    for f in glob.glob(os.path.join(d, '*.results.json')):
        for t in json.load(open(f)):
            p, r = t['parameters'], t['results']
            if 'Energy' not in r or p.get('point') != 'vbs' or 'bm' not in p: continue
            op = sum(float(np.real(np.array(cx(r[k]['mean']), dtype=complex)).max()) for k in ('sk_corr_part_K', 'sk_corr_part_K2', 'sk_corr_part_K3'))
            rows.append(dict(bm=p['bm'], L=int(p['Lx']), T=p['T'] * TK, init=str(p['init_type']), op=op, E=val(r, 'Energy'),
                             dE=val(r, 'Energy', 'error'), nm=val(r, 'n_monomer')))
if not rows: sys.exit('no vbs_melt results found')
for ext in ('txt', 'png', 'pdf'):
    if os.path.exists(os.path.join(out, 'vbs_melt_summary.' + ext)): sys.exit('refusing to overwrite')
lines = ['VBS melting: order = sum of max sk_corr_part_K/K2/K3 (crystal 0.125).  T in K (/478 -> |J|).']
BMS = sorted({r['bm'] for r in rows}); LSZ = sorted({r['L'] for r in rows})
fig, axs = plt.subplots(len(LSZ), len(BMS), figsize=(2.3 * len(BMS), 2.1 * len(LSZ)), squeeze=False, sharey=True)
win = {}
for i, L in enumerate(LSZ):
    for j, bm in enumerate(BMS):
        R = [r for r in rows if r['L'] == L and r['bm'] == bm]
        ax = axs[i, j]; ax.set_title(f'L={L}, $\\beta\\mu$={bm:g}', fontsize=7)
        res = {}
        for init, mk in (('vbs', 'o-'), ('rand_dimer', 's--')):
            B = sorted([r for r in R if r['init'].lstrip(':') == init], key=lambda r: r['T'])
            if not B: continue
            T = np.array([r['T'] for r in B]); op = np.array([r['op'] for r in B])
            ax.plot(T, op, mk, ms=3, label=init); res[init] = (T, op, B)
        if 'vbs' in res:
            T, op, _ = res['vbs']; half = 0.5 * op.max()
            lost = T[op < half]; melt = lost.min() if len(lost) else None
        else: melt = None
        if 'rand_dimer' in res:
            T, op, _ = res['rand_dimer']; ordered = T[op > 0.5 * 0.125]; orders = ordered.max() if len(ordered) else None
        else: orders = None
        win[(L, bm)] = (orders, melt)
        lines.append(f'L={L:3d} beta*mu={bm:6g}: heating (crystal start) first T with order < 0.0625: '
                     + (f'{melt:.1f} K ({melt/TK:.4f} |J|)' if melt else 'not melted in window')
                     + ';  cooling (rand start) orders up to: ' + (f'{orders:.1f} K' if orders else 'never orders'))
        if 'vbs' in res and 'rand_dimer' in res:
            a, b = res['vbs'][2], res['rand_dimer'][2]
            for ra in a:
                rb = [x for x in b if abs(x['T'] - ra['T']) < 1e-9]
                if rb: lines.append(f"      T={ra['T']:5.1f} K: order {ra['op']:.3f} / {rb[0]['op']:.3f}   n_m {ra['nm']:.3f} / {rb[0]['nm']:.3f}   dE(heat-cool) = {ra['E']-rb[0]['E']:+.1e} +- {np.hypot(ra['dE'], rb[0]['dE']):.0e}")
        ax.axhline(0.0625, color='.7', lw=.5); ax.set_xlabel('T (K)', fontsize=6)
        if j == 0: ax.set_ylabel('VBS order', fontsize=6)
        ax.tick_params(labelsize=6)
axs[0, 0].legend(fontsize=5)
fig.tight_layout(); fig.savefig(os.path.join(out, 'vbs_melt_summary.png'), dpi=200); fig.savefig(os.path.join(out, 'vbs_melt_summary.pdf'))
lines += ['', 'T_m bracket per beta*mu (largest L): [cooling orders up to, heating melts at] vs anneal brackets (-11.3: 20.1-22.9 K; -5: 22.9-25.8 K)']
for bm in BMS:
    L = LSZ[-1]; o, m = win[(L, bm)]; lines.append(f'  beta*mu={bm:6g}: [{o if o else float("nan"):.1f}, {m if m else float("nan"):.1f}] K')
open(os.path.join(out, 'vbs_melt_summary.txt'), 'w').write('\n'.join(lines) + '\n'); print('\n'.join(lines))
