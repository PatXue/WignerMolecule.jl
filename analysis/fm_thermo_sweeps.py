"""FM point: grand potential, energy and entropy of the monomer phase (M), dimer liquid (L) and
VBS dimer crystal (C) along T at fixed beta*mu.

Ensemble (Patrick's DimerMC): Xi(beta, bm) = sum_conf int d eta  exp(-beta E + bm N_d),  bm = beta*mu,
g = ln(Xi)/N = -beta*omega  (per site),   dg/dbeta|_bm = -e,   dg/dbm|_beta = n_d = (1 - n_m)/2,
s = g + beta*e - bm*n_d.   ln Omega_eta (the per-site eta measure) is set to 0: it is the same for
all phases, so it cancels in every difference.

L, C (n_m ~ 0, n_d = 1/2):  g = -beta f + bm/2 - int_bm^20 (n_d^L - 1/2) dbm' (the last term from
     the anneal rows, only matters for bm < ~10 near T_ref);  beta f from ti_free_energy.py:
     beta f_L = -s_dim + int_0^beta e_L,   beta f_C = int_0^beta e_fr - int_beta^beta0 (e_cr - e_fr).
M:   g_M - g_L from the anneal TI (dimer_ti.py): column bm=-20 from T_ref = 0.11 |J|, crossover row at
     T_ref to bm=20, liquid column bm=20; row integrals of n_d at the anneal temperatures, linearly
     interpolated in T between them (n_d^M < 1e-3 there, so this matters little).
Crystal drawn only up to 0.065 |J| (7.4 K); above that the worm crystal melts on heating.
Below 0.005 |J| (lowest frozen run) the crystal energy is continued harmonically, e = e0 + T (C = 1.00 measured).
Usage: python3 fm_thermo_sweeps.py TI_DIR WORM_DIR FM_ANNEAL OUTDIR  [bm values, default 3 10 20 50]
"""
import sys, os, glob, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scipy.interpolate import PchipInterpolator
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import dimer_ti
TI_DIR, WORM_DIR, ANNEAL, OUT = sys.argv[1:5]
BMS = [float(x) for x in sys.argv[5:]] or [3.0, 10.0, 20.0, 50.0]
TK, S_DIM, T0 = 114.37, 0.4286, 0.05

def cx(x):
    if isinstance(x, dict): return complex(x['re'], x['im'])
    if isinstance(x, list): return [cx(y) for y in x]
    return x
def val(r, k, f='mean'): return np.real(np.array(cx(r[k][f]), dtype=complex))
def load(pat, kind=None, L=48):
    out = []
    for f in glob.glob(pat):
        for t in json.load(open(f)):
            p, r = t['parameters'], t['results']
            if 'Energy' not in r or p.get('point', 'fm') != 'fm' or p['Lx'] != L: continue
            k = p.get('kind', str(p.get('init_type')))
            if kind and k != kind: continue
            out.append((1 / p['T'], float(val(r, 'Energy'))))
    out.sort(); return np.array(out).T
lb, le = load(TI_DIR + '/*.results.json', 'liquid')
fb, fe = load(TI_DIR + '/*.results.json', 'frozen')
cb, ce = load(WORM_DIR + '/*.results.json', 'vbs')
keep = (cb >= 1 / 0.0651) & (cb <= 1 / T0 + 1e-9); cb, ce = cb[keep], ce[keep]

def tail(b, e, npts=6, deg=2):
    P = np.polyint(np.polyfit(b[:npts], e[:npts], deg)); return np.polyval(P, b[0]) - np.polyval(P, 0)
# anneal liquid (bm = 20) below the worm-liquid range
TA, bmA, EA, nmA, _ = dimer_ti.load(ANNEAL)
m = TA < 1 / lb[-1] - 1e-9
xb = np.r_[lb, 1 / TA[m][::-1]]; xe = np.r_[le, EA[m, -1][::-1]]
eL = PchipInterpolator(xb, xe); IL = eL.antiderivative(); tL = tail(lb, le)
_eF = PchipInterpolator(fb, fe); _IF = _eF.antiderivative(); tF = tail(fb, fe)
_bmx, _emx = fb[-1], fe[-1]          # below the lowest frozen T (0.005 |J|): harmonic, e = e0 + T exactly
def eF(b):
    b = np.asarray(b, float); return np.where(b <= _bmx, _eF(np.minimum(b, _bmx)), _emx + 1 / b - 1 / _bmx)
def IF(b):
    b = np.asarray(b, float); bb = np.maximum(b, _bmx)
    ext = (_emx - 1 / _bmx) * (bb - _bmx) + np.log(bb / _bmx)
    return _IF(np.minimum(b, _bmx)) + ext
dC = PchipInterpolator(cb, ce - eF(cb)); IdC = dC.antiderivative()
def bfL(b): return -S_DIM + tL + IL(b) - IL(xb[0])
def corrC(b):
    b = np.clip(b, cb[0], cb[-1]); return -(IdC(cb[-1]) - IdC(b))
def bfC(b): return tF + IF(b) - IF(fb[0]) + corrC(b)
def eC(b): return eF(b) + np.where((b >= cb[0]) & (b <= cb[-1]), dC(np.clip(b, cb[0], cb[-1])), 0.0)

# ---- monomer branch relative to the anneal liquid (dimer_ti construction, pchip)
R = dimer_ti.analyze(ANNEAL)
M, D, Tref = R['M'], R['D'], R['Tref']
nd = (1 - nmA) / 2
cross_ref = dimer_ti.integ_bm(bmA, nd[-1], bmA[0], bmA[-1], 'pchip')
def rows_at(i, x):
    """int_{-20}^{x} n_d^M and int_{x}^{20} (n_d^L - 1/2) at anneal temperature index i."""
    mrow = nmA[i] > 0.9; drow = nmA[i] < 0.1
    jF = len(bmA) if mrow.all() else int(np.argmin(mrow))
    jD = 0 if drow.all() else len(bmA) - int(np.argmin(drow[::-1]))
    rM = dimer_ti.integ_bm(bmA[:jF], nd[i, :jF], bmA[0], x, 'pchip')
    ndM_x = float(np.interp(x, bmA[:jF], nd[i, :jF]))
    bD, nD = bmA[jD:], nd[i, jD:]
    rL = -dimer_ti.integ_bm(bD, nD - 0.5, bmA[-1], x, 'pchip') if x < 20 else 0.0
    return rM, rL, ndM_x
def interpT(fun, T):
    vals = np.array([fun(i) for i in range(len(TA))])
    return np.interp(T, TA, vals)

Tg = np.geomspace(0.0025, Tref, 600); bg = 1 / Tg
# g_M(T, -20) - g_D(T, 20) on the anneal branches
gMcol = np.array([-M.int_e_dbeta(Tref, t, 'pchip') for t in Tg])
gDcol = np.array([cross_ref - D.int_e_dbeta(Tref, t, 'pchip') for t in Tg])
eM = M.e_of_T(Tg)
res = {}
for x in BMS:
    rM = interpT(lambda i: rows_at(i, x)[0], Tg); rL = interpT(lambda i: rows_at(i, x)[1], Tg)
    ndM = interpT(lambda i: rows_at(i, x)[2], Tg)
    gL = -bfL(bg) + x / 2 + rL
    gC = -bfC(bg) + x / 2
    # g_M = g_L(20) + [g_M(-20) - g_D(20)] + rows   (anneal D branch identified with L at bm = 20)
    gM = (-bfL(bg) + 10.0) + (gMcol - gDcol) + rM
    e = dict(M=eM, L=eL(bg), C=eC(bg))
    g = dict(M=gM, L=gL, C=gC)
    nds = dict(M=ndM, L=0.5 + 0 * Tg, C=0.5 + 0 * Tg)
    s = {k: g[k] + bg * e[k] - x * nds[k] for k in g}
    om = {k: -Tg * g[k] for k in g}
    res[x] = dict(e=e, g=g, s=s, om=om)
    # transitions: stable phase sequence
    valid = dict(M=np.ones_like(Tg, bool), L=np.ones_like(Tg, bool), C=Tg <= 0.065)
    big = np.where(valid['C'], om['C'], np.inf)
    stack = np.vstack([om['M'], om['L'], big]); st = np.argmin(stack, 0)
    names = 'MLC'; seq = []
    for i in range(1, len(Tg)):
        if st[i] != st[i - 1]:
            # refine
            a, b_ = names[st[i - 1]], names[st[i]]
            d = (om[a] - om[b_]); j = i - 1
            Tx = Tg[j] + (Tg[j + 1] - Tg[j]) * d[j] / (d[j] - d[j + 1])
            ds = np.interp(Tx, Tg, s[b_] - s[a]); de_ = np.interp(Tx, Tg, e[b_] - e[a])
            seq.append((a, b_, Tx, ds, de_))
    res[x]['seq'] = seq
    print(f'beta mu = {x:g}: stable ' + ' -> '.join(
        [names[st[0]]] + [f'{b_} at T = {Tx:.4f} |J| = {Tx*TK:.2f} K (ds = {ds:+.3f}, de = {de_:+.4f} |J|, de/T = {de_/Tx:+.3f})'
                          for a, b_, Tx, ds, de_ in seq]))

# ---- figure: columns = beta*mu, rows = (omega - omega_L), e, s
col = dict(M=(0, .620, .451), L=(.835, .369, 0), C=(0, .447, .698))
lab = dict(M='monomer (FM)', L='dimer liquid', C='VBS crystal')
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'cm', 'font.size': 7.5, 'axes.linewidth': .6})
n = len(BMS)
fig, axs = plt.subplots(3, n, figsize=(17.8 / 2.54, 15 / 2.54), sharex=True, sharey='row')
TKg = Tg * TK
for j, x in enumerate(BMS):
    r = res[x]
    for k in 'MLC':
        mk = Tg <= (0.065 if k == 'C' else 1)
        o = r['om'][k] - r['om']['L']
        axs[0, j].plot(TKg[mk], o[mk], color=col[k], lw=1.1, label=lab[k])
        axs[1, j].plot(TKg[mk], r['e'][k][mk], color=col[k], lw=1.1)
        axs[2, j].plot(TKg[mk], r['s'][k][mk], color=col[k], lw=1.1)
    for a, b_, Tx, ds, de_ in r['seq']:
        for i in range(3): axs[i, j].axvline(Tx * TK, color='0.5', lw=.5, ls=':')
        axs[0, j].plot(Tx * TK, np.interp(Tx, Tg, r['om'][a] - r['om']['L']), 'o', ms=3, mfc='white',
                       mec='k', mew=.7, zorder=5)
        axs[0, j].annotate(f'{a}$\\to${b_}\n{Tx*TK:.2f} K', (Tx * TK, 0), xytext=(2, 6 + 14 * (b_ == 'L')),
                           textcoords='offset points', fontsize=5.5)
    axs[0, j].axhline(0, color='0.6', lw=.5)
    axs[0, j].set_title(f'$\\beta\\mu = {x:g}$', fontsize=8)
    axs[2, j].set_xlabel('$T$ (K)')
    sx = axs[0, j].secondary_xaxis('top', functions=(lambda t: t / TK, lambda u: u * TK))
    sx.tick_params(labelsize=6)
    if j == 0: sx.set_xlabel('$T$ ($|J|$)', fontsize=6.5)
axs[0, 0].set_ylim(-0.03, 0.03)
axs[0, 0].set_ylabel(r'$\omega - \omega_{\rm liq}$  ($|J|$/site)')
axs[1, 0].set_ylabel(r'$e$  ($|J|$/site, no $\mu$ term)')
axs[2, 0].set_ylabel(r'$s$  ($k_B$/site, $\ln\Omega_\eta\equiv0$)')
axs[2, 0].set_ylim(-8, 1)
for a in axs.flat: a.set_xlim(0, 12.6); a.tick_params(labelsize=6.5)
axs[0, 0].legend(fontsize=6, frameon=False, loc='lower left')
fig.tight_layout(h_pad=.6, w_pad=.4)
os.makedirs(OUT, exist_ok=True)
for ext in ('pdf', 'png'):
    p = os.path.join(OUT, f'fm_thermo_sweeps.{ext}')
    if os.path.exists(p): raise SystemExit(f'{p} exists; refusing to overwrite')
    fig.savefig(p, dpi=250); print('wrote', p)
np.save(os.path.join(OUT, 'fm_thermo_sweeps.npy'), dict(T=Tg, res=res), allow_pickle=True)
