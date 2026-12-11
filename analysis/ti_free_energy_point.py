"""Crystal / liquid free energies at full packing (n_m = 0) by thermodynamic integration from T = inf.

  beta f_liq(beta) = -s_dim - ln Omega_eta + int_0^beta e_liq     (worm liquid, ti_runs.jl kind=liquid)
  beta f_fr (beta) =        - ln Omega_eta + int_0^beta e_fr      (VBS dimers frozen, eta only; kind=frozen)
  crystal = frozen + defect correction from the worm crystal (melt.jl, VBS start):
  beta f_cr(beta) = beta f_fr(beta) - int_beta^beta0 (e_cr - e_fr) dbeta',   beta0 = 1/T0 (T0: e_cr = e_fr)
  Delta(beta) := beta f_cr - beta f_liq  (Omega_eta cancels);  T_m: Delta = 0.
  Shift of the old (liquid-based) monomer/dimer coexistence line below T_m:  delta(beta mu_c) = 2 Delta.

s_dim = 0.4286 per site: triangular-lattice dimer entropy (Fendley, Moessner & Sondhi, PRB 66, 214513 (2002)).
Tail beta in [0, beta_min]: polynomial fit of e(beta) on the highest-T points, integrated analytically;
error = spread between quadratic and linear fits. Quadrature error = |pchip - trapezoid|.
Statistical error: independent points, trapezoid weights.
Below the lowest worm-liquid T the liquid energy comes from Patrick's heat-bath fm-anneal (beta mu = 20,
L = 72) -- the same liquid branch the earlier coexistence TI used; flagged (may be glassy).
Usage: python3 ti_free_energy_point.py POINT TI_DIR WORM_DIR ANNEAL_JSON OUTDIR
Generalization of ti_free_energy.py to any point (fm, stripe, vbs, afmfe); POINT=fm reproduces it.
Sizes are taken from the data (e.g. L=24 only). Env overrides: T0 (|J|, below it e_cr = e_fr),
TCRY_MAX (|J|, highest worm-crystal T used for the defect correction).
"""
import sys, os, json, glob, numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

POINT, TI_DIR, WORM_DIR, ANNEAL, OUT = sys.argv[1:6]
TK = {'fm': 114.37, 'stripe': 436.0, 'vbs': 478.0, 'afmfe': 383.0}[POINT]
S_DIM = 0.4286
T0 = None           # fm: 0.05; otherwise from the data (below it e_cr = e_fr within 2e-5)

def cx(x):
    if isinstance(x, dict): return complex(x['re'], x['im'])
    if isinstance(x, list): return [cx(y) for y in x]
    return x
def val(r, k, f='mean'):
    return np.real(np.array(cx(r[k][f]), dtype=complex))
def vbs(r):
    return sum(val(r, k).max() for k in ['sk_corr_part_K', 'sk_corr_part_K2', 'sk_corr_part_K3'])

def load(pattern, point=POINT):
    out = []
    for f in glob.glob(pattern):
        for t in json.load(open(f)):
            p, r = t['parameters'], t['results']
            if 'Energy' not in r or p.get('point', point) != point: continue
            out.append(dict(kind=p.get('kind', str(p.get('init_type'))), L=int(p['Lx']), T=p['T'],
                            E=float(val(r, 'Energy')), dE=float(val(r, 'Energy', 'error')),
                            C=float(val(r, 'HeatCap')), dC=float(val(r, 'HeatCap', 'error')),
                            nm=float(val(r, 'n_monomer')), vbs=float(vbs(r)), tau=r['Energy'].get('autocorr_time')))
    return out

TI = load(os.path.join(TI_DIR, '*.results.json'))
WO = load(os.path.join(WORM_DIR, '*.results.json'))

def branch(rows):
    rows = sorted(rows, key=lambda r: -r['T'])                    # ascending beta
    b = np.array([1 / r['T'] for r in rows]); e = np.array([r['E'] for r in rows])
    de = np.array([r['dE'] for r in rows]); return b, e, de, rows

def tail(b, e, npts, deg):
    c = np.polyfit(b[:npts], e[:npts], deg)                      # e(beta) ~ sum c_k beta^k
    P = np.polyint(c); return np.polyval(P, b[0]) - np.polyval(P, 0.0)

class Integral:
    """I(beta) = int_0^beta e dbeta' with pchip; errors (stat, quad, tail) at any beta in range."""
    def __init__(self, b, e, de):
        self.b, self.e, self.de = b, e, de
        self.t2, self.t1 = tail(b, e, 6, 2), tail(b, e, 4, 1)
        self.P = PchipInterpolator(b, e).antiderivative()
    def __call__(self, beta, kind='pchip'):
        b, e = self.b, self.e
        if kind == 'pchip':
            return self.t2 + self.P(beta) - self.P(b[0])
        m = b <= beta; bb = np.r_[b[m], beta]; ee = np.r_[e[m], np.interp(beta, b, e)]
        return self.t2 + np.trapezoid(ee, bb)
    def err(self, beta):
        b, de = self.b, self.de
        m = b <= beta; bb = np.r_[b[m], beta]
        w = np.zeros(len(bb)); w[:-1] += np.diff(bb) / 2; w[1:] += np.diff(bb) / 2
        stat = np.sqrt(np.sum((w[:-1] * de[m]) ** 2))
        quad = abs(self(beta) - self(beta, 'trap'))
        return stat, quad, abs(self.t2 - self.t1)

lines = []
def say(s=''): print(s); lines.append(s)
os.makedirs(OUT, exist_ok=True)

# ---------------------------------------------------------------- checks
LS = sorted({r['L'] for r in TI if r['kind'] == 'liquid'}); LREF = LS[-1]
say(f'POINT {POINT}  (1 |J| = {TK} K);  sizes {LS}')
say('CHECKS')
for L in LS:
    liq = [r for r in TI if r['L'] == L and r['kind'] == 'liquid']
    fr = [r for r in TI if r['L'] == L and r['kind'] == 'frozen']
    say(f'  L={L}: liquid {len(liq)} runs, max VBS order {max(r["vbs"] for r in liq):.4f} (crystal 0.125), '
        f'max n_m {max(r["nm"] for r in liq):.1e}; max tau_E {max(r["tau"] or 0 for r in liq):.1f} bins')
    Cs = np.array([r['C'] for r in sorted(fr, key=lambda r: r['T'])])
    say(f'  L={L}: frozen {len(fr)} runs, VBS order {min(r["vbs"] for r in fr):.4f}-{max(r["vbs"] for r in fr):.4f}; '
        f'C range {Cs.min():.3f}-{Cs.max():.3f}, largest jump between neighbours {np.max(np.abs(np.diff(Cs))):.3f} (smooth: no eta transition)')
# frozen L24 vs L48 and liquid L24 vs L48
for k in (('frozen', 'liquid') if 48 in LS and 24 in LS else ()):
    a = {round(r['T'], 6): r for r in TI if r['L'] == 24 and r['kind'] == k}
    b_ = {round(r['T'], 6): r for r in TI if r['L'] == 48 and r['kind'] == k}
    z = [(a[t]['E'] - b_[t]['E']) / np.hypot(a[t]['dE'], b_[t]['dE']) for t in a if t in b_]
    say(f'  {k}: L=24 vs L=48 energy difference, {len(z)} temperatures: rms {np.sqrt(np.mean(np.square(z))):.2f} sigma, max {np.max(np.abs(z)):.1f} sigma')
# crystal vs frozen
frb, fre, frde, _ = branch([r for r in TI if r['L'] == LREF and r['kind'] == 'frozen'])
efr = PchipInterpolator(frb, fre)
cry = sorted([r for r in WO if r['kind'] == 'vbs' and r['L'] == 48], key=lambda r: r['T'])
if not cry: sys.exit('no worm-crystal (VBS start, L=48) data for point ' + POINT)
say(f'  worm crystal (VBS start, L=48) minus frozen-VBS (L={LREF}) energy:')
for r in cry:
    if True:
        d = r['E'] - float(efr(1 / r['T']))
        say(f'     T={r["T"]:.3f} |J| ({r["T"]*TK:5.2f} K): {d:+.2e} +- {r["dE"]:.1e}   VBS order {r["vbs"]:.3f}')
# worm liquid vs heat-bath anneal liquid where both exist
ad = sorted(json.load(open(ANNEAL)), key=lambda t: t['parameters']['T'])
an = [(t['parameters']['T'], float(val(t['results'], 'Energy')[-1]), float(val(t['results'], 'Energy', 'error')[-1]),
       float(val(t['results'], 'n_monomer')[-1])) for t in ad]
# T0 and the crystal range for the defect correction
_dc = [(r['T'], abs(r['E'] - float(efr(1 / r['T'])))) for r in cry]
if 'T0' in os.environ: T0 = float(os.environ['T0'])
elif POINT == 'fm': T0 = 0.05
else:
    T0 = cry[0]['T']
    for T_, d_ in _dc:
        if d_ < 2e-5: T0 = T_
        else: break
if 'TCRY_MAX' in os.environ: TCRY = float(os.environ['TCRY_MAX'])
elif POINT == 'fm': TCRY = 0.0651
else:
    TCRY = cry[0]['T']
    for r in cry:
        if r['vbs'] > 0.1: TCRY = r['T'] + 1e-4
        else: break
say(f'  T0 = {T0:.4f} |J| ({T0*TK:.2f} K): e_cr = e_fr within 2e-5 below it;  crystal used up to {TCRY:.4f} |J| ({TCRY*TK:.2f} K) (VBS order > 0.1)')
lb48, le48, lde48, _ = branch([r for r in TI if r['L'] == LREF and r['kind'] == 'liquid'])
el = PchipInterpolator(lb48, le48)
for T, E, dE, nm in an:
    if 1 / T <= lb48[-1] + 1e-9:
        say(f'  heat-bath anneal liquid (L=72, bm=20) vs worm liquid (L={LREF}) at T={T:.3f} |J| ({T*TK:.2f} K): '
            f'{E - float(el(1/T)):+.1e} (anneal err {dE:.0e}, n_m {nm:.0e})')

# ---------------------------------------------------------------- integration
say(); say('INTEGRATION   (Delta = beta f_cr - beta f_liq;  s_dim = %.4f)' % S_DIM)
res = {}
for L in LS:
    lb, le, lde, _ = branch([r for r in TI if r['L'] == L and r['kind'] == 'liquid'])
    fb, fe, fde, _ = branch([r for r in TI if r['L'] == L and r['kind'] == 'frozen'])
    Il, If = Integral(lb, le, lde), Integral(fb, fe, fde)
    # defect correction from the worm crystal (L=48 data; used for both L, flagged for L=24)
    cb = np.array([1 / r['T'] for r in cry][::-1]); ce = np.array([r['E'] for r in cry][::-1])
    keep = (cb >= 1 / TCRY) & (cb <= 1 / T0 + 1e-9)
    cb, ce = cb[keep], ce[keep]
    dcor = PchipInterpolator(cb, ce - PchipInterpolator(fb, fe)(cb))
    def corr(beta):
        # - int_beta^beta0 (e_cr - e_fr): 0 below T0, grows towards TCRY
        beta = np.clip(beta, cb[0], cb[-1])
        return -(dcor.antiderivative()(cb[-1]) - dcor.antiderivative()(beta))
    def Delta(beta, with_corr=True):
        return S_DIM + If(beta) - Il(beta) + (corr(beta) if with_corr else 0.0)
    bb = np.linspace(lb[0], lb[-1], 4000)
    D = np.array([Delta(x) for x in bb]); D0 = np.array([Delta(x, False) for x in bb])
    say(f'  L={L}: Delta at the lowest liquid T ({1/lb[-1]:.3f} |J|, {TK/lb[-1]:.2f} K) = {Delta(lb[-1]):+.5f}'
        f'  (no defect corr: {Delta(lb[-1], False):+.5f})')
    for nm_, I_ in (('liquid', Il), ('frozen', If)):
        st, q, t = I_.err(lb[-1])
        say(f'     L={L} {nm_}: int_0^beta e at {1/lb[-1]:.3f} |J| = {I_(lb[-1]):+.5f}; stat {st:.1e}, pchip-trapezoid {q:.1e}, tail(quad vs lin) {t:.1e}')
    out = {}
    for lab, DD in (('crystal (with defects)', D), ('frozen VBS only', D0)):
        s = np.where(np.diff(np.sign(DD)))[0]
        if len(s):
            i = s[0]; bm = brentq(lambda x: Delta(x, lab.startswith('crystal')), bb[i], bb[i + 1])
            st_l, q_l, t_l = Il.err(bm); st_f, q_f, t_f = If.err(bm)
            dD = np.sqrt(st_l**2 + st_f**2 + q_l**2 + q_f**2 + (t_l - t_f)**2)
            slope = (Delta(bm + 1e-3, lab.startswith('crystal')) - Delta(bm - 1e-3, lab.startswith('crystal'))) / 2e-3
            dT = dD / abs(slope) / bm**2
            say(f'  L={L}: T_m [{lab}] = {1/bm:.5f} +- {dT:.5f} |J| = {TK/bm:.3f} +- {TK*dT:.3f} K'
                f'   (err in Delta {dD:.1e}: stat {np.hypot(st_l,st_f):.1e}, quad {np.hypot(q_l,q_f):.1e}, tail {abs(t_l-t_f):.1e};'
                f' dDelta/dbeta = {slope:.4f} = latent heat per site)')
            out[lab] = (1 / bm, dT)
        else:
            say(f'  L={L}: [{lab}] no crossing in the liquid range: Delta from {DD[0]:+.4f} to {DD[-1]:+.4f}')
    res[L] = dict(Delta=Delta, Il=Il, If=If, lb=lb, le=le, fb=fb, fe=fe, out=out, corr=corr, cb=cb)

# ---------------------------------------------------------------- below the worm-liquid range
say(); say('EXTENSION below the lowest worm-liquid T (%.3f |J|): liquid energy from heat-bath %s-anneal (L=72, beta mu=20)' % (1/res[LREF]['lb'][-1], POINT))
ad = sorted(json.load(open(ANNEAL)), key=lambda t: t['parameters']['T'])
an_T = np.array([t['parameters']['T'] for t in ad]); an_E = np.array([float(val(t['results'], 'Energy')[-1]) for t in ad])
def make_low(L, shift_e=0.0):
    r = res[L]; b1 = r['lb'][-1]
    m = an_T < 1 / b1 - 1e-9
    xb = np.r_[r['lb'][-3:], 1 / an_T[m][::-1]]; xe = np.r_[r['le'][-3:], an_E[m][::-1] + shift_e]
    P = PchipInterpolator(xb, xe).antiderivative()
    def Dl(beta):
        if beta <= b1: return r['Delta'](beta)
        return S_DIM + r['If'](beta) - (r['Il'](b1) + P(beta) - P(b1)) + r['corr'](beta)
    return Dl
low = {}
for L in LS:
    for lab, sh in (('anneal liquid', 0.0), ('anneal liquid - 5e-4', -5e-4), ('anneal liquid - 1e-3', -1e-3)):
        Dl = make_low(L, sh)
        bb = np.linspace(res[L]['lb'][-1], 1 / 0.0026, 6000); D = np.array([Dl(x) for x in bb])
        s = np.where(np.diff(np.sign(D)))[0]
        if len(s):
            bm = brentq(Dl, bb[s[0]], bb[s[0] + 1])
            lat = (Dl(bm + 1e-3) - Dl(bm - 1e-3)) / 2e-3
            say(f'  L={L} [{lab}]: T_m = {1/bm:.4f} |J| = {TK/bm:.2f} K;  latent heat e_liq - e_cr = {-lat:.4f} |J| per site')
            if sh == 0.0: low[L] = (Dl, 1 / bm)
        else:
            say(f'  L={L} [{lab}]: no crossing down to 0.0026 |J|; Delta(0.0026) = {D[-1]:+.4f}')
            if sh == 0.0: low[L] = (Dl, None)

# ---------------------------------------------------------------- shift of the coexistence line
Dl48, Tm48 = low[LREF]
old = []
if POINT == 'fm':
    say(); say('COEXISTENCE SHIFT (L=48): old line used the liquid; below T_m the crystal wins and delta(beta mu_c) = 2 Delta < 0')
    old = [(0.29, 171.54), (0.57, 80.26), (0.86, 50.16), (1.14, 35.32), (2.29, 13.66), (3.43, 6.82), (6.86, 0.63)]
shift = []
for TKv, bmc in old:
    d = Dl48(TK / TKv) if (Tm48 and TKv / TK < Tm48) else 0.0
    d = min(d, 0.0)
    shift.append((TKv, bmc, 2 * d, bmc + 2 * d))
    say(f'  T = {TKv/TK:.4f} |J| ({TKv:5.2f} K): beta mu_c {bmc:8.2f} -> {bmc + 2*d:8.2f}  (shift {2*d:+.2f})')
res_low = low
for p_ in [os.path.join(OUT, f'ti_free_energy_{POINT}.txt'), os.path.join(OUT, f'ti_{POINT}_results.npy')]:
    if os.path.exists(p_): sys.exit('refusing to overwrite ' + p_)
with open(os.path.join(OUT, f'ti_free_energy_{POINT}.txt'), 'w') as f:
    f.write(__doc__ + '\n' + '\n'.join(lines) + '\n')
np.save(os.path.join(OUT, f'ti_{POINT}_results.npy'), dict(
    Tm={L: res[L]['out'] for L in res}, shift=shift,
    curves={L: dict(T=1 / np.linspace(0.1, res[L]['lb'][-1], 300),
                    Delta=np.array([res[L]['Delta'](b) for b in np.linspace(0.1, res[L]['lb'][-1], 300)]))
            for L in res},
    low={L: dict(T=1 / np.linspace(res[L]['lb'][-1], 1 / 0.0026, 300), Tm=low[L][1],
             Delta=np.array([low[L][0](b) for b in np.linspace(res[L]['lb'][-1], 1 / 0.0026, 300)])) for L in low}),
    allow_pickle=True)
print('wrote', OUT)
