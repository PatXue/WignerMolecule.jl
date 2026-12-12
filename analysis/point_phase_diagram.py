"""Any dimer-model point: stable phase of M (monomers), L (dimer liquid), C (VBS crystal) on a
(beta*mu, T) grid, plus exact M/(L or C) coexistence points at the anneal temperatures.
Same construction as fm_phase_diagram_v2.py + fm_phase_points.py (liquid beta*mu-integral sign fixed);
generalized: POINT selects the unit and the data, LIQ_L the TI system size (stripe: 24 only).
DEFECTS=0 (default for non-fm) drops the worm-crystal defect correction (stripe: crystal worms never move,
the "correction" is frozen-grid interpolation noise, <5e-4 in Delta).
Usage: python3 point_phase_diagram.py POINT TI_DIR WORM_DIR ANNEAL OUTDIR [LIQ_L]
Writes <POINT>_phase_map.npy and <POINT>_phase_points.npy (refuses to overwrite).
"""
import sys, os, glob, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
import dimer_ti
POINT, TI_DIR, WORM_DIR, ANNEAL, OUT = sys.argv[1:6]
LIQ_L = int(sys.argv[6]) if len(sys.argv) > 6 else 48
TK = {'fm': 114.37, 'stripe': 436.0, 'vbs': 478.0, 'afmfe': 383.0}[POINT]
S_DIM = 0.4286
DEFECTS = os.environ.get('DEFECTS', '1' if POINT == 'fm' else '0') == '1'
T0 = 0.05 if POINT == 'fm' else 0.005
TCRY = {'fm': 0.0651, 'stripe': 0.0451}.get(POINT, 0.0451)     # highest T with worm-crystal data (crystal kept)
fmap, fpts = os.path.join(OUT, POINT + '_phase_map.npy'), os.path.join(OUT, POINT + '_phase_points.npy')
for p in (fmap, fpts):
    if os.path.exists(p): sys.exit('refusing to overwrite ' + p)

def cx(x):
    if isinstance(x, dict): return complex(x['re'], x['im'])
    if isinstance(x, list): return [cx(y) for y in x]
    return x
def val(r, k, f='mean'): return np.real(np.array(cx(r[k][f]), dtype=complex))
def load(pat, kind, L):
    out = {}
    for f in glob.glob(pat):
        for t in json.load(open(f)):
            p, r = t['parameters'], t['results']
            if 'Energy' not in r or p.get('point', 'fm') != POINT or int(p['Lx']) != L: continue
            if p.get('kind', str(p.get('init_type'))) != kind: continue
            out[1 / p['T']] = float(val(r, 'Energy'))
    k = sorted(out); return np.array(k), np.array([out[x] for x in k])
lb, le = load(TI_DIR + '/*.results.json', 'liquid', LIQ_L)
fb, fe = load(TI_DIR + '/*.results.json', 'frozen', LIQ_L)
cb, ce = load(WORM_DIR + '/*.results.json', 'vbs', 48)
keep = (cb >= 1 / TCRY) & (cb <= 1 / T0 + 1e-9); cb, ce = cb[keep], ce[keep]
print(f'{POINT}: liquid {len(lb)} T, frozen {len(fb)} T (L={LIQ_L}); worm crystal {len(cb)} T; defects {DEFECTS}')

def tail(b, e, npts=6, deg=2):
    P = np.polyint(np.polyfit(b[:npts], e[:npts], deg)); return np.polyval(P, b[0]) - np.polyval(P, 0)
TA, bmA, EA, nmA, _ = dimer_ti.load(ANNEAL)
m = TA < 1 / lb[-1] - 1e-9
xb = np.r_[lb, 1 / TA[m][::-1]]; xe = np.r_[le, EA[m, -1][::-1]]
eL = PchipInterpolator(xb, xe); IL = eL.antiderivative(); tL = tail(lb, le)
_eF = PchipInterpolator(fb, fe); _IF = _eF.antiderivative(); tF = tail(fb, fe)
_bmx, _emx = fb[-1], fe[-1]          # below the lowest frozen T: harmonic, e = e0 + T
def eF(b):
    b = np.asarray(b, float); return np.where(b <= _bmx, _eF(np.minimum(b, _bmx)), _emx + 1 / b - 1 / _bmx)
def IF(b):
    b = np.asarray(b, float); bb = np.maximum(b, _bmx)
    return _IF(np.minimum(b, _bmx)) + (_emx - 1 / _bmx) * (bb - _bmx) + np.log(bb / _bmx)
if DEFECTS:
    dC = PchipInterpolator(cb, ce - eF(cb)); IdC = dC.antiderivative()
    def corrC(b):
        b = np.clip(b, cb[0], cb[-1]); return -(IdC(cb[-1]) - IdC(b))
else:
    def corrC(b): return 0.0
def bfL(b): return -S_DIM + tL + IL(b) - IL(xb[0])
def bfC(b): return tF + IF(b) - IF(fb[0]) + corrC(b)

R = dimer_ti.analyze(ANNEAL)
M, D, Tref = R['M'], R['D'], R['Tref']
nd = (1 - nmA) / 2
cross_ref = dimer_ti.integ_bm(bmA, nd[-1], bmA[0], bmA[-1], 'pchip')
def rows_at(i, x):
    mrow = nmA[i] > 0.9; drow = nmA[i] < 0.1
    jF = len(bmA) if mrow.all() else int(np.argmin(mrow))
    jD = 0 if drow.all() else len(bmA) - int(np.argmin(drow[::-1]))
    rM = dimer_ti.integ_bm(bmA[:jF], nd[i, :jF], bmA[0], x, 'pchip')
    rL = -dimer_ti.integ_bm(bmA[jD:], nd[i, jD:] - 0.5, bmA[-1], x, 'pchip') if x < bmA[-1] else 0.0
    return rM, rL
def branch_cols(Tg):
    gM = np.array([-M.int_e_dbeta(Tref, t, 'pchip') for t in Tg])
    gD = np.array([cross_ref - D.int_e_dbeta(Tref, t, 'pchip') for t in Tg])
    return gM, gD
def omegas(x, Tg, rM, rL, gMcol, gDcol):
    bg = 1 / Tg
    gL = -bfL(bg) + x / 2 - rL
    gC = -bfC(bg) + x / 2
    gM = (-bfL(bg) + bmA[-1] / 2) + (gMcol - gDcol) + rM
    return -Tg * gM, -Tg * gL, np.where(Tg <= TCRY, -Tg * gC, np.inf)

# ---- grid map
Tg = np.geomspace(TA.min(), Tref, 600); gMc, gDc = branch_cols(Tg)
XS = np.linspace(bmA[0], float(os.environ.get('XMAX', 60)), int(os.environ.get('NX', 321)))  # stripe: XMAX=320 NX=1361
OM = np.full((3, len(Tg), len(XS)), np.inf)
for j, x in enumerate(XS):
    rr = np.array([rows_at(i, x) for i in range(len(TA))])
    rM = np.interp(Tg, TA, rr[:, 0]); rL = np.interp(Tg, TA, rr[:, 1])
    OM[:, :, j] = omegas(x, Tg, rM, rL, gMc, gDc)
ST = np.argmin(OM, 0)
np.save(fmap, dict(T=Tg, x=XS, stable=ST, omega=OM, TK=TK, point=POINT))
jc = [j for j in range(len(XS)) if (ST[:, j] == 2).any()]
if jc:
    Tm_i = [Tg[np.where(ST[:, j] == 2)[0].max()] * TK for j in jc]
    print('T_m over beta*mu with a crystal: %.2f - %.2f K;  crystal for beta*mu >= %.2f' % (min(Tm_i), max(Tm_i), XS[jc[0]]))
else:
    print('no crystal on the grid')

# ---- exact points at the anneal temperatures
order = np.argsort(TA); Ta = TA[order]; gMa, gDa = branch_cols(Ta)
pts = []
for k, t in enumerate(Ta):
    def h(x):
        rr = np.array([rows_at(i, x) for i in order])
        oM, oL, oC = omegas(x, Ta, rr[:, 0], rr[:, 1], gMa, gDa); return oM[k] - min(oL[k], oC[k])
    xs = np.linspace(bmA[0], 400, 1681); hv = np.array([h(x) for x in xs])
    j = np.where(np.sign(hv[:-1]) != np.sign(hv[1:]))[0]
    if len(j) == 0: print('no crossing at T = %.4f |J| (%.2f K)' % (t, t * TK)); continue
    x = brentq(h, xs[j[0]], xs[j[0] + 1], xtol=1e-6)
    rr = np.array([rows_at(i, x) for i in order]); oM, oL, oC = omegas(x, Ta, rr[:, 0], rr[:, 1], gMa, gDa)
    other = 'C' if oC[k] < oL[k] else 'L'
    pts.append((t * TK, x, 1.0 if other == 'C' else 0.0))
    print('T = %.4f |J| (%6.2f K)  beta*mu_c = %8.3f   M/%s' % (t, t * TK, x, other))
np.save(fpts, np.array(pts))
