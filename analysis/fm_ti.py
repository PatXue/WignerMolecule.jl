"""Thermodynamic integration for the FM-point (WignerParams(5,9)) monomer/dimer
coexistence line, from Patrick's fm-anneal parallel-tempering data.

g(beta, bm) = ln Xi / N  with  Xi = sum_C exp(bm*N_d - beta*E) (normalized spin/eta measure)
  dg/d(bm)|_beta = n_d          (dimers per site = (1 - n_monomer)/2)
  dg/d(beta)|_bm = -e           (energy per site)
Reference: (T_ref, bm=-20), g := 0 there. Both branches are reached from it:
  FM branch:    down in T at bm_lo (pure-monomer FM), then along bm with n_d from data (~0)
  dimer branch: along bm at T_ref across the smooth crossover to bm_hi, then down in T at bm_hi,
                then along bm with n_d from data (~1/2)
Coexistence: g_FM(beta, bm) = g_D(beta, bm).
"""
import json, sys, numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

def cx(x):
    if isinstance(x, dict): return complex(x['re'], x['im'])
    if isinstance(x, list): return [cx(y) for y in x]
    return x

def load(path):
    d = sorted(json.load(open(path)), key=lambda t: t['parameters']['T'])
    bm = np.array(d[0]['parameters']['betamus'])
    T = np.array([t['parameters']['T'] for t in d])
    E = np.array([np.real(cx(t['results']['Energy']['mean'])) for t in d])
    Eerr = np.array([np.array(t['results']['Energy']['error'], float) for t in d])
    nm = np.array([np.real(cx(t['results']['n_monomer']['mean'])) for t in d])
    return T, bm, E, Eerr, nm

def integ_bm(bm, nd, a, b, n=4001, kind='pchip'):
    """∫_a^b n_d d(bm). Outside the sampled range, n_d is held at the end value."""
    if kind == 'trap':
        x = np.linspace(a, b, n); y = np.interp(x, bm, nd); return np.trapezoid(y, x)
    f = PchipInterpolator(bm, nd, extrapolate=False)
    x = np.linspace(a, b, n); y = f(np.clip(x, bm[0], bm[-1])); return np.trapezoid(y, x)

def integ_beta(T, e, T1, T2, kind='pchip', n=20001):
    """∫_{beta1}^{beta2} e dbeta, with e given on the T grid; beta_i = 1/T_i."""
    b1, b2 = 1/T1, 1/T2
    if kind == 'trap':  # trapezoid directly on the data's beta grid
        m = (T >= min(T1,T2)-1e-12) & (T <= max(T1,T2)+1e-12)
        bb = 1/T[m]; ee = e[m]; o = np.argsort(bb); s = np.trapezoid(ee[o], bb[o])
        return s if b2 > b1 else -s
    f = PchipInterpolator(T, e)
    # integrate in u = ln beta: dbeta = beta du
    u = np.linspace(np.log(b1), np.log(b2), n); bb = np.exp(u)
    return np.trapezoid(f(1/bb) * bb, u)

def coexistence(T, bm, E, nm, iref, lo_idx, hi_idx, kind='pchip'):
    nd = (1 - nm) / 2
    Tref = T[iref]
    # reference crossing at Tref: dimer-branch constant
    gD_ref_hi = integ_bm(bm, nd[iref], bm[0], bm[hi_idx], kind=kind)
    out = []
    for i, Ti in enumerate(T):
        # FM branch at (Ti, bm[lo]):  g = -∫ e dbeta along bm=bm[0]... use bm[lo_idx] column (pure monomer)
        gF0 = -integ_beta(T, E[:, lo_idx], Tref, Ti, kind) + integ_bm(bm, nd[iref], bm[0], bm[lo_idx], kind=kind)
        gD0 = gD_ref_hi - integ_beta(T, E[:, hi_idx], Tref, Ti, kind)
        # branch data at this T: FM side = columns with n_m > 0.5, dimer side n_m < 0.5
        fm_cols = nm[i] > 0.5
        # use only the contiguous monomer block starting at bm[0] and dimer block ending at bm[-1]
        jF = np.argmax(~fm_cols) if (~fm_cols).any() else len(bm)   # first dimer column
        bmF, ndF = bm[:jF], nd[i, :jF]
        bmD, ndD = bm[jF:], nd[i, jF:]
        gF = lambda x: gF0 + integ_bm(bmF, ndF, bm[lo_idx], x, kind=kind)
        gD = lambda x: gD0 + integ_bm(bmD, ndD, bm[hi_idx], x, kind=kind)
        f = lambda x: gF(x) - gD(x)
        try:
            xc = brentq(f, -60, 400)
        except ValueError:
            xc = np.nan
        out.append((Ti, xc, bm[jF-1] if jF > 0 else np.nan, bm[jF] if jF < len(bm) else np.nan))
    return np.array(out)

if __name__ == '__main__':
    path = sys.argv[1]
    T, bm, E, Eerr, nm = load(path)
    print('T grid', T); print('bm grid', bm.round(2))
    lo = 0
    for iref in [len(T)-1, len(T)-2]:
        for hi in [13, 15, 19]:
            for kind in ['pchip', 'trap']:
                r = coexistence(T, bm, E, nm, iref, lo, hi, kind)
                print(f'ref T={T[iref]}  bm_hi={bm[hi]:.2f}  {kind:5s}  bm_c:', np.round(r[:,1], 2))
    r = coexistence(T, bm, E, nm, len(T)-1, lo, 15, 'pchip')
    print('\nT, bm_c(TI), MC jump between:')
    for row in r: print('  %.4f  %8.2f   [%6.2f, %6.2f]' % tuple(row))
    np.save('fm_ti_result.npy', r)
