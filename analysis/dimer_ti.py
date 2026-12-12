"""General thermodynamic integration for monomer/dimer coexistence in Patrick's
parallel-tempering (in beta*mu) dimer runs.

g(beta, bm) = ln Xi / N,  dg/d(bm)|_beta = n_d = (1 - n_m)/2,  dg/d(beta)|_bm = -e.
Reference g := 0 at (T_ref = highest T, bm = bm[0]); at T_ref the monomer->dimer change is a
smooth crossover, so integrating n_d across it connects the two branches.

Monomer branch M: down in T along column bm[0], then along bm using that row's monomer block.
Dimer branch D:   across the crossover at T_ref to bm[-1], down in T along column bm[-1],
                  then along bm using that row's dimer block.
Where a branch's column is not in that branch at some T (e.g. no monomers anywhere in the window
at low T), its energy is extrapolated linearly in T from the 3 lowest valid points
(e = e0 + c T: harmonic, c = number of quadratic dofs/2 per site); such points are flagged.

Error bar on bm_c (dg -> d bm_c = dg / |n_d^D - n_d^M|):
  * quadrature: |pchip - trapezoid| for the whole construction
  * T-steps that contain a first-order jump along a branch path (|de| >> smooth trend): e is
    monotone in T, so the true integral over that step lies within +-|de| dbeta/2 of the midpoint
  * extrapolated branch energies: +-(spread between 2- and 3-point fits) integrated over beta.
"""
import json, numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

def cx(x):
    if isinstance(x, dict): return complex(x['re'], x['im'])
    if isinstance(x, list): return [cx(y) for y in x]
    return x

def load(path):
    d = sorted(json.load(open(path)), key=lambda t: t['parameters']['T'])
    bm = np.array(d[0]['parameters']['betamus'])
    assert all(np.allclose(t['parameters']['betamus'], bm) for t in d)
    T = np.array([t['parameters']['T'] for t in d])
    E = np.array([np.real(cx(t['results']['Energy']['mean'])) for t in d])
    nm = np.array([np.real(cx(t['results']['n_monomer']['mean'])) for t in d])
    return T, bm, E, nm, d[0]['parameters']

def integ_bm(bm, nd, a, b, kind, n=4001):
    if len(bm) == 0: return 0.0
    if len(bm) == 1: return nd[0] * (b - a)
    x = np.linspace(a, b, n); xc = np.clip(x, bm[0], bm[-1])
    y = np.interp(xc, bm, nd) if kind == 'trap' else PchipInterpolator(bm, nd)(xc)
    return np.trapezoid(y, x)

class Branch:
    """Energy along one column as a function of T, with valid points + linear extrapolation."""
    def __init__(self, T, e, valid, c_harm, npts=3):
        self.T, self.e, self.valid = T[valid], e[valid], valid
        o = np.argsort(self.T); self.T, self.e = self.T[o], self.e[o]
        k = min(npts, len(self.T))
        # main: equipartition slope c_harm (2 for monomers: spin+eta; 1 for dimer sites: eta only)
        self.fit = np.array([c_harm, np.mean(self.e[:k] - c_harm * self.T[:k])])
        # alternative for the error bar: free linear fit on the same points
        self.fit2 = np.polyfit(self.T[:k], self.e[:k], 1) if k >= 2 else self.fit
        self.cfree = self.fit2[0]
        self.Tmin = self.T[0]
        self.f = PchipInterpolator(self.T, self.e) if len(self.T) >= 2 else None
        # flag T-steps containing a jump: |de| larger than 3x what the local smooth slope predicts
        dT = np.diff(self.T); de = np.diff(self.e)
        slope = np.median(np.abs(de / dT)) if len(dT) else 0
        self.jumps = [(self.T[i], self.T[i+1], de[i]) for i in range(len(dT))
                      if abs(de[i]) > 3 * slope * dT[i] + 1e-3]

    def e_of_T(self, t, which='main'):
        t = np.asarray(t, float)
        p = self.fit if which == 'main' else self.fit2
        out = np.polyval(p, t)
        if self.f is not None:
            m = t >= self.Tmin
            out[m] = self.f(t[m])
        return out

    def int_e_dbeta(self, T1, T2, kind, which='main', n=20001):
        """∫_{1/T1}^{1/T2} e dbeta."""
        if kind == 'trap' and T1 >= self.Tmin and T2 >= self.Tmin:
            Ts = np.unique(np.r_[self.T[(self.T > min(T1, T2)) & (self.T < max(T1, T2))], T1, T2])
            b = 1 / Ts; e = self.e_of_T(Ts); o = np.argsort(b)
            s = np.trapezoid(e[o], b[o]); return s if T2 < T1 else -s
        u = np.linspace(np.log(1 / T1), np.log(1 / T2), n); b = np.exp(u)
        return np.trapezoid(self.e_of_T(1 / b, which) * b, u)

    def step_err(self, T1, T2):
        """Half-width of the monotonicity bracket for jump steps between T2 and T1."""
        err = 0.0
        for ta, tb, de in self.jumps:
            if min(T1, T2) <= ta and tb <= max(T1, T2) + 1e-12:
                err += 0.5 * abs(de) * abs(1 / ta - 1 / tb)
        return err

def analyze(path, thr=0.9, col_thr=0.98):
    T, bm, E, nm, par = load(path)
    nd = (1 - nm) / 2
    iref = len(T) - 1; Tref = T[iref]
    M = Branch(T, E[:, 0], nm[:, 0] > col_thr, 2.0)
    D = Branch(T, E[:, -1], nm[:, -1] < 1 - col_thr, 1.0)
    res = []
    for kind in ('pchip', 'trap'):
        cross_ref = integ_bm(bm, nd[iref], bm[0], bm[-1], kind)
        rows = []
        for i, Ti in enumerate(T[:-1]):
            gM0 = -M.int_e_dbeta(Tref, Ti, kind)
            gD0 = cross_ref - D.int_e_dbeta(Tref, Ti, kind)
            # clean monomer block (contiguous from the left, n_m > thr) and clean dimer block
            # (contiguous from the right, n_m < 1-thr); mixed/half-melted points belong to neither
            mrow = nm[i] > thr; drow = nm[i] < 1 - thr
            jF = len(bm) if mrow.all() else int(np.argmin(mrow))
            jD = 0 if drow.all() else len(bm) - int(np.argmin(drow[::-1]))
            bmM, ndM = bm[:jF], nd[i, :jF]
            bmD, ndD = bm[jD:], nd[i, jD:]
            if len(bmM) == 0: bmM, ndM = bm[:1], np.array([0.0])      # extrapolated monomer branch
            if len(bmD) == 0: bmD, ndD = bm[-1:], np.array([0.5])     # extrapolated dimer branch
            gM = lambda x: gM0 + integ_bm(bmM, ndM, bm[0], x, kind)
            gD = lambda x: gD0 + integ_bm(bmD, ndD, bm[-1], x, kind)
            try: xc = brentq(lambda x: gM(x) - gD(x), -2000, 2000)
            except ValueError: xc = np.nan
            dn = abs(np.interp(xc, bmD, ndD) - np.interp(xc, bmM, ndM)) if np.isfinite(xc) else 0.5
            # systematic errors on g difference
            dg = M.step_err(Tref, Ti) + D.step_err(Tref, Ti)
            extrapM = Ti < M.Tmin - 1e-12; extrapD = Ti < D.Tmin - 1e-12
            if extrapM: dg += abs(M.int_e_dbeta(M.Tmin, Ti, 'pchip') - M.int_e_dbeta(M.Tmin, Ti, 'pchip', 'alt'))
            if extrapD: dg += abs(D.int_e_dbeta(D.Tmin, Ti, 'pchip') - D.int_e_dbeta(D.Tmin, Ti, 'pchip', 'alt'))
            jump = (bm[jF - 1] if jF > 0 else -np.inf, bm[jD] if jD < len(bm) else np.inf)
            rows.append(dict(T=Ti, bmc=xc, dsys=dg / max(dn, 0.25), extrapM=extrapM,
                             extrapD=extrapD, jump=jump, dn=dn))
        res.append(rows)
    out = []
    for a, b in zip(*res):
        a = dict(a); a['dquad'] = abs(a['bmc'] - b['bmc']); a['err'] = a['dquad'] + a['dsys']
        out.append(a)
    return dict(T=T, bm=bm, E=E, nm=nm, par=par, rows=out, M=M, D=D, Tref=Tref)

def report(name, R, TK):
    M, D = R['M'], R['D']
    print(f'===== {name}   T_ref = {R["Tref"]} ({R["Tref"]*TK:.1f} K),  bm in [{R["bm"][0]}, {R["bm"][-1]}]')
    print(f'  monomer column valid for T >= {M.Tmin}, low-T e = {M.fit[1]:.4f} + 2 T (free-fit slope {M.cfree:.2f});'
          f' jumps along path: {[(round(a*TK,1), round(b*TK,1), round(c,3)) for a,b,c in M.jumps]}')
    print(f'  dimer   column valid for T >= {D.Tmin}, low-T e = {D.fit[1]:.4f} + 1 T (free-fit slope {D.cfree:.2f});'
          f' jumps along path: {[(round(a*TK,1), round(b*TK,1), round(c,3)) for a,b,c in D.jumps]}')
    print('   T(K)    bm_c(TI)    +-err   (quad, sys)    MC clean M | clean D    flags')
    for r in R['rows']:
        fl = ('M-extrap ' if r['extrapM'] else '') + ('D-extrap' if r['extrapD'] else '')
        print(f"  {r['T']*TK:6.2f}  {r['bmc']:9.2f}  {r['err']:7.2f}   ({r['dquad']:.2f}, {r['dsys']:.2f})"
              f"   [{r['jump'][0]:7.2f}, {r['jump'][1]:7.2f}]   {fl}")
