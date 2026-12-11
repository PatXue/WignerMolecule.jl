#!/usr/bin/env python3
"""
Ground state of the fully packed (n_m = 0) DimerMC model on the L x L triangular torus.

Energy (ported verbatim from src/energy.jl + src/DimerMC/energy.jl):
  total_energy = sum over ALL nn bonds (i -> j = i + a, a in oriented_disps) of
      bond_energy = Re[ J_EzEz h_z hj_z + 2 J_EMEP h_m conj(hj_m) + 2 J_EMEM nu h_m hj_m ]   (eta-only, every bond)
                  + sdot * ssfactor(h, hj, nu)                                                 (sdot = -3/4 on dimer bonds, 0 otherwise at full packing)
  h = eta/2, h_m = h_x + i h_y, nu = 1, w, w^2 for a = (1,0), (-1,1), (0,-1); eta is a 3D unit vector.
Because the eta-only terms act on every bond (not only dimer bonds), eta couples
different dimers -> case (B): matching is exact only at fixed eta.

Algorithm: alternating minimisation
  fixed eta     -> exact minimum-weight perfect matching (Edmonds blossom, networkx) with w_b = -3/4 ssfactor_b
  fixed covering-> eta minimisation: E is bilinear(+linear) in the eta's, so sequential
                   eta_i = -B_i/|B_i| sweeps (exact single-site minimisation) to convergence, then L-BFGS polish.
Units: couplings normalised by H0 = norm(8 couplings), exactly as WignerParams(file, e_r, a_M).

Usage: python3 blossom_ground_state.py PARAMFILE OUTDIR [--L 12 16 ...] [--points fm stripe vbs afmfe] [--nrand N]
"""
import sys, os, argparse, time, json
import numpy as np
import networkx as nx
from scipy.optimize import minimize
from scipy import sparse

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'analysis'))

W = np.exp(2j * np.pi / 3)
ODISPS = [(1, 0), (-1, 1), (0, -1)]          # oriented_disps (src/bond.jl)
NUS = [1.0 + 0j, W, W ** 2]                  # getnu
POINTS = {'fm': (5, 9), 'stripe': (5, 6), 'vbs': (10, 7), 'afmfe': (11, 10)}
NAMES = ['J_SS', 'J_EzEz_SS', 'J_EzEz', 'J_EAM_SS', 'J_EMEP_SS', 'J_EMEM_SS', 'J_EMEP', 'J_EMEM']


def load_point(paramfile, er, am, phi=45, dg=20):
    try:
        from params import load_params
    except ImportError:
        sys.path.insert(0, os.path.dirname(paramfile))
        from params import load_params
    raw = load_params(paramfile)[(phi, er, dg, am)]
    H0 = np.sqrt(np.sum(np.abs(raw) ** 2))
    return dict(zip(NAMES, raw / H0)), H0


# ---------------- bond energies (verbatim port) ----------------
def eta_only(p, h, hj, nu):
    hm = h[0] + 1j * h[1]; hjm = hj[0] + 1j * hj[1]; hjp = hj[0] - 1j * hj[1]
    e = p['J_EzEz'] * h[2] * hj[2] + 2 * p['J_EMEP'] * hm * hjp + 2 * p['J_EMEM'] * nu * hm * hjm
    return np.real(e)


def ssfactor(p, h, hj, nu):
    hm = h[0] + 1j * h[1]; hjm = hj[0] + 1j * hj[1]; hjp = hj[0] - 1j * hj[1]
    e = (p['J_EzEz_SS'] * h[2] * hj[2] + 2 * p['J_EMEP_SS'] * hm * hjp + 2 * p['J_EMEM_SS'] * nu * hm * hjm
         + p['J_SS'] + 2 * p['J_EAM_SS'] * (hm / nu + hjp * nu))
    return np.real(e)


def bilinear_coeffs(f):
    """f(h,hj) = h.A.hj + u.h + v.hj + c, extracted exactly by probing (f is bilinear+linear)."""
    z = np.zeros(3); I = np.eye(3)
    c = f(z, z)
    u = np.array([f(I[k], z) - c for k in range(3)])
    v = np.array([f(z, I[k]) - c for k in range(3)])
    A = np.array([[f(I[k], I[l]) - c - u[k] - v[l] for l in range(3)] for k in range(3)])
    return A, u, v, c


class Model:
    def __init__(self, p, L):
        self.p, self.L, self.N = p, L, L * L
        # coefficients in terms of eta (h = eta/2)
        self.eo = [bilinear_coeffs(lambda h, hj, nu=nu: eta_only(p, h / 2, hj / 2, nu)) for nu in NUS]
        self.ss = [bilinear_coeffs(lambda h, hj, nu=nu: ssfactor(p, h / 2, hj / 2, nu)) for nu in NUS]
        idx = np.arange(self.N); x, y = idx % L, idx // L
        self.x, self.y = x, y
        # bonds[o] : arrays (i, j) with j = i + ODISPS[o]
        self.bi = [idx for _ in range(3)]
        self.bj = [((x + d[0]) % L) + L * ((y + d[1]) % L) for d in ODISPS]

    def site(self, X, Y):
        return (X % self.L) + self.L * (Y % self.L)

    def bond_id(self, i, j):
        """return (o, i_tail) for the oriented bond containing sites i,j"""
        for o in range(3):
            if self.bj[o][i] == j: return o, i
            if self.bj[o][j] == i: return o, j
        raise ValueError('not neighbours')

    # ---- covering representation: occ[o][i] = 1 if bond (i, i+a_o) is a dimer
    def occ_from_partner(self, partner):
        occ = np.zeros((3, self.N), bool)
        for i in range(self.N):
            j = partner[i]
            assert partner[j] == i and j != i
            o, t = self.bond_id(i, j)
            occ[o, t] = True
        assert occ.sum() * 2 == self.N
        return occ

    def quad_form(self, occ):
        """E(eta) = eta^T Q eta + b.eta + c  with Q (3N x 3N, not symmetrised), as sparse."""
        rows, cols, vals = [], [], []
        b = np.zeros((self.N, 3)); c = 0.0
        for o in range(3):
            i, j = self.bi[o], self.bj[o]
            for dim, (A, u, v, cc) in enumerate([self.eo[o], self.ss[o]]):
                w = np.ones(self.N) if dim == 0 else -0.75 * occ[o].astype(float)
                for k in range(3):
                    for l in range(3):
                        if A[k, l] != 0:
                            rows.append(3 * i + k); cols.append(3 * j + l); vals.append(w * A[k, l])
                np.add.at(b, i, w[:, None] * u[None, :]); np.add.at(b, j, w[:, None] * v[None, :])
                c += cc * w.sum()
        Q = sparse.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                              shape=(3 * self.N, 3 * self.N)).tocsr()
        Qs = (Q + Q.T).tocsr()      # gradient of eta^T Q eta is (Q+Q^T) eta
        return Q, Qs, b.ravel(), c

    def energy(self, occ, eta):
        """direct (loop-free but independent) evaluation, mirrors total_energy"""
        E = 0.0
        for o in range(3):
            h, hj = eta[self.bi[o]].T / 2, eta[self.bj[o]].T / 2
            E += eta_only(self.p, h, hj, NUS[o]).sum()
            E += (-0.75 * ssfactor(self.p, h, hj, NUS[o]) * occ[o]).sum()
        return E

    # ---- eta minimisation at fixed covering
    def relax_eta(self, occ, eta, sweeps=2000, tol=1e-12, polish=True):
        Q, Qs, b, c = self.quad_form(occ)
        assert self.L % 3 == 0, 'need L multiple of 3 for 3-colouring'
        # no site couples to itself and same-colour sites are never neighbours -> each colour
        # class can be set to its exact single-site minimum eta_i = -B_i/|B_i| simultaneously (monotone)
        col = (self.x - self.y) % 3
        e = eta.copy().ravel()
        Eold = np.inf
        for s in range(sweeps):
            for cc in range(3):
                B = (Qs @ e + b).reshape(self.N, 3)[col == cc]
                nb = np.linalg.norm(B, axis=1)[:, None]
                ee = e.reshape(self.N, 3); ee[col == cc] = -B / np.where(nb > 0, nb, 1)
            E = e @ (Q @ e) + b @ e + c
            if Eold - E < tol: break
            Eold = E
        eta = e.reshape(self.N, 3)
        if polish:
            eta = self._lbfgs(Q, Qs.tocsr(), b, c, eta)
        return eta

    def _lbfgs(self, Q, Qs, b, c, eta):
        th = np.arccos(np.clip(eta[:, 2], -1, 1)); ph = np.arctan2(eta[:, 1], eta[:, 0])
        def fg(z):
            t, f = z[:self.N], z[self.N:]
            st, ct, sf, cf = np.sin(t), np.cos(t), np.sin(f), np.cos(f)
            e = np.stack([st * cf, st * sf, ct], 1).ravel()
            E = e @ (Q @ e) + b @ e + c
            g = (Qs @ e + b).reshape(self.N, 3)
            gt = g[:, 0] * ct * cf + g[:, 1] * ct * sf - g[:, 2] * st
            gf = -g[:, 0] * st * sf + g[:, 1] * st * cf
            return E, np.concatenate([gt, gf])
        r = minimize(fg, np.concatenate([th, ph]), jac=True, method='L-BFGS-B',
                     options=dict(maxiter=5000, ftol=1e-15, gtol=1e-10))
        t, f = r.x[:self.N], r.x[self.N:]
        return np.stack([np.sin(t) * np.cos(f), np.sin(t) * np.sin(f), np.cos(t)], 1)

    # ---- covering minimisation at fixed eta: exact blossom
    def best_covering(self, eta, noise=0.0, rng=None):
        G = nx.Graph()
        wts = []
        for o in range(3):
            A, u, v, c = self.ss[o]
            i, j = self.bi[o], self.bj[o]
            s = np.einsum('nk,kl,nl->n', eta[i], A, eta[j]) + eta[i] @ u + eta[j] @ v + c
            w = -0.75 * s
            if noise > 0: w = w + noise * rng.normal(size=w.shape)
            wts.append(w)
        wmin = min(w.min() for w in wts)
        for o in range(3):
            for i, j, w in zip(self.bi[o], self.bj[o], wts[o]):
                G.add_edge(int(i), int(j), weight=float(w - wmin) + 1.0, o=o)   # positive shift: all perfect matchings shift equally
        M = nx.min_weight_matching(G)
        assert len(M) * 2 == self.N, 'matching not perfect'
        occ = np.zeros((3, self.N), bool)
        for i, j in M:
            occ[G[i][j]['o'], i if self.bj[G[i][j]['o']][i] == j else j] = True
        assert occ.sum() * 2 == self.N
        cov = np.zeros(self.N, int)
        for o in range(3):
            cov[self.bi[o][occ[o]]] += 1; cov[self.bj[o][occ[o]]] += 1
        assert np.all(cov == 1)
        return occ

    def alternate(self, occ, eta, maxit=50):
        E = self.energy(occ, eta)
        hist = [E]
        for it in range(maxit):
            eta = self.relax_eta(occ, eta)
            occ2 = self.best_covering(eta)
            E2 = self.energy(occ2, eta)
            if E2 < self.energy(occ, eta) - 1e-10:
                occ = occ2
            else:
                hist.append(self.energy(occ, eta)); break
            hist.append(E2)
        return occ, eta, self.energy(occ, eta), hist

    def noisy_anneal(self, eta, rng, sig0=0.3, sig1=1e-3, steps=25):
        """randomised descent: relax eta, then blossom on weights + Gaussian noise of decreasing width
        (a zero-temperature-limit annealing in covering space); ends with plain alternation."""
        occ = self.best_covering(eta, sig0, rng)
        for sig in np.geomspace(sig0, sig1, steps):
            eta = self.relax_eta(occ, eta, polish=False)
            occ = self.best_covering(eta, sig, rng)
        return self.alternate(occ, eta)

    def basin_hop(self, occ, eta, rng, nhop=20, sig_eta=0.5, sig_w=0.1):
        E = self.energy(occ, eta); acc = 0
        for h in range(nhop):
            e2 = eta + sig_eta * rng.normal(size=eta.shape); e2 /= np.linalg.norm(e2, axis=1)[:, None]
            o2 = self.best_covering(e2, sig_w, rng)
            o2, e2, E2, _ = self.alternate(o2, e2)
            if E2 < E - 1e-10:
                occ, eta, E = o2, e2, E2; acc += 1
        return occ, eta, E, acc

    # ---- initial states (1-based Julia conventions -> 0-based)
    def init_vbs(self):
        ucs = {(1, 1): (0, 1), (1, 2): (0, -1), (2, 1): (1, -1), (2, 2): (-1, 1)}
        uce = {(1, 1): (-0.81, 0.31, 0), (1, 2): (0.52, -0.61, 0), (2, 1): (0.49, 0.61, 0), (2, 2): (-0.78, -0.34, 0)}
        partner = np.zeros(self.N, int); eta = np.zeros((self.N, 3))
        for X in range(1, self.L + 1):
            for Y in range(1, self.L + 1):
                x, y = X, Y
                while y > 2: x += 1; y -= 2
                x = (x - 1) % 2 + 1
                d = ucs[(x, y)]
                partner[self.site(X - 1, Y - 1)] = self.site(X - 1 + d[0], Y - 1 + d[1])
                e = np.array(uce[(x, y)]); eta[self.site(X - 1, Y - 1)] = e / np.linalg.norm(e)
        return self.occ_from_partner(partner), eta

    def init_zigzag(self):
        ds = [(0, 1), (0, -1), (-1, 1), (1, -1)]; es = [(1, 0, 0), (0, 1, 0), (1, 0, 0), (0, -1, 0)]
        partner = np.zeros(self.N, int); eta = np.zeros((self.N, 3))
        for X in range(1, self.L + 1):
            for Y in range(1, self.L + 1):
                k = (Y - 1) % 4
                partner[self.site(X - 1, Y - 1)] = self.site(X - 1 + ds[k][0], Y - 1 + ds[k][1])
                eta[self.site(X - 1, Y - 1)] = es[k]
        return self.occ_from_partner(partner), eta

    def init_nematic(self):
        partner = np.zeros(self.N, int); eta = np.zeros((self.N, 3))
        for X in range(1, self.L + 1):
            for Y in range(1, self.L + 1):
                partner[self.site(X - 1, Y - 1)] = self.site(X - 1, Y - 1 + (-1) ** Y)
                eta[self.site(X - 1, Y - 1)] = (0, 1, 0) if Y % 2 == 1 else (1, 0, 0)
        return self.occ_from_partner(partner), eta

    def random_eta(self, rng):
        v = rng.normal(size=(self.N, 3)); return v / np.linalg.norm(v, axis=1)[:, None]

    def random_covering(self, rng):
        G = nx.Graph()
        for o in range(3):
            for i, j in zip(self.bi[o], self.bj[o]):
                G.add_edge(int(i), int(j), weight=rng.random(), o=o)
        M = nx.min_weight_matching(G)
        occ = np.zeros((3, self.N), bool)
        for i, j in M:
            o = G[i][j]['o']; occ[o, i if self.bj[o][i] == j else j] = True
        assert occ.sum() * 2 == self.N
        return occ

    # ---- structure comparison
    def bonds_set(self, occ):
        s = set()
        for o in range(3):
            for i in np.nonzero(occ[o])[0]:
                s.add(frozenset((int(i), int(self.bj[o][i]))))
        return s

    def sym_images(self, occ):
        """all images of a covering under the 12 point ops (about the origin) x L^2 translations, as bond-index arrays"""
        L = self.L
        R = np.array([[0, -1], [1, 1]]); Mx = np.array([[0, 1], [1, 0]])
        ops = []; g = np.eye(2, dtype=int)
        for k in range(6):
            ops.append(g.copy()); ops.append(g @ Mx); g = R @ g
        bonds = [(int(i), int(self.bj[o][i])) for o in range(3) for i in np.nonzero(occ[o])[0]]
        P = np.array([[self.x[i], self.y[i], self.x[j] - self.x[i], self.y[j] - self.y[i]] for i, j in bonds])
        # displacement in minimal-image form
        P[:, 2:] = (P[:, 2:] + 1) % L - 1
        out = []
        for g in ops:
            r = P[:, :2] @ g.T; d = P[:, 2:] @ g.T
            for tx in range(L):
                for ty in range(L):
                    a = r + [tx, ty]; b = a + d
                    ia = (a[:, 0] % L) + L * (a[:, 1] % L); ib = (b[:, 0] % L) + L * (b[:, 1] % L)
                    out.append(np.sort(np.minimum(ia, ib) * self.N + np.maximum(ia, ib)))
        return out

    def overlap(self, occ, ref_images):
        mine = np.sort(np.array([min(i, int(self.bj[o][i])) * self.N + max(i, int(self.bj[o][i]))
                                 for o in range(3) for i in np.nonzero(occ[o])[0]]))
        best = 0
        for im in ref_images:
            best = max(best, len(np.intersect1d(mine, im, assume_unique=True)))
        return best / len(mine)

    def dimer_sf_peaks(self, occ, k=4):
        out = []
        for o in range(3):
            n = occ[o].reshape(self.L, self.L).T.astype(float)   # n[x, y]
            S = np.abs(np.fft.fft2(n - n.mean())) ** 2 / self.N
            idx = np.argsort(S.ravel())[::-1][:k]
            out.append([(int(q // self.L), int(q % self.L), round(float(S.ravel()[q]), 3)) for q in idx if S.ravel()[q] > 1e-9])
        return out


def describe(model, occ, refs):
    frac = occ.sum(1) / occ.sum()
    s = 'orientation fractions (a1,a2,a3)=(%.3f,%.3f,%.3f); ' % tuple(frac)
    s += 'max overlap with ' + ', '.join('%s %.3f' % (k, model.overlap(occ, v)) for k, v in refs.items())
    return s


def run(paramfile, outdir, Ls, points, nrand, seed=1, nhop=20, nmax=0, tag=''):
    os.makedirs(outdir, exist_ok=True)
    rng = np.random.default_rng(seed)
    lines = []; results = {}
    def log(s):
        print(s, flush=True); lines.append(s)
    for name in points:
        p, H0 = load_point(paramfile, *POINTS[name])
        if nmax > 0:
            t0 = time.time()
            log(f'=== point {name} WignerParams{POINTS[name]}: exhaustive periodic coverings, cells n <= {nmax} sites')
            res = enumerate_periodic(p, nmax, rng, nstart=8, screen=0.01, log=log)
            shown = []
            for E, n, abc, mm, eta in res:
                if any(abs(E - e) < 1e-7 for e in shown): continue
                shown.append(E)
                fr = np.bincount([o for _, o in mm], minlength=3) / len(mm)
                log(f'    E={E:+.6f}  n={n} cell(a,b,c)={abc}  orient. fractions {tuple(np.round(fr,3))}  '
                    f'(#cells with this E: {sum(abs(r[0]-E)<1e-7 for r in res)})')
                if len(shown) >= 6: break
            log(f'  time {time.time()-t0:.1f}s')
            with open(os.path.join(outdir, f'summary{tag}.txt'), 'a') as f:
                f.write('\n'.join(lines) + '\n'); lines.clear()
        for L in Ls:
            t0 = time.time()
            m = Model(p, L)
            seeds = {'vbs': m.init_vbs(), 'zigzag': m.init_zigzag(), 'nematic': m.init_nematic()}
            refs = {k: m.sym_images(v[0]) for k, v in seeds.items() if k != 'nematic'}
            log(f'=== point {name} WignerParams{POINTS[name]}  H0={H0:.6g}  L={L}  N={m.N}')
            cand = {}
            for k, (occ, eta) in seeds.items():
                E_init = m.energy(occ, eta) / m.N
                eta_r = m.relax_eta(occ, eta)
                E_rel = m.energy(occ, eta_r) / m.N
                cand[k] = E_rel
                log(f'  candidate {k:8s}: E(init etas, as init_*_eta!) = {E_init:+.6f}   E(fixed covering, etas relaxed, T=0) = {E_rel:+.6f}')
            runs = []
            starts = [('seed-' + k, occ, eta) for k, (occ, eta) in seeds.items()]
            for r in range(nrand):
                starts.append(('randeta', None, m.random_eta(rng)))
                starts.append(('randcov+randeta', m.random_covering(rng), m.random_eta(rng)))
                starts.append(('noisyanneal', 'anneal', m.random_eta(rng)))
            for lab, occ, eta in starts:
                if isinstance(occ, str):
                    occ, eta, E, hist = m.noisy_anneal(eta, rng)
                else:
                    if occ is None:
                        occ = m.best_covering(eta)
                    occ, eta, E, hist = m.alternate(occ, eta)
                runs.append((E / m.N, lab, occ, eta, len(hist)))
            # basin hopping from the 3 best non-seeded results (seeded ones are the candidates themselves)
            nonseed = sorted([r for r in runs if not r[1].startswith('seed')], key=lambda r: r[0])[:3]
            for r in nonseed + [r for r in runs if r[1] == 'seed-vbs']:
                o, e, E, acc = m.basin_hop(r[2], r[3], rng, nhop=nhop)
                runs.append((E / m.N, 'hop(' + r[1] + f',acc{acc})', o, e, 0))
            runs.sort(key=lambda r: r[0])
            Eb, lab, occb, etab, nit = runs[0]
            Es = np.array([r[0] for r in runs])
            log(f'  alternating min: {len(runs)} starts; best E0 = {Eb:+.6f} (from {lab}, {nit} it)')
            log(f'    distribution: min {Es.min():+.6f}  median {np.median(Es):+.6f}  max {Es.max():+.6f}; '
                f'within 1e-6 of best: {np.sum(Es < Eb + 1e-6)}/{len(Es)}')
            log('    per start: ' + ', '.join(f'{r[1]}:{r[0]:+.5f}' for r in sorted(runs, key=lambda r: r[0])[:min(len(runs), 60)]))
            best_cand = min(cand, key=cand.get)
            log(f'  best candidate {best_cand} {cand[best_cand]:+.6f};  gap E_cand - E0 = {cand[best_cand]-Eb:+.2e}')
            log('  best covering: ' + describe(m, occb, refs))
            log(f'    dimer S(q) peaks per orientation [(qx,qy) in units 2pi/L, S]: {m.dimer_sf_peaks(occb)}')
            et = etab
            log(f'    eta: <|eta_z|>={np.mean(np.abs(et[:,2])):.4f}; distinct eta vectors (rounded 1e-3): '
                f'{len(np.unique(np.round(et, 3), axis=0))}')
            log(f'  time {time.time()-t0:.1f}s')
            results[(name, L)] = dict(E0=Eb, cand=cand)
            np.savez(os.path.join(outdir, f'best_{name}_L{L}.npz'), occ=occb, eta=etab, E=Eb)
            with open(os.path.join(outdir, f'summary{tag}.txt'), 'a') as f:
                f.write('\n'.join(lines) + '\n'); lines.clear()
    return results


# ======================================================================================
# Systematic check: ALL periodic states with small magnetic unit cells.
# For every superlattice of index n (Hermite normal form v1=(a,0), v2=(b,c), a*c=n) we
# enumerate every perfect matching of the n-site periodic cluster (6-regular multigraph,
# self-loops excluded), mod translations, and minimise the eta's of that cell globally
# (L-BFGS from many random starts + the relaxed tiled-VBS/zigzag etas where commensurate).
# Any state periodic under such a superlattice is covered, so this is exhaustive in
# covering space up to cell size n_max, and a multi-start continuous optimisation in eta.
# ======================================================================================
class Cell:
    def __init__(self, p, a, b, c):
        self.p, self.a, self.b, self.c, self.n = p, a, b, c, a * c
        self.sites = [(x, y) for y in range(c) for x in range(a)]
        self.nbr = np.array([[self.idx(x + d[0], y + d[1]) for d in ODISPS] for (x, y) in self.sites])  # [i, o]
        self.eo = [bilinear_coeffs(lambda h, hj, nu=nu: eta_only(p, h / 2, hj / 2, nu)) for nu in NUS]
        self.ss = [bilinear_coeffs(lambda h, hj, nu=nu: ssfactor(p, h / 2, hj / 2, nu)) for nu in NUS]

    def idx(self, x, y):
        k = y // self.c
        return ((x - self.b * k) % self.a) + self.a * (y % self.c)

    def matchings(self):
        n = self.n; out = []
        inc = [[] for _ in range(n)]          # bonds incident to i: (tail, o)
        for i in range(n):
            for o in range(3):
                j = self.nbr[i, o]
                if j != i:
                    inc[i].append((i, o)); inc[j].append((i, o))
        used = [False] * n; cur = []
        def rec():
            try: i = used.index(False)
            except ValueError:
                out.append(tuple(sorted(cur))); return
            for (t, o) in inc[i]:
                j = self.nbr[t, o]; other = j if t == i else t
                if other == i or used[other]: continue
                used[i] = used[other] = True; cur.append((t, o))
                rec()
                cur.pop(); used[i] = used[other] = False
        rec()
        out = sorted(set(out))
        # reduce mod translations of the cell
        seen = set(); reps = []
        for m in out:
            if m in seen: continue
            reps.append(m)
            for (tx, ty) in self.sites:
                seen.add(tuple(sorted((self.idx(self.sites[t][0] + tx, self.sites[t][1] + ty), o) for t, o in m)))
        return reps

    def quad(self, m):
        n = self.n
        Q = np.zeros((3 * n, 3 * n)); bvec = np.zeros(3 * n); c = 0.0
        occ = np.zeros((n, 3)); 
        for t, o in m: occ[t, o] = 1
        for i in range(n):
            for o in range(3):
                j = self.nbr[i, o]
                for w, (A, u, v, cc) in [(1.0, self.eo[o]), (-0.75 * occ[i, o], self.ss[o])]:
                    if w == 0: continue
                    Q[3*i:3*i+3, 3*j:3*j+3] += w * A
                    bvec[3*i:3*i+3] += w * u; bvec[3*j:3*j+3] += w * v; c += w * cc
        return Q, Q + Q.T, bvec, c

    def min_eta(self, m, rng, nstart=8, extra=()):
        Q, Qs, bv, c = self.quad(m); n = self.n
        def fg(z):
            t, f = z[:n], z[n:]
            st, ct, sf, cf = np.sin(t), np.cos(t), np.sin(f), np.cos(f)
            e = np.stack([st * cf, st * sf, ct], 1).ravel()
            E = e @ Q @ e + bv @ e + c
            g = (Qs @ e + bv).reshape(n, 3)
            return E, np.concatenate([g[:, 0] * ct * cf + g[:, 1] * ct * sf - g[:, 2] * st,
                                      -g[:, 0] * st * sf + g[:, 1] * st * cf])
        best = (np.inf, None)
        starts = [rng.normal(size=(n, 3)) for _ in range(nstart)] + list(extra)
        for e0 in starts:
            e0 = e0 / np.linalg.norm(e0, axis=1)[:, None]
            z0 = np.concatenate([np.arccos(np.clip(e0[:, 2], -1, 1)), np.arctan2(e0[:, 1], e0[:, 0])])
            r = minimize(fg, z0, jac=True, method='L-BFGS-B', options=dict(maxiter=3000, ftol=1e-14, gtol=1e-9))
            if r.fun < best[0]:
                t, f = r.x[:n], r.x[n:]
                best = (r.fun, np.stack([np.sin(t) * np.cos(f), np.sin(t) * np.sin(f), np.cos(t)], 1))
        return best[0] / n, best[1]


def hnf_cells(n):
    for a in range(1, n + 1):
        if n % a: continue
        c = n // a
        for b in range(a):
            yield a, b, c


def enumerate_periodic(p, nmax, rng, nstart=8, screen=None, log=print):
    """returns list of (E, n, (a,b,c), matching). If screen is given, only matchings whose
    quick (2-start) energy is within `screen` of the running best get the full nstart treatment."""
    res = []; best = np.inf
    for n in range(2, nmax + 1, 2):
        cnt = 0
        for (a, b, c) in hnf_cells(n):
            cell = Cell(p, a, b, c)
            for m in cell.matchings():
                cnt += 1
                if screen is not None:
                    E, eta = cell.min_eta(m, rng, nstart=2)
                    if E < best + screen:
                        E2, eta2 = cell.min_eta(m, rng, nstart=nstart)
                        if E2 < E: E, eta = E2, eta2
                else:
                    E, eta = cell.min_eta(m, rng, nstart=nstart)
                best = min(best, E)
                res.append((E, n, (a, b, c), m, eta))
        log(f'    n={n:2d}: {cnt} coverings (mod translations); best so far {best:+.6f}')
    res.sort(key=lambda r: r[0])
    return res


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('paramfile'); ap.add_argument('outdir')
    ap.add_argument('--L', type=int, nargs='+', default=[12])
    ap.add_argument('--points', nargs='+', default=['fm', 'stripe', 'vbs', 'afmfe'])
    ap.add_argument('--nrand', type=int, default=10)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--nhop', type=int, default=20)
    ap.add_argument('--nmax', type=int, default=0, help='exhaustive periodic-cell check up to this many sites')
    ap.add_argument('--tag', default='')
    a = ap.parse_args()
    run(a.paramfile, a.outdir, a.L, a.points, a.nrand, a.seed, a.nhop, a.nmax, a.tag)

