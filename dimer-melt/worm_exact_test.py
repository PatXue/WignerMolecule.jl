# Exact stationarity test of the worm_dimer! move (src/DimerMC/worm.jl) at n_m = 0:
# compute pi_new = sum_C pi(C) K(C -> .) exactly (absorbing Markov chain over worm
# intermediate states) and compare with pi.  Weights: random bond weights (fixed eta).
import numpy as np, sys
import scipy.sparse as sp, scipy.sparse.linalg as spl
L = int(sys.argv[1]) if len(sys.argv) > 1 else 4
spread = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
rng = np.random.default_rng(seed); N = L * L
D = [(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)]
NB = [[((i % L + a) % L) + L * (((i // L) + b) % L) for a, b in D] for i in range(N)]
bonds = sorted({tuple(sorted((i, j))) for i in range(N) for j in NB[i]})
w = {b: np.exp(spread * rng.standard_normal()) for b in bonds}
W = lambda i, j: w[(i, j) if i < j else (j, i)]
Z = [sum(W(i, j) for j in NB[i]) for i in range(N)]

covs = set()
def rec(p):
    if -1 not in p: covs.add(tuple(p)); return
    i = p.index(-1)
    for j in set(NB[i]):
        if p[j] == -1:
            p[i] = j; p[j] = i; rec(p); p[i] = p[j] = -1
rec([-1] * N)
covs = sorted(covs); cidx = {c: k for k, c in enumerate(covs)}
wt = np.array([np.prod([W(i, c[i]) for i in range(N) if i < c[i]]) for c in covs])
pi = wt / wt.sum()

newpi = np.zeros(len(covs))
for f in range(N):
    # transient states: (partial config with f and head h unpaired, h)
    states, sidx, init = [], {}, {}
    def get(p, h):
        key = (p, h)
        if key not in sidx: sidx[key] = len(states); states.append(key)
        return sidx[key]
    for k, c in enumerate(covs):          # start at s = partner of f (start site uniform 1/N)
        s = c[f]; p = list(c); p[s] = -1; p[f] = -1
        st = get(tuple(p), s); init[st] = init.get(st, 0) + pi[k] / N
    rows, cols, vals, arow, acol, aval = [], [], [], [], [], []
    q = 0
    while q < len(states):
        p, h = states[q]
        for j in NB[h]:
            pr = W(h, j) / Z[h]
            if j == f:                      # loop closes
                pp = list(p); pp[h] = f; pp[f] = h
                arow.append(q); acol.append(cidx[tuple(pp)]); aval.append(pr)
            else:
                k = p[j]; pp = list(p)
                pp[k] = -1; pp[j] = h; pp[h] = j
                st = get(tuple(pp), k)
                rows.append(q); cols.append(st); vals.append(pr)
        q += 1
    n = len(states)
    Q = sp.csr_matrix((vals, (rows, cols)), shape=(n, n))
    R = sp.csr_matrix((aval, (arow, acol)), shape=(n, len(covs)))
    mu0 = np.zeros(n)
    for st, v in init.items(): mu0[st] += v
    # x (I - Q) = mu0  ->  (I - Q)^T x^T = mu0^T
    x = spl.spsolve((sp.identity(n) - Q).T.tocsc(), mu0)
    newpi += R.T @ x
    if f == 0: print(f"L={L}: {len(covs)} coverings, {n} worm states per target site")
err = np.max(np.abs(newpi - pi)) / pi.max()
tv = 0.5 * np.abs(newpi - pi).sum()
print(f"spread={spread} seed={seed}:  sum pi K = {newpi.sum():.12f},  "
      f"max rel |pi K - pi| = {err:.2e},  TV = {tv:.2e}")
