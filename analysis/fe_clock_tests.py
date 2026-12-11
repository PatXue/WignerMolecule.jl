#!/usr/bin/env python3
"""
Tests of the "emergent U(1) / Z6 clock" picture for the in-plane FE phase.

Background (see discussion): for uniform in-plane order eta^+ = m e^{i theta},
C3 x (eta -> -eta) allows only h6 cos(6 theta).  JKKN: cos 6theta has scaling
dimension 18*eta, so it is irrelevant for eta > 1/9; vortices are irrelevant
for eta < 1/4.  Predictions:
  * critical phase (1/9 < eta < 1/4): <m^2> ~ L^-eta with an L-independent
    local exponent; Binder ratios for different L *merge* (no single crossing);
    <cos 6 theta_m> -> 0 with L.
  * Z6 ordered phase: local exponent drifts to 0 with L, Binder ratio -> 1,
    <cos 6 theta_m> -> +-1 (sign set by order-by-disorder).
  * paramagnet: local exponent -> 2, Binder ratio -> 2.

What the existing data allow:
  T1  full-diagram (L=48..84, T=0.5,1,1.5): eta_eff = -dln<m^2>/dlnL over the
      whole FE region; drift between (48,60) and (72,84).
  T2  jp9 (J+=0.9, L=24..84, T=0.3..1.7): eta_eff(T) and its L-drift, plus the
      Binder ratio U = <m^4>/<m^2>^2 (jp9 and jp9-crit store <m^4>).
      Caveat: for small eta, U-1 is tiny (1e-3..1e-2 here) in BOTH the
      critical and the Z6-ordered phase, so U alone does not separate them.
  T3  final-configuration snapshots (run*.dump.h5): cos(6 theta_m) of the
      last configuration of every task.  ONE sample per task, so this is only
      a pooled statistic.  full-diagram uses random initial states (unbiased);
      jp9/jp9-crit start from eta=(0,1,0), i.e. cos 6theta = -1, so a value
      near -1 there can be memory of the initial state -- flagged in output.

Usage:
    python3 fe_clock_tests.py [DATA_DIR] [OUT_DIR]
DATA_DIR defaults to ../../WignerMoleculeData/eta-jobs, OUT_DIR to fe-clock.
Needs numpy, matplotlib, h5py.  No scipy.
"""
import json, math, os, sys, glob
import numpy as np
import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA = sys.argv[1] if len(sys.argv) > 1 else "../../WignerMoleculeData/eta-jobs"
OUT = sys.argv[2] if len(sys.argv) > 2 else "fe-clock"
os.makedirs(OUT, exist_ok=True)
ETA_LO, ETA_HI = 1 / 9, 1 / 4
REPORT = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    REPORT.append(s)


# ---------------------------------------------------------------- stats utils
def chi2_sf(x, k):
    """P(chi^2_k > x) via the regularized upper incomplete gamma Q(k/2, x/2)."""
    a, x = k / 2.0, x / 2.0
    if x <= 0:
        return 1.0
    if x < a + 1:  # series for P, return 1-P
        s, term, n = 1.0 / a, 1.0 / a, 0
        while abs(term) > 1e-14 * abs(s) and n < 1000:
            n += 1
            term *= x / (a + n)
            s += term
        return max(0.0, 1.0 - s * math.exp(-x + a * math.log(x) - math.lgamma(a)))
    # continued fraction for Q (Lentz)
    b, c, d = x + 1 - a, 1e300, 1.0 / (x + 1 - a)
    h = d
    for i in range(1, 1000):
        an = -i * (i - a)
        b += 2
        d = an * d + b
        d = 1e-300 if abs(d) < 1e-300 else d
        c = b + an / c
        c = 1e-300 if abs(c) < 1e-300 else c
        d = 1 / d
        h *= d * c
        if abs(d * c - 1) < 1e-14:
            break
    return math.exp(-x + a * math.log(x) - math.lgamma(a)) * h


def wls_line(x, y, s):
    """Weighted fit y = a + b x. Returns a, b, sa, sb, chi2, dof."""
    w = 1 / s**2
    A = np.vstack([np.ones_like(x), x]).T
    C = np.linalg.inv(A.T @ (A * w[:, None]))
    p = C @ (A.T @ (w * y))
    r = (y - A @ p) / s
    return p[0], p[1], math.sqrt(C[0, 0]), math.sqrt(C[1, 1]), float(r @ r), len(x) - 2


def local_slope(L1, L2, S1, S2, e1, e2):
    """eta between two sizes: -(ln S2 - ln S1)/(ln L2 - ln L1)."""
    d = math.log(L2) - math.log(L1)
    return -(math.log(S2) - math.log(S1)) / d, math.hypot(e1 / S1, e2 / S2) / d


# ---------------------------------------------------------------- loading
def load(name, keys):
    """Return list of dicts with parameters + (mean, err) for requested keys.
    Cached as .npz-free json in OUT to avoid re-parsing 100MB files."""
    cache = os.path.join(OUT, f"cache-{name}.json")
    src = os.path.join(DATA, f"{name}.results.json")
    if os.path.exists(cache) and os.path.getmtime(cache) > os.path.getmtime(src):
        return json.load(open(cache))
    raw = json.load(open(src))
    rows = []
    for i, t in enumerate(raw):
        p, r = t["parameters"], t["results"]
        row = dict(task=i + 1, L=int(p["Lx"]), Jz=p.get("Jz"), Jp=p.get("Jp"),
                   T=p.get("T"), init=p.get("init_type", "rand"))
        if row["Jp"] is None:
            row["Jp"] = p["wigparams"]["Jp"]
        if "parallel_tempering" in p:
            row["T"] = None
            row["Ts"] = p["parallel_tempering"]["values"]
        for k in keys:
            if k not in r:
                continue
            m, e = r[k]["mean"], r[k]["error"]
            row[k] = (m, e)
        rows.append(row)
    json.dump(rows, open(cache, "w"))
    return rows


def re_(v):
    return v["re"] if isinstance(v, dict) else v


def scalar(row, k):
    m, e = row[k]
    m = np.array([re_(x) for x in m]) if isinstance(m, list) else re_(m)
    e = np.array([re_(x) for x in e]) if isinstance(e, list) else re_(e)
    return m, e


# ================================================================ T1
def test1():
    say("\n=== T1: full-diagram, eta_eff over the FE region ===")
    rows = load("full-diagram", ["sk_corr_fe", "sk_corr_fm", "sk_corr_stripe"])
    groups = {}
    for r in rows:
        groups.setdefault((r["T"], round(r["Jz"], 6), round(r["Jp"], 6)), {})[r["L"]] = r
    out = []
    for (T, Jz, Jp), g in groups.items():
        Ls = sorted(g)
        if len(Ls) < 4:
            continue
        big = g[Ls[-1]]
        fe, fm, st = (scalar(big, k)[0] for k in ("sk_corr_fe", "sk_corr_fm", "sk_corr_stripe"))
        # FE-dominated: FE weight is the largest and not tiny at the largest L
        if not (fe > 0.2 and fe > fm and fe > st):
            continue
        S = np.array([scalar(g[L], "sk_corr_fe")[0] for L in Ls])
        E = np.array([scalar(g[L], "sk_corr_fe")[1] for L in Ls])
        lnL = np.log(Ls)
        a, b, sa, sb, c2, dof = wls_line(lnL, np.log(S), E / S)
        e_s, s_s = local_slope(Ls[0], Ls[1], S[0], S[1], E[0], E[1])
        e_l, s_l = local_slope(Ls[-2], Ls[-1], S[-2], S[-1], E[-2], E[-1])
        out.append(dict(T=T, Jz=Jz, Jp=Jp, eta=-b, seta=sb, chi2nu=c2 / dof,
                        p=chi2_sf(c2, dof), eta_small=e_s, s_small=s_s,
                        eta_large=e_l, s_large=s_l, S84=S[-1]))
    for T in sorted(set(o["T"] for o in out)):
        oo = [o for o in out if o["T"] == T]
        eta = np.array([o["eta"] for o in oo])
        drift = np.array([o["eta_large"] - o["eta_small"] for o in oo])
        sd = np.array([math.hypot(o["s_large"], o["s_small"]) for o in oo])
        pv = np.array([o["p"] for o in oo])
        say(f"T={T}: {len(oo)} FE points; eta_eff median {np.median(eta):.3f} "
            f"[5-95%: {np.percentile(eta,5):.3f}, {np.percentile(eta,95):.3f}]; "
            f"in (1/9,1/4): {np.mean((eta>ETA_LO)&(eta<ETA_HI)):.0%}, "
            f"<1/9: {np.mean(eta<ETA_LO):.0%}")
        say(f"      power-law fit chi2/nu median {np.median([o['chi2nu'] for o in oo]):.2f}, "
            f"p<1e-3: {np.sum(pv<1e-3)}")
        say(f"      drift eta(72,84)-eta(48,60): median {np.median(drift):+.3f}, "
            f"median |drift|/sigma {np.median(np.abs(drift)/sd):.2f}")
    # J+=0 is an exact-U(1) XXZ reference (h6 = 0 identically).  If cos6theta
    # mattered at these sizes, eta_eff(J+) would sit below eta_eff(0) and drift.
    say("  eta_eff(J+) - eta_eff(J+=0) at the same (T, Jz) [U(1) reference]:")
    ref = {(o["T"], o["Jz"]): o for o in out if o["Jp"] == 0}
    for T in sorted(set(o["T"] for o in out)):
        for Jp in sorted(set(o["Jp"] for o in out if o["T"] == T and o["Jp"] > 0)):
            d = [(o["eta"] - ref[T, o["Jz"]]["eta"], math.hypot(o["seta"], ref[T, o["Jz"]]["seta"]))
                 for o in out if o["T"] == T and o["Jp"] == Jp and (T, o["Jz"]) in ref]
            if d:
                dd = np.array(d)
                say(f"    T={T} J+={Jp:.3f}: n={len(d)}  median d_eta={np.median(dd[:,0]):+.4f}  "
                    f"range [{dd[:,0].min():+.4f}, {dd[:,0].max():+.4f}]  median sigma {np.median(dd[:,1]):.4f}")
    # figure: eta_eff map per T
    Ts = sorted(set(o["T"] for o in out))
    fig, axs = plt.subplots(1, len(Ts), figsize=(4.2 * len(Ts), 3.8), squeeze=False)
    for ax, T in zip(axs[0], Ts):
        oo = [o for o in out if o["T"] == T]
        sc = ax.scatter([o["Jp"] for o in oo], [o["Jz"] for o in oo],
                        c=[o["eta"] for o in oo], cmap="viridis", vmin=0, vmax=0.4,
                        s=22, marker="s")
        bad = [o for o in oo if o["p"] < 1e-3]
        ax.scatter([o["Jp"] for o in bad], [o["Jz"] for o in bad], facecolors="none",
                   edgecolors="r", s=40, lw=0.8, label="fit p<1e-3")
        ax.set(title=f"T={T}", xlabel="$J_+$", ylabel="$J_z$", xlim=(-0.05, 3.1), ylim=(-0.05, 2.05))
        if bad:
            ax.legend(fontsize=7, loc="upper right")
    fig.colorbar(sc, ax=axs[0].tolist(), label=r"$\eta_{\rm eff}$ from $\langle m_{\rm FE}^2\rangle\sim L^{-\eta}$")
    fig.savefig(os.path.join(OUT, "T1_eta_map.png"), dpi=150, bbox_inches="tight")
    # figure: small-L vs large-L local exponent
    fig, ax = plt.subplots(figsize=(4.5, 4))
    for T, c in zip(Ts, ["C0", "C1", "C2"]):
        oo = [o for o in out if o["T"] == T]
        ax.errorbar([o["eta_small"] for o in oo], [o["eta_large"] for o in oo],
                    xerr=[o["s_small"] for o in oo], yerr=[o["s_large"] for o in oo],
                    fmt="o", ms=2.5, lw=0.5, color=c, label=f"T={T}")
    lim = [0, 0.5]
    ax.plot(lim, lim, "k-", lw=0.7)
    for v in (ETA_LO, ETA_HI):
        ax.axhline(v, ls=":", c="gray", lw=0.7); ax.axvline(v, ls=":", c="gray", lw=0.7)
    ax.set(xlim=lim, ylim=lim, xlabel=r"$\eta$ from $L=48,60$", ylabel=r"$\eta$ from $L=72,84$")
    ax.legend(fontsize=8)
    fig.savefig(os.path.join(OUT, "T1_eta_drift.png"), dpi=150, bbox_inches="tight")
    json.dump(out, open(os.path.join(OUT, "T1_eta_full_diagram.json"), "w"), indent=0)
    return out


# ================================================================ T2
def test2():
    say("\n=== T2: J+=0.9 cut (jp9, jp9-crit): eta_eff(T), drift, Binder ratio ===")
    rows = load("jp9", ["sk_corr_fe", "sk_quar_fe", "sk_corr_fm"])
    Jzs = sorted(set(r["Jz"] for r in rows if r["Jz"] < 1))  # FE side
    fig, axs = plt.subplots(2, len(Jzs), figsize=(4.2 * len(Jzs), 7), squeeze=False)
    cmap = plt.get_cmap("viridis")
    for j, Jz in enumerate(Jzs):
        rr = [r for r in rows if r["Jz"] == Jz]
        Ls = sorted(set(r["L"] for r in rr))
        Ts = sorted(set(r["T"] for r in rr))
        tab = {(r["T"], r["L"]): r for r in rr}
        # local exponents between successive L
        ax = axs[0, j]
        for i in range(len(Ls) - 1):
            L1, L2 = Ls[i], Ls[i + 1]
            e, s = [], []
            for T in Ts:
                (S1, E1), (S2, E2) = scalar(tab[T, L1], "sk_corr_fe"), scalar(tab[T, L2], "sk_corr_fe")
                a, b = local_slope(L1, L2, S1, S2, E1, E2)
                e.append(a); s.append(b)
            ax.errorbar(Ts, e, s, fmt="o-", ms=3, lw=1, color=cmap(i / (len(Ls) - 2)),
                        label=f"$L={L1},{L2}$")
        ax.axhspan(ETA_LO, ETA_HI, color="0.85", zorder=0, label="$1/9<\\eta<1/4$")
        ax.set(ylim=(-0.05, 0.6), title=f"$J_+=0.9$, $J_z={Jz}$", xlabel="T",
               ylabel=r"local $\eta=-\Delta\ln\langle m^2\rangle/\Delta\ln L$")
        ax.legend(fontsize=7)
        # Binder ratios
        ax = axs[1, j]
        for i, L in enumerate(Ls):
            U, sU = [], []
            for T in Ts:
                (c, ec), (q, eq) = scalar(tab[T, L], "sk_corr_fe"), scalar(tab[T, L], "sk_quar_fe")
                u = q / c**2
                U.append(u); sU.append(u * math.hypot(eq / q, 2 * ec / c))
            ax.errorbar(Ts, U, sU, fmt="o-", ms=3, lw=1, color=cmap(i / (len(Ls) - 1)), label=f"L={L}")
        ax.set(xlabel="T", ylabel=r"$U=\langle m^4\rangle/\langle m^2\rangle^2$", ylim=(0.98, 2.05))
        ax.legend(fontsize=7)
        # text summary: in which T range is the local exponent in the window and L-stable?
        say(f"Jz={Jz}:")
        for T in Ts:
            S = np.array([scalar(tab[T, L], "sk_corr_fe")[0] for L in Ls])
            E = np.array([scalar(tab[T, L], "sk_corr_fe")[1] for L in Ls])
            a, b, sa, sb, c2, dof = wls_line(np.log(Ls), np.log(S), E / S)
            loc = [local_slope(Ls[i], Ls[i + 1], S[i], S[i + 1], E[i], E[i + 1])[0] for i in range(len(Ls) - 1)]
            U = [scalar(tab[T, L], "sk_quar_fe")[0] / scalar(tab[T, L], "sk_corr_fe")[0] ** 2 for L in Ls]
            say(f"   T={T:.1f}  eta_fit={-b:.3f}+-{sb:.3f} chi2/nu={c2/dof:5.2f}  "
                f"local eta (24->84): " + " ".join(f"{x:.3f}" for x in loc) +
                "   U: " + " ".join(f"{u:.3f}" for u in U))
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "T2_jp9_eta_binder.png"), dpi=150)

    # jp9-crit: Binder ratio on the PT grid.  Observables are stored per
    # temperature (vector over the PT values) -- handled generically below.
    try:
        rows = load("jp9-crit", ["sk_corr_fe", "sk_quar_fe"])
    except FileNotFoundError:
        return
    Jzs = sorted(set(r["Jz"] for r in rows if r["Jz"] < 1))
    fig, axs = plt.subplots(1, len(Jzs), figsize=(4.2 * len(Jzs), 3.6), squeeze=False)
    for ax, Jz in zip(axs[0], Jzs):
        rr = sorted([r for r in rows if r["Jz"] == Jz], key=lambda r: r["L"])
        for i, r in enumerate(rr):
            c, ec = scalar(r, "sk_corr_fe")
            q, eq = scalar(r, "sk_quar_fe")
            c, ec, q, eq = map(np.atleast_1d, (c, ec, q, eq))
            Ts = np.array(r["Ts"]) if len(c) == len(r["Ts"]) else np.arange(len(c))
            U = q / c**2
            ax.errorbar(Ts, U, U * np.hypot(eq / q, 2 * ec / c), fmt="o-", ms=3, lw=1,
                        color=cmap(i / max(1, len(rr) - 1)), label=f"L={r['L']}")
        ax.set(title=f"jp9-crit, $J_z={Jz}$", xlabel="T", ylabel="U (FE)")
        ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "T2_jp9crit_binder.png"), dpi=150)


# ================================================================ T3
def snapshot_theta(path):
    with h5py.File(path, "r") as f:
        s = f["simulation/spins"][()]
    mx, my = s["data"]["1"].mean(), s["data"]["2"].mean()
    return math.atan2(my, mx), math.hypot(mx, my)


def test3(t1):
    say("\n=== T3: final-snapshot clock parameter cos(6 theta_m) ===")
    rows = load("full-diagram", ["sk_corr_fe"])
    fe_keys = {(o["T"], o["Jz"], o["Jp"]) for o in t1}
    recs = []
    for r in rows:
        if (r["T"], round(r["Jz"], 6), round(r["Jp"], 6)) not in fe_keys:
            continue
        fs = sorted(glob.glob(os.path.join(DATA, "full-diagram.data", f"task{r['task']:04d}", "run*.dump.h5")))
        if not fs:
            continue
        th, m = snapshot_theta(fs[-1])
        recs.append(dict(T=r["T"], L=r["L"], Jz=r["Jz"], Jp=r["Jp"], c6=math.cos(6 * th), m=m))
    say(f"{len(recs)} FE snapshots (random initial states).")
    say("Under a flat angle distribution <cos6theta> = 0 with sd 1/sqrt2 per snapshot.")
    for T in sorted(set(x["T"] for x in recs)):
        for L in sorted(set(x["L"] for x in recs)):
            c = np.array([x["c6"] for x in recs if x["T"] == T and x["L"] == L])
            if len(c):
                say(f"  T={T} L={L}: n={len(c):3d}  <cos6th>={c.mean():+.3f} +- {c.std(ddof=1)/math.sqrt(len(c)):.3f}"
                    f"   <|cos6th|>={np.abs(c).mean():.3f} (flat: 0.637)")
    # sign may depend on (Jz,Jp): split the FE region by Jz and pool over Jp and L
    say("  by Jz (pooled over Jp and L), T=0.5:")
    for Jz in sorted(set(x["Jz"] for x in recs)):
        c = np.array([x["c6"] for x in recs if x["T"] == 0.5 and x["Jz"] == Jz])
        if len(c) >= 8:
            say(f"    Jz={Jz:.3f}: n={len(c):3d} <cos6th>={c.mean():+.3f} +- {c.std(ddof=1)/math.sqrt(len(c)):.3f}")
    fig, axs = plt.subplots(1, 3, figsize=(12, 3.4))
    for ax, T in zip(axs, sorted(set(x["T"] for x in recs))):
        for L in sorted(set(x["L"] for x in recs)):
            c = [x["c6"] for x in recs if x["T"] == T and x["L"] == L]
            ax.hist(c, bins=np.linspace(-1, 1, 11), histtype="step", density=True, label=f"L={L}")
        x = np.linspace(-0.999, 0.999, 200)
        ax.plot(x, 1 / (np.pi * np.sqrt(1 - x**2)), "k:", lw=0.8, label="flat $\\theta$")
        ax.set(title=f"T={T}", xlabel=r"$\cos 6\theta_m$ (final snapshot)", ylim=(0, 2.5))
        ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "T3_cos6_snapshots.png"), dpi=150)

    # jp9 snapshots, flagged: fixed initial theta=pi/2 -> cos6theta=-1
    say("  jp9 (FE side, initial state theta=pi/2 i.e. cos6theta=-1 -- memory check):")
    rows = load("jp9", ["sk_corr_fe"])
    for Jz in sorted(set(r["Jz"] for r in rows if r["Jz"] < 1)):
        for L in sorted(set(r["L"] for r in rows)):
            cs = []
            for r in rows:
                if r["Jz"] != Jz or r["L"] != L or r["T"] > 0.7:
                    continue
                fs = sorted(glob.glob(os.path.join(DATA, "jp9.data", f"task{r['task']:04d}", "run*.dump.h5")))
                if fs:
                    cs.append(math.cos(6 * snapshot_theta(fs[-1])[0]))
            if cs:
                say(f"    Jz={Jz} L={L} (T<=0.7, n={len(cs)}): cos6th = " + " ".join(f"{c:+.2f}" for c in cs))


if __name__ == "__main__":
    t1 = test1()
    test2()
    test3(t1)
    open(os.path.join(OUT, "report.txt"), "w").write("\n".join(REPORT) + "\n")
