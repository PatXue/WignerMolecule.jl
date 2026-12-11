#!/usr/bin/env python3
"""
Finite-size behaviour of the order parameters <m^2>_L (sk_corr_fe, sk_corr_fm,
sk_corr_stripe) and how well different extrapolation forms work.

Forms fitted (weighted least squares, Carlo error bars):
  L2 : a + b/L^2          (ordered or disordered phase with PBC: corrections ~ chi/N)
  L1 : a + b/L            (no generic reason for it with PBC; used as a foil)
  PL : c L^-eta           (critical / quasi-long-range order)
  L24: a + b/L^2 + c/L^4  (curvature check; only with >=4 sizes)

Datasets:
  full-diagram : L = 48, 60, 72, 84; T = 0.5, 1.0, 1.5; full (J+, Jz) grid
  jp9          : L = 24, 36, 48, 60, 72, 84; J+ = 0.9; T = 0.3..1.7

Each point is labelled by the order parameter that is largest at L=84; if all
are < 0.05 it is labelled "disordered" and the largest one is fitted.

Usage: python3 op_extrapolation.py [DATA_DIR] [OUT_DIR]
"""
import json, math, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA = sys.argv[1] if len(sys.argv) > 1 else "../../WignerMoleculeData/eta-jobs"
OUT = sys.argv[2] if len(sys.argv) > 2 else "op-extrap"
os.makedirs(OUT, exist_ok=True)
OPS = {"fe": "sk_corr_fe", "fm": "sk_corr_fm", "stripe": "sk_corr_stripe"}
LAB = {"fe": "FE (in-plane, $\\Gamma$)", "fm": "FM ($\\eta^z$, $\\Gamma$)",
       "stripe": "stripe (M)", "dis": "disordered"}
COL = {"fe": "#1f77b4", "fm": "#d62728", "stripe": "#2ca02c", "dis": "0.4"}
THRESH = 0.05
REPORT = []


def say(*a):
    s = " ".join(str(x) for x in a); print(s); REPORT.append(s)


def chi2_sf(x, k):
    a, x = k / 2.0, x / 2.0
    if k <= 0:
        return float("nan")
    if x <= 0:
        return 1.0
    if x < a + 1:
        s = term = 1.0 / a; n = 0
        while abs(term) > 1e-14 * abs(s) and n < 1000:
            n += 1; term *= x / (a + n); s += term
        return max(0.0, 1 - s * math.exp(-x + a * math.log(x) - math.lgamma(a)))
    b = x + 1 - a; c = 1e300; d = 1 / b; h = d
    for i in range(1, 1000):
        an = -i * (i - a); b += 2
        d = an * d + b; d = d if abs(d) > 1e-300 else 1e-300
        c = b + an / c; c = c if abs(c) > 1e-300 else 1e-300
        d = 1 / d; h *= d * c
        if abs(d * c - 1) < 1e-14:
            break
    return math.exp(-x + a * math.log(x) - math.lgamma(a)) * h


def wls(X, y, s):
    w = 1 / s**2
    C = np.linalg.inv(X.T @ (X * w[:, None]))
    p = C @ (X.T @ (w * y))
    r = (y - X @ p) / s
    dof = len(y) - X.shape[1]
    c2 = float(r @ r)
    return dict(p=p, sp=np.sqrt(np.diag(C)), chi2=c2, dof=dof,
                chi2nu=c2 / dof if dof > 0 else np.nan, pval=chi2_sf(c2, dof), res=r)


def fit_all(L, y, s):
    L = np.asarray(L, float)
    one = np.ones_like(L)
    f = {}
    f["L2"] = wls(np.vstack([one, L**-2]).T, y, s)
    f["L1"] = wls(np.vstack([one, L**-1]).T, y, s)
    ok = y > 0
    if ok.all():
        g = wls(np.vstack([one, np.log(L)]).T, np.log(y), s / y)
        g["eta"] = -g["p"][1]; g["seta"] = g["sp"][1]
        f["PL"] = g
    if len(L) >= 4:
        f["L24"] = wls(np.vstack([one, L**-2, L**-4]).T, y, s)
    return f


def load(name):
    raw = json.load(open(os.path.join(DATA, f"{name}.results.json")))
    groups = {}
    for t in raw:
        p, r = t["parameters"], t["results"]
        if "parallel_tempering" in p:
            continue
        key = (p["T"], round(p["Jz"], 6), round(p.get("Jp", p["wigparams"]["Jp"]), 6))
        d = {}
        for k, o in OPS.items():
            m, e = r[o]["mean"], r[o]["error"]
            d[k] = (m["re"] if isinstance(m, dict) else m, e["re"] if isinstance(e, dict) else e)
        groups.setdefault(key, {})[int(p["Lx"])] = d
    return groups


def analyse(name):
    groups = load(name)
    rows = []
    for (T, Jz, Jp), g in groups.items():
        Ls = sorted(g)
        big = g[Ls[-1]]
        vals = {k: big[k][0] for k in OPS}
        k = max(vals, key=vals.get)
        phase = k if vals[k] > THRESH else "dis"
        y = np.array([g[L][k][0] for L in Ls]); s = np.array([g[L][k][1] for L in Ls])
        rows.append(dict(T=T, Jz=Jz, Jp=Jp, phase=phase, op=k, L=Ls, y=y, s=s, fits=fit_all(Ls, y, s)))
    return rows


def summary(rows, name):
    say(f"\n=== {name}: sizes {rows[0]['L']} ===")
    say("phase      T     n   | chi2/nu median (frac p<1e-3):  a+b/L^2      a+b/L        c L^-eta   "
        "| a(1/L)-a(1/L^2) median [rel]   | L^-2 intercept: sigma_a/a  | eta (PL)")
    for ph in ["fm", "stripe", "fe", "dis"]:
        for T in sorted(set(r["T"] for r in rows)):
            rr = [r for r in rows if r["phase"] == ph and r["T"] == T]
            if not rr:
                continue
            def col(m):
                v = [r["fits"][m] for r in rr if m in r["fits"]]
                return f"{np.median([x['chi2nu'] for x in v]):6.2f} ({np.mean([x['pval']<1e-3 for x in v]):4.0%})"
            a2 = np.array([r["fits"]["L2"]["p"][0] for r in rr])
            a1 = np.array([r["fits"]["L1"]["p"][0] for r in rr])
            sa = np.array([r["fits"]["L2"]["sp"][0] for r in rr])
            eta = [r["fits"]["PL"]["eta"] for r in rr if "PL" in r["fits"]]
            rel = np.median((a1 - a2) / np.maximum(np.abs(a2), 1e-12)) if ph != "dis" else np.nan
            say(f"{ph:9s} {T:4.1f} {len(rr):4d}   |  {col('L2')}   {col('L1')}   {col('PL')}  "
                f"| {np.median(a1-a2):+.4f} [{rel:+.1%}]   "
                f"| {np.median(sa/np.maximum(np.abs(a2),1e-12)):.2%}  | {np.median(eta):.3f}")


# ---------------------------------------------------------------- figures
def set_L_ticks(ax, xmax, cands=(24, 30, 40, 50, 60, 80, 100, 150)):
    """Label a 1/L^2 axis by L at round values (plus L = infinity at x=0)."""
    ticks = [(0.0, r"$\infty$")]
    for L in sorted(cands, reverse=True):
        x = L**-2.0
        if x <= xmax and x - ticks[-1][0] > 0.07 * xmax:
            ticks.append((x, str(L)))
    ax.set_xticks([t[0] for t in ticks], [t[1] for t in ticks])
    ax.set_xlim(0, xmax)


def pick(rows, ph, T, n=3):
    """Representative points: deepest (largest y at L_max), median, and the
    least-ordered one still in the phase (near a boundary)."""
    rr = sorted([r for r in rows if r["phase"] == ph and r["T"] == T], key=lambda r: -r["y"][-1])
    if not rr:
        return []
    idx = sorted(set([0, len(rr) // 2, len(rr) - 1]))
    return [rr[i] for i in idx][:n]


def curve_figure(rows, name, Ts):
    phases = ["fm", "stripe", "fe", "dis"]
    fig, axs = plt.subplots(len(phases), len(Ts), figsize=(4.1 * len(Ts), 3.2 * len(phases)), squeeze=False)
    for i, ph in enumerate(phases):
        for j, T in enumerate(Ts):
            ax = axs[i, j]
            sel = pick(rows, ph, T)
            Lmin = min(rows[0]["L"])
            xx = np.linspace(0, Lmin**-2 * 1.05, 200)
            for r, ls in zip(sel, ["o", "s", "^"]):
                x = np.array(r["L"], float) ** -2
                h = ax.errorbar(x, r["y"], r["s"], fmt=ls, ms=4, capsize=2, lw=1,
                                label=f"$J_z$={r['Jz']:.2f}, $J_+$={r['Jp']:.2f}")
                c = h[0].get_color()
                f = r["fits"]
                a, b = f["L2"]["p"]; ax.plot(xx, a + b * xx, "-", c=c, lw=0.9)
                a, b = f["L1"]["p"]; ax.plot(xx, a + b * np.sqrt(xx), "--", c=c, lw=0.9)
                if "PL" in f:
                    lc, sl = f["PL"]["p"]; Lx = xx[1:] ** -0.5
                    ax.plot(xx[1:], np.exp(lc) * Lx**sl, ":", c=c, lw=1.1)
            set_L_ticks(ax, xx[-1])
            if j == 0:
                ax.set_ylabel(f"{LAB[ph]}\n" + r"$\langle m^2\rangle_L$")
            if i == len(phases) - 1:
                ax.set_xlabel("L  (axis linear in $1/L^2$)")
            ax.set_title(f"{name}, T={T}", fontsize=9)
            if sel:
                ax.legend(fontsize=6.5, loc="best")
            else:
                ax.text(0.5, 0.5, "no points", ha="center", transform=ax.transAxes, color="0.5")
    fig.suptitle("lines: solid $a+b/L^2$, dashed $a+b/L$, dotted $cL^{-\\eta}$ (all extended to $L=\\infty$)", y=1.0)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, f"{name}_curves.png"), dpi=140, bbox_inches="tight")


def residual_figure(rows, name):
    """Normalised residuals of the a+b/L^2 fit, per size, pooled by phase and T.
    A correct form gives residuals scattered around 0 with unit spread and no
    pattern in L; systematic curvature shows up as a smile/frown."""
    phases = ["fm", "stripe", "fe", "dis"]
    Ts = sorted(set(r["T"] for r in rows))
    fig, axs = plt.subplots(1, len(phases), figsize=(4 * len(phases), 3.2), sharey=True)
    for ax, ph in zip(axs, phases):
        for k, T in enumerate(Ts):
            rr = [r for r in rows if r["phase"] == ph and r["T"] == T]
            if not rr:
                continue
            L = np.array(rr[0]["L"])
            R = np.array([r["fits"]["L2"]["res"] for r in rr])
            off = (k - (len(Ts) - 1) / 2) * 0.8
            ax.scatter(np.repeat(L[None, :], len(rr), 0).ravel() + off + np.random.uniform(-0.3, 0.3, R.size),
                       R.ravel(), s=3, alpha=0.25, color=f"C{k}")
            ax.plot(L + off, np.median(R, 0), "o-", color=f"C{k}", ms=5, label=f"T={T} (n={len(rr)})")
        ax.axhline(0, c="k", lw=0.6)
        for v in (-2, 2):
            ax.axhline(v, c="0.6", lw=0.5, ls=":")
        ax.set(title=f"{LAB[ph]}", xlabel="L", ylim=(-8, 8))
        ax.legend(fontsize=7)
    axs[0].set_ylabel(r"$(y-\mathrm{fit})/\sigma$ for $a+b/L^2$")
    fig.suptitle(f"{name}: residuals of the $1/L^2$ fit (dots: points; lines: median)", y=1.02)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, f"{name}_residuals.png"), dpi=140, bbox_inches="tight")


def map_figure(rows, name):
    """Per T: which form fits (p>1e-3), and the L^-2 intercept."""
    Ts = sorted(set(r["T"] for r in rows))
    fig, axs = plt.subplots(2, len(Ts), figsize=(4.3 * len(Ts), 7.4), squeeze=False)
    for j, T in enumerate(Ts):
        rr = [r for r in rows if r["T"] == T]
        ax = axs[0, j]
        for ph in ["fm", "stripe", "fe", "dis"]:
            q = [r for r in rr if r["phase"] == ph]
            good = [r for r in q if r["fits"]["L2"]["pval"] > 1e-3]
            bad = [r for r in q if r["fits"]["L2"]["pval"] <= 1e-3]
            ax.scatter([r["Jp"] for r in good], [r["Jz"] for r in good], s=18, marker="s",
                       color=COL[ph], label=f"{ph}: $1/L^2$ ok" if j == 0 else None)
            ax.scatter([r["Jp"] for r in bad], [r["Jz"] for r in bad], s=30, marker="x",
                       color=COL[ph], label=f"{ph}: $1/L^2$ p<1e-3" if j == 0 else None)
        ax.set(title=f"{name} T={T}: phase & $1/L^2$ fit", xlabel="$J_+$", ylabel="$J_z$")
        if j == 0:
            ax.legend(fontsize=6.5, loc="upper right")
        ax = axs[1, j]
        sc = ax.scatter([r["Jp"] for r in rr], [r["Jz"] for r in rr], s=18, marker="s",
                        c=[r["fits"]["L2"]["p"][0] - r["y"][-1] for r in rr],
                        cmap="RdBu_r", vmin=-0.06, vmax=0.06)
        ax.set(title=f"$a_{{1/L^2}} - \\langle m^2\\rangle_{{L={rr[0]['L'][-1]}}}$ (fitted OP)",
               xlabel="$J_+$", ylabel="$J_z$")
        fig.colorbar(sc, ax=ax)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, f"{name}_maps.png"), dpi=140, bbox_inches="tight")


def jp9_figure(rows):
    """J+=0.9 cut, six sizes: <m^2> vs 1/L^2 at every T, one panel per (Jz, OP)."""
    Jzs = sorted(set(r["Jz"] for r in rows))
    fig, axs = plt.subplots(2, len(Jzs) // 2 + len(Jzs) % 2, figsize=(4.2 * (len(Jzs) + 1) // 2, 7.5),
                            squeeze=False, layout="constrained")
    cmap = plt.get_cmap("plasma")
    Ts = sorted(set(r["T"] for r in rows))
    for ax, Jz in zip(axs.ravel(), Jzs):
        rr = sorted([r for r in rows if r["Jz"] == Jz], key=lambda r: r["T"])
        k = "fe" if Jz < 1 else "fm"  # plot the phase's own OP at every T, to see it vanish
        for r in rr:
            ci = cmap((r["T"] - Ts[0]) / (Ts[-1] - Ts[0]) * 0.9)
            y, s = r["Y"][k], r["S"][k]
            x = np.array(r["L"], float) ** -2
            ax.errorbar(x, y, s, fmt="o", ms=3, color=ci, lw=0.8)
            f = fit_all(r["L"], y, s)
            xx = np.linspace(0, x.max(), 100)
            a, b = f["L2"]["p"]
            ax.plot(xx, a + b * xx, "-", color=ci, lw=0.7 if f["L2"]["pval"] > 1e-3 else 1.6,
                    alpha=1 if f["L2"]["pval"] > 1e-3 else 0.5)
        ax.set(title=f"$J_+=0.9$, $J_z={Jz}$: {k.upper()}", xlabel="L  (axis linear in $1/L^2$)",
               ylabel=r"$\langle m^2\rangle_L$")
        set_L_ticks(ax, 24**-2 * 1.03)
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(Ts[0], Ts[-1] / 0.9))
    fig.colorbar(sm, ax=axs.ravel().tolist(), label="T")
    fig.suptitle("jp9: lines are $a+b/L^2$ fits to all six sizes; thick faded line = fit has $p<10^{-3}$")
    fig.savefig(os.path.join(OUT, "jp9_curves.png"), dpi=140, bbox_inches="tight")


def fe_zoom_figure(fd, jr):
    """FE points, zoomed: data, a+b/L^2 and cL^-eta both drawn to L=inf;
    lower strip shows residuals from the a+b/L^2 fit in the data's units."""
    def fdrow(T, Jz, Jp):
        rr = [r for r in fd if r["T"] == T and r["op"] == "fe" and abs(r["Jp"] - Jp) < 0.01]
        return min(rr, key=lambda r: abs(r["Jz"] - Jz))

    def jrow(T, Jz):
        r = [r for r in jr if abs(r["T"] - T) < 1e-6 and r["Jz"] == Jz][0]
        return dict(T=T, Jz=Jz, Jp=0.9, L=r["L"], y=r["Y"]["fe"], s=r["S"]["fe"])

    cases = [("full-diagram", fdrow(1.0, 0.42, 0.0)), ("full-diagram", fdrow(1.0, 0.42, 0.35)),
             ("full-diagram", fdrow(0.5, 0.42, 0.35)), ("full-diagram", fdrow(0.5, 0.53, 0.8)),
             ("jp9", jrow(0.3, 0.925)), ("jp9", jrow(0.4, 0.75))]
    fig = plt.figure(figsize=(13, 8.2), layout="constrained")
    gs = fig.add_gridspec(4, 3, height_ratios=[3, 1.3, 3, 1.3])
    for n, (src, r) in enumerate(cases):
        i, j = 2 * (n // 3), n % 3
        ax, axr = fig.add_subplot(gs[i, j]), fig.add_subplot(gs[i + 1, j])
        L = np.array(r["L"], float); x = L**-2; y, s = r["y"], r["s"]
        f = fit_all(r["L"], y, s)
        xmax = x.max() * 1.05
        xx = np.linspace(0, xmax, 400); Lx = np.where(xx > 0, xx, 1e-30) ** -0.5
        a, b = f["L2"]["p"]; lin = a + b * xx
        c, sl = f["PL"]["p"]; pl = np.exp(c) * Lx**sl
        ax.errorbar(x, y, s, fmt="o", color="k", ms=4, capsize=2, zorder=3)
        ax.plot(xx, lin, "-", color="C0",
                label=rf"$a+b/L^2$: $a$={a:.3f}, $\chi^2/\nu$={f['L2']['chi2nu']:.1f}")
        ax.plot(xx[1:], pl[1:], ":", color="C3", lw=1.5,
                label=rf"$cL^{{-\eta}}$: $\eta$={f['PL']['eta']:.3f}, $\chi^2/\nu$={f['PL']['chi2nu']:.1f}")
        lo = min(y.min(), a) ; hi = y.max()
        pad = 0.15 * (hi - lo)
        ax.set_ylim(lo - pad, hi + pad)
        ax.set_title(f"{src}: T={r['T']}, $J_z$={r['Jz']:.2f}, $J_+$={r['Jp']:.2f}", fontsize=9)
        ax.legend(fontsize=7, loc="upper left")
        ax.set_ylabel(r"$\langle m^2_{\rm FE}\rangle_L$")
        set_L_ticks(ax, xmax)
        ax.set_xticklabels([])
        axr.errorbar(x, y - (a + b * x), s, fmt="o", color="k", ms=3, capsize=2)
        axr.plot(xx[1:], (pl - lin)[1:], ":", color="C3", lw=1.5)
        axr.axhline(0, color="C0", lw=0.8)
        rmax = max(np.abs(y - (a + b * x)).max() + s.max(), 1e-4) * 1.6
        axr.set_ylim(-rmax, rmax)
        axr.set_ylabel("data − fit", fontsize=8)
        set_L_ticks(axr, xmax)
        axr.set_xlabel("L  (axis linear in $1/L^2$)", fontsize=8)
    fig.suptitle("FE order parameter, zoomed.  Lower strips: residuals from the $a+b/L^2$ fit "
                 "(dotted: power law minus $a+b/L^2$)")
    fig.savefig(os.path.join(OUT, "fe_zoom.png"), dpi=140)


def jp9_rows():
    groups = load("jp9")
    rows = []
    for (T, Jz, Jp), g in groups.items():
        Ls = sorted(g)
        rows.append(dict(T=T, Jz=Jz, Jp=Jp, L=Ls,
                         Y={k: np.array([g[L][k][0] for L in Ls]) for k in OPS},
                         S={k: np.array([g[L][k][1] for L in Ls]) for k in OPS}))
    return rows


def jp9_summary(jrows):
    """Drop-the-small-sizes test: does the 1/L^2 intercept move when the
    smallest sizes are removed?  Fit windows L>=24, L>=36, L>=48."""
    say("\n=== jp9 (six sizes): stability of the 1/L^2 intercept against dropping small L ===")
    say("Jz     T   OP   <m2>_84   a(L>=24)  chi2/nu  p      a(L>=36)  a(L>=48)   eta_PL(L>=24) chi2/nu_PL")
    for r in sorted(jrows, key=lambda r: (r["Jz"], r["T"])):
        k = "fe" if r["Jz"] < 1 else "fm"
        y, s, L = r["Y"][k], r["S"][k], np.array(r["L"])
        if y[-1] < THRESH:
            continue
        out = []
        for Lmin in (24, 36, 48):
            m = L >= Lmin
            out.append(fit_all(L[m], y[m], s[m]))
        f0 = out[0]
        pl = f0.get("PL")
        say(f"{r['Jz']:5.3f} {r['T']:.1f} {k:3s}  {y[-1]:.4f}   {f0['L2']['p'][0]:.4f}  {f0['L2']['chi2nu']:6.2f} "
            f"{f0['L2']['pval']:.0e}  {out[1]['L2']['p'][0]:.4f}   {out[2]['L2']['p'][0]:.4f}     "
            f"{pl['eta']:.3f}+-{pl['seta']:.3f}  {pl['chi2nu']:5.2f}")


if __name__ == "__main__":
    np.random.seed(0)
    fd = analyse("full-diagram")
    summary(fd, "full-diagram")
    curve_figure(fd, "full-diagram", sorted(set(r["T"] for r in fd)))
    residual_figure(fd, "full-diagram")
    map_figure(fd, "full-diagram")
    jr = jp9_rows()
    jp9_summary(jr)
    jp9_figure(jr)
    fe_zoom_figure(fd, jr)
    open(os.path.join(OUT, "report.txt"), "w").write("\n".join(REPORT) + "\n")
