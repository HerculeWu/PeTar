#!/usr/bin/env python3
"""Figures for the validation reports (2026-12-07), from existing data under .build/val only (no new simulations).
usage: make_figures.py [f01 f02 ...]   (default: all); writes PNGs to ./figures/ next to this script.
Groups: A = ORIGINAL, A' = ORIGINAL with r_out (L3: impact parameter) x (1 + 1e-13) (null), B = ALL.
Two-build tests (L2, step 1) show ORIGINAL vs ALL in the A / B colours."""
import glob, json, math, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
W = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
V = os.path.join(W, ".build", "val")
OUT = os.path.join(HERE, "figures")
os.makedirs(OUT, exist_ok=True)

C = {"A": "0.45", "Ap": "#7fb8e6", "B": "#f28e2b"}
LAB = {"A": "A = ORIGINAL", "Ap": "A' = ORIGINAL, r_out perturbed (null)", "B": "B = ALL"}
LAB3 = dict(LAB, Ap="A' = ORIGINAL, b perturbed (null)")
CV = {"ORIG": C["A"], "ALL": C["B"]}
LV = {"ORIG": "ORIGINAL", "ALL": "ALL"}
G3 = ("A", "Ap", "B")
plt.rcParams.update({"figure.dpi": 150, "savefig.dpi": 150, "font.size": 9, "axes.grid": True, "grid.alpha": 0.3,
                     "legend.fontsize": 7.5, "legend.framealpha": 0.85})


def save(fig, name):
    fig.tight_layout(); fig.savefig(os.path.join(OUT, name)); plt.close(fig); print("wrote", name)


def band(ax, t, Y, g, lab=None, ls="-"):
    Y = np.asarray(Y, float)
    med = np.nanmedian(Y, 0); lo, hi = np.nanpercentile(Y, [16, 84], 0)
    ax.fill_between(t, lo, hi, color=C[g], alpha=0.25 if g != "A" else 0.2, lw=0)
    ax.plot(t, med, color=C[g], ls=ls, lw=1.5, label=lab)


def ecdf(ax, x, g, lab=None, **kw):
    x = np.sort(np.asarray(x, float)); x = x[np.isfinite(x)]
    if len(x): ax.step(x, np.arange(1, len(x) + 1) / len(x), where="post", color=C[g], label=lab, lw=1.3, **kw)


# ---------------------------------------------------------------- L2
def f01():
    D = os.path.join(V, "l2", "kep")
    es = ["0.9", "0.99", "0.999", "0.9999"]
    Q = [(2, "|da/a|", "-"), (3, "|de|", "--"), (4, "|dω|", ":")]
    fig, axs = plt.subplots(1, 4, figsize=(11, 4.5), sharey=True)
    for ax, e in zip(axs, es):
        for v in ("ORIG", "ALL"):
            a = np.loadtxt(os.path.join(D, "A_%s_%s.txt" % (e, v)))
            for k, q, ls in Q:
                ax.loglog(a[:, 0], np.abs(a[:, k]) + 1e-300, color=CV[v], ls=ls, lw=1.0,
                          label="%s %s" % (LV[v], q) if ax is axs[0] else None)
        n = np.logspace(3, 6, 10); ref = np.abs(np.loadtxt(os.path.join(D, "A_%s_ORIG.txt" % e))[:, 2]).max()
        ax.loglog(n, ref * np.sqrt(n / 1e6), color="#2b6cb0", lw=1.0, ls="-.", label="guide ∝ sqrt(n)" if ax is axs[0] else None)
        ax.set_title("e = %s" % e); ax.set_xlabel("number of AR calls n")
        ax.set_ylim(1e-17, 1e-6)
    axs[0].set_ylabel("absolute drift (N-body units; ω in rad)")
    axs[0].legend(loc="upper left", ncol=1)
    fig.suptitle("L2.1 Kepler chains, set A (call length 1e-4 to 2 P, seed 7): ORIGINAL vs ALL", fontsize=10)
    save(fig, "f01_kepler_drift.png")


def nb():
    """l2_nbody_report's loader and orbital-element helpers (the module runs a report on import, so only its
    definitions are executed here)."""
    import types
    src = open(os.path.join(HERE, "l2_nbody_report.py")).read().rsplit("\n{", 1)[0]
    N = types.ModuleType("l2nb"); N.__dict__["sys"] = sys; exec(compile(src.replace("sys.argv[2] if len(sys.argv) > 2 else ", ""), "l2_nbody_report.py", "exec"), N.__dict__)
    return N


def f02():
    N = nb(); D = os.path.join(V, "l2", "nb")
    fig, axs = plt.subplots(1, 3, figsize=(11, 4.5))
    sty = {("kozai_sd", "ORIG"): (C["A"], "-", "ORIGINAL, slow-down"), ("kozai_sd", "ALL"): (C["B"], "-", "ALL, slow-down"),
           ("kozai_nosd", "ORIG"): ("k", ":", "ORIGINAL, no slow-down (reference)"), ("kozai_nosd", "ALL"): ("#b5651d", ":", "ALL, no slow-down")}
    for key, (c, ls, lab) in sty.items():
        T, dE, dL, st, P = N.load(os.path.join(D, "%s.%s.txt" % key))
        T = T[::5]; P = P[::5]; dL = dL[::5]
        e, inc = [], []
        for p in P:
            a1, e1, h1 = N.el(p[0, 0], p[1, 0], p[0, 1:4], p[0, 4:7], p[1, 1:4], p[1, 4:7])
            mi, xi, vi = N.cm(p, [0, 1]); a2, e2, h2 = N.el(mi, p[2, 0], xi, vi, p[2, 1:4], p[2, 4:7])
            e.append(e1); inc.append(math.degrees(math.acos(np.clip(h1 @ h2 / np.linalg.norm(h1) / np.linalg.norm(h2), -1, 1))))
        m = T <= 80
        axs[0].plot(T[m], np.array(e)[m], color=c, ls=ls, lw=1.1, label=lab)
        axs[1].plot(T[m], np.array(inc)[m], color=c, ls=ls, lw=1.1)
        axs[2].semilogy(T[m], np.abs(dL[m]) + 1e-18, color=c, ls=ls, lw=1.0)
    axs[0].set_ylabel("inner eccentricity e_in"); axs[1].set_ylabel("mutual inclination [deg]"); axs[2].set_ylabel("|ΔL/L|")
    for ax in axs: ax.set_xlabel("t (N-body units)")
    axs[0].legend(loc="lower left")
    axs[0].axvline(60, color="k", lw=0.5, alpha=0.4); axs[1].axvline(60, color="k", lw=0.5, alpha=0.4); axs[2].axvline(60, color="k", lw=0.5, alpha=0.4)
    fig.suptitle("L2.2 Kozai triple (inner a = 1e-3, e = 0.9; comparison window t < 60)", fontsize=10)
    save(fig, "f02_kozai.png")


def f03():
    N = nb(); D = os.path.join(V, "l2", "nb")
    fig, axs = plt.subplots(2, 2, figsize=(9, 6), sharex=True)
    for run, ls in (("flyby_sd", "-"), ("flyby_nosd", ":")):
        for v in ("ORIG", "ALL"):
            T, dE, dL, st, P = N.load(os.path.join(D, "%s.%s.txt" % (run, v)))
            T = T[::4]; P = P[::4]
            q = np.array([N.el(p[0, 0], p[1, 0], p[0, 1:4], p[0, 4:7], p[1, 1:4], p[1, 4:7])[:2] +
                          N.el(p[2, 0], p[3, 0], p[2, 1:4], p[2, 4:7], p[3, 1:4], p[3, 4:7])[:2] for p in P])
            lab = "%s, %s" % (LV[v], "slow-down" if run == "flyby_sd" else "no slow-down")
            lw = 2.6 if v == "ORIG" else 1.0
            axs[0, 0].plot(T, q[:, 0], color=CV[v], ls=ls, lw=lw, label=lab)
            axs[1, 0].plot(T, q[:, 1], color=CV[v], ls=ls, lw=lw)
            a2 = q[:, 2]; axs[0, 1].plot(T, np.where(a2 > 0, a2, np.nan), color=CV[v], ls=ls, lw=lw)
            axs[1, 1].semilogy(T, q[:, 3], color=CV[v], ls=ls, lw=lw)
    axs[0, 0].set_ylabel("binary 1: a"); axs[1, 0].set_ylabel("binary 1: e")
    axs[0, 1].set_ylabel("binary 2: a (bound part only)"); axs[1, 1].set_ylabel("binary 2: e (>1 = disrupted)")
    for ax in axs[1]: ax.set_xlabel("t (N-body units)")
    axs[0, 0].legend(loc="best")
    fig.suptitle("L2.3 binary-binary flyby: ORIGINAL (thick grey) vs ALL (thin orange); solid = slow-down on, dotted = off", fontsize=10)
    save(fig, "f03_flyby.png")


def f04():
    N = nb(); D = os.path.join(V, "l2", "nb")
    fig = plt.figure(figsize=(11, 4.5)); gs = fig.add_gridspec(1, 3)
    cols = ["#4e79a7", "#e15759", "#59a14f"]
    for j, v in enumerate(("ORIG", "ALL")):
        ax = fig.add_subplot(gs[0, j])
        T, dE, dL, st, P = N.load(os.path.join(D, "pyth.%s.txt" % v))
        X = np.array([p[:, 1:3] for p in P]); M = P[0][:, 0]
        for k in range(3):
            ax.plot(X[:, k, 0], X[:, k, 1], color=cols[k], lw=0.5, label="m = %g" % M[k])
        ax.set_xlim(-6, 6); ax.set_ylim(-8, 8); ax.set_aspect("equal"); ax.set_title(LV[v] + ", t ≤ 100")
        ax.set_xlabel("x"); ax.set_ylabel("y")
        if j == 0: ax.legend(loc="upper left")
        sep = np.linalg.norm(X[:, 1] - X[:, 2], axis=1)
        if j == 0: ax3 = fig.add_subplot(gs[0, 2])
        ax3.semilogy(T, sep, color=CV[v], lw=2.0 if v == "ORIG" else 0.7, label=LV[v])
    ax3.set_xlabel("t (N-body units)"); ax3.set_ylabel("separation of masses 4 and 5"); ax3.legend()
    ax3.axvline(59.59, color="k", lw=0.6, ls="--"); ax3.text(61, 4, "mass 3 escapes\n(t = 59.59, both)", fontsize=7)
    fig.suptitle("L2.4 Pythagorean three-body problem", fontsize=10)
    save(fig, "f04_pythagorean.png")


# ---------------------------------------------------------------- step 1
def f05():
    P = os.path.join(V, "pilot")
    def inner(r):
        t = open(os.path.join(P, r, "time.txt")).read().split(); return float(t[5])
    fig, axs = plt.subplots(1, 2, figsize=(9, 4.5), gridspec_kw={"width_ratios": [1, 1.3]})
    ax = axs[0]
    for j, v in enumerate(("ORIG", "ALL")):
        y = [inner("s1p%d_%s" % (k, v)) for k in range(4)]
        ax.scatter(np.full(4, j) + np.linspace(-0.08, 0.08, 4), y, color=CV[v], s=40, zorder=3, edgecolor="k", lw=0.5)
        for k, yy in enumerate(y): ax.annotate("k=%d" % k, (j + 0.12, yy), fontsize=7, va="center")
        ax.hlines(np.mean(y), j - 0.25, j + 0.25, color=CV[v], lw=2)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["ORIGINAL", "ALL"]); ax.set_xlim(-0.6, 1.6)
    ax.set_ylabel("process time [s] (4 threads, t = 18)")
    ax.set_title("full IMBH runs, r_out × (1 + k·1e-13)\n(bar = mean)", fontsize=9)
    ax = axs[1]
    rp = os.path.join(V, "s1", "rp"); res = {}
    for f in glob.glob(os.path.join(rp, "*.err")):
        r, st, rb = os.path.basename(f)[:-4].split(".")
        for l in open(f):
            if l.startswith("HB_WALL"): res.setdefault((st, rb), []).append(float(l.split()[5]))
    x = np.arange(2); w = 0.35
    for j, rb in enumerate(("ORIG", "ALL")):
        m = [np.mean(res[(st, rb)]) for st in ("ORIG", "ALL")]
        ax.bar(x + (j - 0.5) * w, m, w, color=CV[rb], edgecolor="k", lw=0.5, label="replayed with " + LV[rb])
        for st_i, st in enumerate(("ORIG", "ALL")):
            ax.scatter(np.full(len(res[(st, rb)]), st_i + (j - 0.5) * w), res[(st, rb)], color="k", s=8, zorder=3)
    for st_i, st in enumerate(("ORIG", "ALL")):
        r = np.mean(res[(st, "ALL")]) / np.mean(res[(st, "ORIG")])
        ax.text(st_i, max(res[(st, "ORIG")]) + 0.05, "ALL / ORIGINAL = %.2f" % r, ha="center", fontsize=8)
    ax.set_xticks(x); ax.set_xticklabels(["states of the ORIGINAL run", "states of the ALL run"])
    ax.set_ylabel("hard time of 72 IMBH-cluster dumps [s] (1 thread)")
    ax.set_title("same states, both builds (3 rounds, dots)", fontsize=9); ax.legend(loc="upper left")
    ax.set_ylim(0, 1.25)
    fig.suptitle("Step 1: why pilot 4c looked slower with ALL", fontsize=10)
    save(fig, "f05_imbh_speed.png")


# ---------------------------------------------------------------- L3
SETS = ["em05", "em2", "im05", "im2"]
SETLAB = {"em05": "equal mass, v_inf = 0.5 v_c", "em2": "equal mass, v_inf = 2 v_c", "im05": "IMBH q = 1e-4, v_inf = 0.5 v_c",
          "im2": "IMBH q = 1e-4, v_inf = 2 v_c"}
CATS = ["flyby", "exchange", "ionisation", "merger", "unresolved"]
_L3 = {}


def l3(s):
    if s in _L3: return _L3[s]
    import l3_report as L
    d = os.path.join(V, "l3", s); R = {g: L.load(d, g) for g in G3}
    idx = sorted(set(R["A"]) & set(R["Ap"]) & set(R["B"]))
    arr = {}
    for g in G3:
        arr[g] = {c: np.array([R[g][i][k] for i in idx]) for k, c in enumerate(L.COLS)}
        for c in L.COLS[2:]: arr[g][c] = arr[g][c].astype(float)
    _L3[s] = arr; return arr


def f06():
    fig, axs = plt.subplots(1, 4, figsize=(11, 4.5))
    for ax, s in zip(axs, SETS):
        A = l3(s); n = len(A["A"]["outcome"]); x = np.arange(len(CATS)); w = 0.27
        for j, g in enumerate(G3):
            f = np.array([np.mean(A[g]["outcome"] == c) for c in CATS]); err = np.sqrt(f * (1 - f) / n)
            ax.bar(x + (j - 1) * w, f, w, yerr=err, color=C[g], edgecolor="k", lw=0.4, capsize=1.5, label=LAB3[g])
        ax.set_yscale("log"); ax.set_ylim(5e-5, 1.5); ax.set_xticks(x); ax.set_xticklabels(CATS, rotation=40, ha="right")
        ax.set_title(SETLAB[s] + "\n(%d per group)" % n, fontsize=8)
    axs[0].set_ylabel("outcome fraction (±1σ binomial)"); axs[0].legend(loc="lower left", fontsize=6.5)
    fig.suptitle("L3 binary-single scattering: outcome fractions (empty bar = 0)", fontsize=10)
    save(fig, "f06_scatter_outcomes.png")


def f07():
    fig, axs = plt.subplots(2, 3, figsize=(11, 6.5))
    for row, s in zip(axs, ("em05", "im05")):
        A = l3(s); em = s.startswith("em")
        spec = (("a", "final a / a0" if em else "final a / a0 − 1", em), ("e", "final eccentricity e", False),
                ("vesc", "escaper speed v_inf (N-body units)" if em else "escaper v_inf / median(A) − 1", em))
        for ax, (c, lab, lg) in zip(row, spec):
            ref = np.median(A["A"][c][np.isin(A["A"]["outcome"], ["flyby", "exchange"])])
            for g in G3:
                ok = np.isin(A[g]["outcome"], ["flyby", "exchange"]); x = A[g][c][ok]
                if not em and c == "a": x = x - 1
                if not em and c == "vesc": x = x / ref - 1
                ecdf(ax, x, g, LAB3[g] if (c == "a" and em) else None, ls="--" if g == "Ap" else "-")
            if lg: ax.set_xscale("log")
            if not em and c != "e":
                lo, hi = np.percentile(x, [0.5, 99.5]); ax.set_xlim(lo, hi); ax.ticklabel_format(axis="x", style="sci", scilimits=(-2, 2))
            ax.set_xlabel(lab); ax.set_ylabel("CDF")
            ax.set_title(SETLAB[s] + " (flyby + exchange)", fontsize=8)
    axs[0, 0].legend(loc="upper left", fontsize=7)
    fig.suptitle("L3 final binary and escaper distributions: the three groups overlap", fontsize=10)
    save(fig, "f07_scatter_cdfs.png")


def f08():
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.5))
    for ax, s in zip(axs, ("em05", "im05")):
        A = l3(s); scale = np.median(np.abs(A["A"]["dE"]))
        D = {g: A[g]["dE"] - A["A"]["dE"] for g in ("Ap", "B")}
        nz = np.concatenate([np.abs(d[d != 0]) for d in D.values()])
        lt = 10 ** np.floor(np.log10(np.percentile(nz, 1))); hi = 10 ** np.ceil(np.log10(nz.max()))
        pos = np.logspace(np.log10(lt), np.log10(hi), 1 + 4 * int(round(np.log10(hi / lt))))
        bins = np.concatenate([-pos[::-1], [0.0], pos])
        for g, d in D.items():
            ax.hist(d[d != 0], bins=bins, histtype="step", color=C[g], lw=1.5,
                    label="%s − A: median %+.2g; %.0f %% exactly 0 (not drawn)" % ("A'" if g == "Ap" else "B", np.median(d), 100 * np.mean(d == 0)))
        ax.set_xscale("symlog", linthresh=lt, linscale=0.3); ax.set_yscale("log")
        dec = np.arange(np.log10(lt) + 2, np.log10(hi) + 1, 2)
        tk = np.concatenate([-10 ** dec[::-1], [0], 10 ** dec]); ax.set_xticks(tk)
        ax.set_xticklabels(["−1e%d" % d for d in dec[::-1]] + ["0"] + ["1e%d" % d for d in dec], rotation=60, fontsize=7)
        ax.axvline(0, color="k", lw=0.5)
        ax.set_xlabel("paired difference of signed dE/E0 to A (same index); |x| < %.0e linear" % lt)
        ax.set_ylabel("number of scatterings")
        ax.set_title("%s; median |dE/E0| of A = %.2g" % (SETLAB[s], scale), fontsize=8)
        ax.legend(loc="upper left", fontsize=7)
    fig.suptitle("L3 signed energy error: paired differences to A (symlog x)", fontsize=10)
    save(fig, "f08_scatter_signed_dE.png")


# ---------------------------------------------------------------- L4
def ens(set_):
    E = os.path.join(V, "ens", set_)
    idx = sorted({int(os.path.basename(p).split("_")[0]) for p in glob.glob(os.path.join(E, "*_A"))})
    S = {g: {} for g in G3}
    for i in idx:
        for g in G3:
            f = os.path.join(E, "%d_%s" % (i, g), "summary.json")
            if os.path.exists(f): S[g][i] = json.load(open(f))
    return S


TEND = {"4d": 2.0, "4b": 20.0}


def f09():
    S = ens("4d")
    fig, axs = plt.subplots(1, 3, figsize=(11, 4.5))
    allc = [s["n_merge"] for g in G3 for s in S[g].values()]
    bins = np.arange(0, max(allc) + 6, 5)
    for g in G3:
        ok = [s for s in S[g].values() if s["t"] >= TEND["4d"] - 1e-9]
        axs[0].hist([s["n_merge"] for s in ok], bins=bins, histtype="step", lw=1.6, color=C[g],
                    label="%s (%d runs, %d mergers)" % (LAB[g], len(ok), sum(s["n_merge"] for s in ok)))
        ecdf(axs[1], np.concatenate([s["merge_a"] for s in ok]) * 2.06265e5, g, ls="--" if g == "Ap" else "-")
        ecdf(axs[2], np.concatenate([s["merge_e"] for s in ok]), g, ls="--" if g == "Ap" else "-")
    axs[0].set_xlabel("mergers per run (t = 2 Myr)"); axs[0].set_ylabel("number of runs"); axs[0].set_ylim(0, 24); axs[0].legend(fontsize=6.5, loc="upper left")
    axs[1].set_xscale("log"); axs[1].set_xlabel("semi-major axis at merger [au]"); axs[1].set_ylabel("CDF")
    axs[2].set_xlabel("eccentricity at merger"); axs[2].set_ylabel("CDF")
    fig.suptitle("4d interrupt model (N = 3000, 30 % binaries), 50 indices per group", fontsize=10)
    save(fig, "f09_4d_mergers.png")


def curves(S, key, n=21):
    out = {}
    for g in G3:
        out[g] = np.array([s[key][:n] for s in S[g].values() if len(s.get(key, [])) >= n], float)
    return out


def f10():
    S = ens("4b"); t = np.arange(21)
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.5))
    for key, ls in (("r10", "-"), ("r50", "-"), ("r90", "-")):
        Y = curves(S, key)
        for g in G3: band(axs[0], t, Y[g], g, LAB[g] if key == "r10" else None)
        axs[0].text(20.3, np.nanmedian(Y["A"][:, -1]), key.replace("r", "r_"), fontsize=8, va="center")
    Y = curves(S, "rc")
    for g in G3: band(axs[1], t, Y[g], g, LAB[g])
    axs[0].set_yscale("log"); axs[0].set_ylabel("Lagrangian radius (N-body units)"); axs[0].set_xlim(0, 22)
    axs[1].set_ylabel("core radius (N-body units)")
    for ax in axs: ax.set_xlabel("t (N-body units)")
    axs[0].legend(loc="lower left", fontsize=7)
    n = {g: len(Y[g]) for g in G3}
    fig.suptitle("4b N = 4000, 40 %% binaries: median and 16-84 %% band over runs that reached t = 20 (A %d, A' %d, B %d)" % (n["A"], n["Ap"], n["B"]), fontsize=9.5)
    save(fig, "f10_4b_lagrange.png")


def bin_t(d):
    """bound pairs and escapers per snapshot (data.0..20) of one 4b run, cached in bin_t.json."""
    import ens_report as R
    js = os.path.join(d, "bin_t.json")
    if os.path.exists(js): return json.load(open(js))
    nb, ne = [], []
    for k in range(21):
        f = os.path.join(d, "data.%d" % k)
        if not os.path.exists(f): break
        tt, m, x, v, ident, pot = R.snap(f, False)
        xc, rc, lag, a_, b_, semi = R.structure(m, x, v)
        en = 0.5 * np.sum(v * v, 1) + pot; r = np.linalg.norm(x - xc, axis=1)
        nb.append(int(len(a_))); ne.append(int(np.sum((en > 0) & (r > 2 * lag[2]))))
    o = {"n_bin": nb, "n_esc": ne}; json.dump(o, open(js, "w")); return o


def f11():
    E = os.path.join(V, "ens", "4b"); S = ens("4b"); t = np.arange(21)
    B = {g: [] for g in G3}
    for g in G3:
        for i, s in S[g].items():
            if s["t"] >= 20 - 1e-9: B[g].append(bin_t(os.path.join(E, "%d_%s" % (i, g))))
    fig, axs = plt.subplots(1, 3, figsize=(11, 4.5))
    for g in G3:
        band(axs[0], t, [b["n_bin"] for b in B[g]], g, LAB[g])
        band(axs[2], t, [b["n_esc"] for b in B[g]], g)
        ok = [s for s in S[g].values() if s["t"] >= 20 - 1e-9]
        ecdf(axs[1], np.concatenate([s["Eb"] for s in ok]), g, ls="--" if g == "Ap" else "-")
    axs[0].set_ylabel("bound nearest-neighbour pairs"); axs[0].legend(loc="upper right", fontsize=7)
    axs[1].set_xscale("log"); axs[1].set_xlabel("binding energy m1 m2 / 2a at t = 20 (N-body units)"); axs[1].set_ylabel("CDF (pooled)")
    axs[2].set_ylabel("escapers (E > 0, r > 2 r_90)")
    for ax in (axs[0], axs[2]): ax.set_xlabel("t (N-body units)")
    fig.suptitle("4b binaries and escapers (median and 16-84 % band; runs that reached t = 20)", fontsize=10)
    save(fig, "f11_4b_binaries.png")


def f12():
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.5))
    for ax, set_ in zip(axs, ("4d", "4b")):
        S = ens(set_); rng = np.random.default_rng(1)
        for j, g in enumerate(G3):
            ii = sorted(S[g]); y = np.array([S[g][i]["abs_err_cum"] for i in ii]); fin = np.array([S[g][i]["t"] >= TEND[set_] - 1e-9 for i in ii])
            ax.boxplot(np.log10(y[fin]), positions=[j], widths=0.5, showfliers=False, medianprops={"color": "k"})
            xs = j + rng.uniform(-0.18, 0.18, len(y))
            ax.scatter(xs[fin], np.log10(y[fin]), color=C[g], s=14, edgecolor="k", lw=0.3, zorder=3)
            ax.scatter(xs[~fin], np.log10(y[~fin]), facecolor="none", edgecolor=C[g], s=22, marker="s", zorder=3,
                       label="stopped by the 10 min limit" if (j == 0 and set_ == "4b") or (g == "Ap" and set_ == "4d") else None)
            if set_ == "4b" and 0 in S[g]:
                k = ii.index(0); ax.annotate("index 0", (xs[k], np.log10(y[k])), xytext=(8, 4), textcoords="offset points", fontsize=7,
                                             arrowprops={"arrowstyle": "-", "lw": 0.5})
        ax.set_xticks(range(3)); ax.set_xticklabels(["A\nORIGINAL", "A'\nnull", "B\nALL"])
        ax.set_ylabel("log10 |Error_cum / E0| at the end"); ax.set_title({"4d": "4d interrupt model (t = 2 Myr)", "4b": "4b N = 4000 (t = 20)"}[set_], fontsize=9)
        ax.legend(loc="lower right", fontsize=7)
    fig.suptitle("cumulative energy error per run (box: runs that reached t_end)", fontsize=10)
    save(fig, "f12_error_cum.png")


ALL = dict(f01=f01, f02=f02, f03=f03, f04=f04, f05=f05, f06=f06, f07=f07, f08=f08, f09=f09, f10=f10, f11=f11, f12=f12)
if __name__ == "__main__":
    for k in (sys.argv[1:] or list(ALL)):
        ALL[k]()
