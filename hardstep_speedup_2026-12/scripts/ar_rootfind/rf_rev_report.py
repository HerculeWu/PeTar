#!/usr/bin/env python3
"""Tables for the third round (reversibility, error model, fallback; 2026-12-04).
Reads .build/rootfind_rev/out (this round) and .build/rootfind_fix/out (round 2: references, long runs).
usage (workspace root): python3 PeTar/test/stig/ar_rootfind/rf_rev_report.py [section ...] > report.txt
sections: check A B C D (default: all)"""
import os, re, sys, collections, statistics
import numpy as np

O3 = ".build/rootfind_rev/out"
O2 = ".build/rootfind_fix/out"
NAME = {"v0": "V0", "v2": "V2", "v2n2": "V2-2", "v2n3": "V2-3", "va14": "V2-a(1e-14)", "va15": "V2-a(1e-15)",
        "v2s": "V2s", "v2s2": "V2s-2", "v2e": "V2e", "v2e2": "V2e-2"}
MAIN = ["v0", "v2", "v2n2", "va15", "v2s", "v2s2", "v2e", "v2e2"]
# per-call columns (51)
KAP, TR, DE, EPOT, TMISS, R, V, SD = 2, 4, 17, 18, 16, 19, 22, 25
NPC, KAPAPPR = 31, 35
NACC, DSREG, G0, DTLAST, DSLAST, DTMAX, WDTMAX, WDTLAST, DHMAX, DHLAST, EXDR, EXDV, MANOM, ROA, ECC = range(36, 51)
TERR = 1.1102230246251565e-16
rng = np.random.default_rng(1)


def load(name, nc=51, d=O3):
    f = os.path.join(d, name + ".bin")
    return np.fromfile(f).reshape(-1, nc) if os.path.exists(f) else None


def q(a, ps=(0.5, 0.99, 1.0)):
    return np.quantile(a, ps) if len(a) else [np.nan] * len(ps)


def fmt(xs, f="%.2g"):
    return " / ".join(f % x for x in xs)


def pe(a, ref, align=True):
    dr = a[:, R:R+3] - ref[:, R:R+3]
    if align:
        dr = dr - ref[:, V:V+3] * (a[:, TMISS] - ref[:, TMISS])[:, None]
    return np.linalg.norm(dr, axis=1) / np.linalg.norm(ref[:, R:R+3], axis=1)


def boot_ratio(x, y, p, n=1000, paired=True):
    if paired:
        i = rng.integers(0, len(x), size=(n, len(x)))
        r = np.quantile(x[i], p, axis=1) / np.quantile(y[i], p, axis=1)
    else:
        i = rng.integers(0, len(x), size=(n, len(x))); j = rng.integers(0, len(y), size=(n, len(y)))
        r = np.quantile(x[i], p, axis=1) / np.quantile(y[j], p, axis=1)
    return np.quantile(r, [0.025, 0.975])


def boot_med(x, n=2000):
    i = rng.integers(0, len(x), size=(n, len(x)))
    return np.quantile(np.median(x[i], axis=1), [0.025, 0.975])


# ---------------------------------------------------------------- checks
def section_check():
    print("\n## Checks against round 2\n")
    phys = [c for c in range(36) if c != 29]
    for s in ("old", "new"):
        for v in ("v0", "v2", "v2n2", "v2n3", "va14", "va15"):
            a, b = load(f"{s}_{v}"), load(f"{s}_{v}", 36, O2)
            print(f"- real {s} {NAME[v]}: round-3 binary equals round 2 in every column except the timing: {np.array_equal(a[:, phys], b[:, phys])}")
    for e in ("0.5", "0.91", "0.99"):
        for v in ("v0", "v2", "v2n2", "va15"):
            a, b = load(f"rv1000_e{e}_{v}", 10), load(f"rv_e{e}_{v}", 10, O2)
            print(f"- reversibility test e = {e} {NAME[v]} (1000 calls, 16 configurations): equals round 2 except the timing column: {np.array_equal(np.delete(a, 8, 1), np.delete(b, 8, 1))}")
    for e in ("0.5", "0.91", "0.99"):
        for v in ("v0", "v2n2", "va15"):
            a, b = load(f"lk6_e{e}_{v}", 16), load(f"lk32_e{e}_{v}", 16, O2)
            if a is None: continue
            m = a[:, 1] <= 100000
            cols = [c for c in range(16) if c not in (13,)]   # 13 = time
            print(f"- Kepler long run e = {e} {NAME[v]}: checkpoints 1e3..1e5 of the 1e6-call run equal round 2's lk32: {np.array_equal(a[m][:, cols], b[:, cols])}")


# ---------------------------------------------------------------- A
def section_A():
    print("\n## A. Reversibility\n")
    print("### A1. Round-2 test reproduced (runLong, gt_drift_inv reset every 128 calls, 1000 calls, 16 configurations)\n")
    print("| e | variant | trials/call | abs(dr)/abs(r) median / max |")
    print("| --- | --- | --- | --- |")
    for e in ("0.5", "0.91", "0.99"):
        for v in MAIN:
            a = load(f"rv1000_e{e}_{v}", 10)
            print(f"| {e} | {NAME[v]} | {a[:, 5].mean():.2f} | {np.median(a[:, 1]):.2g} / {a[:, 1].max():.2g} |")
    for g, gname in ((1, "gt_drift_inv carried across groups and the reversal"), (0, "gt_drift_inv reset every 128 calls (production)")):
        print(f"\n### A2. Free and mirrored backward run, 1024 calls, 64 configurations, {gname}\n")
        print("abs(dr)/abs(r) after forward + backward, median [95 % CI of the median] / max. Mirrored = backward run replays the forward run's accepted ds in reverse order (variant 6). Forward error = distance from the analytic orbit after the forward half.\n")
        print("| e | variant | trials/call fwd | free | mirrored | free / V0 free (median) | forward error vs analytic (median) |")
        print("| --- | --- | --- | --- | --- | --- | --- |")
        for e in ("0.5", "0.91", "0.99"):
            b0 = load(f"rm{g}_1024_e{e}_v0", 11)
            for v in MAIN:
                a = load(f"rm{g}_1024_e{e}_{v}", 11)
                cf, cm = boot_med(a[:, 1]), boot_med(a[:, 3])
                ci = boot_ratio(a[:, 1], b0[:, 1], 0.5, paired=False)
                print(f"| {e} | {NAME[v]} | {a[:, 7].mean():.2f} | {np.median(a[:, 1]):.2g} [{cf[0]:.2g}, {cf[1]:.2g}] / {a[:, 1].max():.2g} | "
                      f"{np.median(a[:, 3]):.2g} [{cm[0]:.2g}, {cm[1]:.2g}] / {a[:, 3].max():.2g} | {np.median(a[:, 1]) / np.median(b0[:, 1]):.2f} [{ci[0]:.2f}, {ci[1]:.2f}] | {np.median(a[:, 9]):.2g} |")
    # per call
    cols = "conf k M0 roa kap tr nacc wdtmax wdtlast dtlast dslast dsreg dHmax exdr exdv dEk frr frv mrr mrv npc tmiss btr fM fa fe fw mM ma me mw xM xa xe xw".split()
    C = {c: i for i, c in enumerate(cols)}
    print("\n### A3. Where the loss arises: one-call reversibility along the orbit (percall, 128 configurations x 1024 calls of 2^-16)\n")
    print("For every call of a forward chain: the call forward, velocities reversed, one call back (free step choice, and mirrored ds). "
          "Orbit-invariant measure: mean-anomaly difference |dM| [rad] of the reversed state (corrected for the end-time misses). "
          "Truncation = |dM| of the forward call against the analytic orbit. Sum = sum of the per-call |dM| along one configuration (median over configurations).\n")
    print("| e | variant | trials/call | calls with kappa > 0.1 | their share of sum abs(dM) free | abs(dM) free 50 / 99 % / max (all calls) | abs(dM) free, kappa > 0.1: 50 / 90 % / max | truncation abs(dM), kappa > 0.1: 50 / 90 % / max | free / truncation, kappa > 0.1, calls with truncation > 1e-12: median | sum abs(dM) free per configuration (median) | mirrored abs(dM) max |")
    print("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for e in ("0.91", "0.99"):
        for v in ("v0", "v2", "v2n2", "va15", "v2s", "v2e2"):
            a = load(f"pc128_e{e}_{v}", 35)
            fM, xM, mM, k = np.abs(a[:, C["fM"]]), np.abs(a[:, C["xM"]]), np.abs(a[:, C["mM"]]), a[:, C["kap"]]
            hi = k > 0.1; big = hi & (xM > 1e-12)
            s = np.bincount(a[:, 0].astype(int), weights=fM)
            print(f"| {e} | {NAME[v]} | {a[:, C['tr']].mean():.2f} | {100 * hi.mean():.1f} % | {fM[hi].sum() / fM.sum():.2f} | {fmt(q(fM, (.5, .99, 1)))} | {fmt(q(fM[hi], (.5, .9, 1)))} | "
                  f"{fmt(q(xM[hi], (.5, .9, 1)))} | {np.median(fM[big] / xM[big]) if big.any() else np.nan:.2f} ({big.sum()} calls) | {np.median(s):.2g} | {mM.max():.2g} |")
    print("\nPer-call reversibility by kappa (e = 0.99, all 128 x 1024 calls): median / 99 % of abs(dM) free\n")
    KB = [(0, 0.01), (0.01, 0.03), (0.03, 0.1), (0.1, 0.3), (0.3, 1), (1, 3), (3, np.inf)]
    print("| kappa | calls | " + " | ".join(NAME[v] for v in ("v0", "v2", "v2n2", "va15", "v2s", "v2e2")) + " |")
    print("| --- | --- |" + " --- |" * 6)
    D = {v: load(f"pc128_e0.99_{v}", 35) for v in ("v0", "v2", "v2n2", "va15", "v2s", "v2e2")}
    k = D["v0"][:, C["kap"]]
    for lo, hi in KB:
        m = (k >= lo) & (k < hi)
        print(f"| {lo:g}-{hi:g} | {m.sum()} | " + " | ".join("%.2g / %.2g" % tuple(q(np.abs(D[v][m, C['fM']]), (.5, .99))) for v in D) + " |")
    print("\n### A3b. Real recorded calls, perturbers and c.m. frozen at the call start (every 4th call): one-call reversibility abs(dr)/abs(r)\n")
    print("| set | variant | calls | free 50 / 99 % / max | mirrored 50 / 99 % / max | free, kappa > 0.1: 50 / 99 % | trials fwd / back |")
    print("| --- | --- | --- | --- | --- | --- | --- |")
    for s in ("old", "new"):
        for v in MAIN:
            a = load(f"rr{s}_{v}", 6)
            if a is None: continue
            hi = a[:, 1] > 0.1
            print(f"| {s} | {NAME[v]} | {len(a)} | {fmt(q(a[:, 2]))} | {fmt(q(a[:, 3]))} | {fmt(q(a[hi, 2], (.5, .99)))} | {a[:, 4].mean():.2f} / {a[:, 5].mean():.2f} |")


# ---------------------------------------------------------------- B
def binfit(x, y, floor, hi, nb=500, minf=5, bins=10 ** np.arange(-3, 0.51, 0.125)):
    def one(x, y):
        cx, cy = [], []
        for lo, h in zip(bins[:-1], bins[1:]):
            if h > hi * 1.0001: break
            m = (x >= lo) & (x < h)
            if m.sum() < 15: continue
            md = np.median(y[m])
            if md > minf * floor: cx.append(np.sqrt(lo * h)); cy.append(md - floor)
        if len(cx) < 3: return np.nan, len(cx)
        return np.polyfit(np.log(cx), np.log(cy), 1)[0], len(cx)
    p, n = one(x, y)
    bs = [one(x[i], y[i])[0] for i in (rng.integers(0, len(x), len(x)) for _ in range(nb))]
    return p, n, np.nanquantile(bs, [.025, .975]) if np.isfinite(bs).sum() > 10 else (np.nan, np.nan)


def ptfit(x, y, floor, hi=None, nb=500):
    m = y > 10 * floor
    if hi is not None: m &= x < hi
    if m.sum() < 10: return np.nan, m.sum(), (np.nan, np.nan)
    X, Y = np.log(x[m]), np.log(y[m] - floor)
    p = np.polyfit(X, Y, 1)[0]
    bs = [np.polyfit(X[i], Y[i], 1)[0] for i in (rng.integers(0, m.sum(), m.sum()) for _ in range(nb))]
    return p, m.sum(), np.quantile(bs, [.025, .975])


def section_B():
    print("\n## B. Error model: error = floor + C x^p\n")
    print("floor = median error of calls with kappa < 3e-3. 'binned' = least squares on log(median - floor) of quarter-decade bins (eighth-decade bins) whose median exceeds 5 x floor; "
          "'per call' = least squares on log(error - floor) of single calls with error > 10 x floor (as in round 2, which used error > 1e-14). 95 % bootstrap intervals over calls.\n")
    rows = []
    for s, e in ((5, "0.5"), (6, "0.91"), (7, "0.99")):
        for v in ("v2", "v0"):
            a = load(f"syn{s}_{v}")
            rows.append((f"Kepler e = {e}, all phases", v, a[:, KAP], a[:, EXDR], a[:, WDTMAX], a[:, ROA]))
    for s in ("old", "new"):
        ref = load(f"{s}_ref", 36, O2)
        for v in ("v2", "v0"):
            a = load(f"{s}_{v}")
            sel = (np.arange(len(a)) % 2 == 0) if s == "old" else np.ones(len(a), bool)
            rows.append((f"real {s}{' (cal. half)' if s == 'old' else ''}, aligned", v, a[sel, KAP], pe(a, ref)[sel], a[sel, WDTMAX], None))
            rows.append((f"real {s}{' (cal. half)' if s == 'old' else ''}, raw (not aligned)", v, a[sel, KAP], pe(a, ref, False)[sel], a[sel, WDTMAX], None))
            b = load(f"{s}np_{v}"); ok = np.isfinite(b[:, EXDR]) & (b[:, SD] < 1.0001)   # bound, no slowdown
            if s == "old": ok &= np.arange(len(b)) % 2 == 0
            rows.append((f"real {s} start states, perturbers removed, bound, slowdown 1, vs analytic", v, b[ok, KAP], b[ok, EXDR], b[ok, WDTMAX], b[ok, ROA]))
    print("| set | variant | calls | floor | binned, kappa < 0.1 | binned, kappa < 0.18 | binned, wdt_max < 0.1 | per call, all kappa (round-2 style) | per call, kappa < 0.1 |")
    print("| --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for name, v, k, y, w, roa in rows:
        fl = np.median(y[k < 3e-3])
        b1, b2, b3 = binfit(k, y, fl, 0.1), binfit(k, y, fl, 0.178), binfit(w, y, fl, 0.1)
        p1, p2 = ptfit(k, y, fl), ptfit(k, y, fl, 0.1)
        f = lambda r: f"{r[0]:.2f} [{r[2][0]:.2f}, {r[2][1]:.2f}]"
        print(f"| {name} | {NAME[v]} | {len(k)} | {fl:.2g} | {f(b1)} ({b1[1]} bins) | {f(b2)} | {f(b3)} | {f(p1)} (n = {p1[1]}) | {f(p2)} (n = {p2[1]}) |")
    print("\nKepler sets split by phase (V2, per call, kappa < 0.1, floor of the subset):\n")
    print("| e | r/a | calls | floor | p | C |")
    print("| --- | --- | --- | --- | --- | --- |")
    for s, e in ((6, "0.91"), (7, "0.99")):
        a = load(f"syn{s}_v2")
        for nm, m in (("> 0.5", a[:, ROA] > 0.5), ("< 0.5", a[:, ROA] < 0.5)):
            k, y = a[m, KAP], a[m, EXDR]; fl = np.median(y[k < 3e-3])
            r = ptfit(k, y, fl, 0.1)
            mm = (y > 10 * fl) & (k < 0.1)
            C = np.exp(np.polyfit(np.log(k[mm]), np.log(y[mm] - fl), 1)[1]) if mm.sum() > 3 else np.nan
            print(f"| {e} | {nm} | {m.sum()} | {fl:.2g} | {r[0]:.2f} [{r[2][0]:.2f}, {r[2][1]:.2f}] (n = {r[1]}) | {C:.3g} |")
    print("\nMedian error by kappa (Kepler e = 0.91; real old calls, aligned) and the median step size omega x dt of the largest accepted step (V2):\n")
    a0, a2 = load("syn6_v0"), load("syn6_v2")
    ref = load("old_ref", 36, O2); r0, r2 = load("old_v0"), load("old_v2")
    e0, e2 = pe(r0, ref), pe(r2, ref)
    print("| kappa | Kepler calls | Kepler V0 | Kepler V2 | V2 wdt_max | V2 accepted steps | real calls | real V0 | real V2 | real V2 wdt_max |")
    print("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    bins = 10 ** np.arange(-3, 0.51, 0.25)
    for lo, hi in zip(bins[:-1], bins[1:]):
        m = (a2[:, KAP] >= lo) & (a2[:, KAP] < hi); mr = (r2[:, KAP] >= lo) & (r2[:, KAP] < hi)
        if m.sum() < 5 and mr.sum() < 5: continue
        med = lambda x, mm: np.median(x[mm]) if mm.sum() else np.nan
        print(f"| {lo:.3g} | {m.sum()} | {med(a0[:, EXDR], m):.2g} | {med(a2[:, EXDR], m):.2g} | {med(a2[:, WDTMAX], m):.3g} | {a2[m, NACC].mean() if m.any() else np.nan:.2f} | "
              f"{mr.sum()} | {med(e0, mr):.2g} | {med(e2, mr):.2g} | {med(r2[:, WDTMAX], mr):.3g} |")


# ---------------------------------------------------------------- C
def powfit(c, y):
    """fit log y = a + p log c on the medians at 1e3, 1e4, 1e5; return p, prediction at 1e6, 1e7"""
    p, a = np.polyfit(np.log10(c), np.log10(y), 1)
    return p, 10 ** (a + 6 * p), 10 ** (a + 7 * p)


def growth_table(title, data, col, cks_fit=(1000, 10000, 100000), cks_show=(1000, 10000, 100000, 1000000), nb=1000):
    """data: variant -> array with rows (conf, calls, ..., col)"""
    print(f"\n{title}\n")
    print("| variant | " + " | ".join(f"median {int(c):.0e}" for c in cks_show) + " | p (fit 1e3-1e5) [95 % CI] | extrapolated 1e6 [95 % CI] | measured 1e6 | extrapolated 1e7 [95 % CI] |")
    print("| --- |" + " --- |" * (len(cks_show) + 4))
    out = {}
    for v, a in data.items():
        confs = np.unique(a[:, 0]).astype(int)
        M = {c: np.abs(a[a[:, 1] == c][:, col]) for c in cks_show if (a[:, 1] == c).any()}
        med = [np.median(M[c]) for c in cks_fit]
        p, y6, y7 = powfit(cks_fit, med)
        bs = []
        for _ in range(nb):
            i = rng.integers(0, len(confs), len(confs))
            bs.append(powfit(cks_fit, [np.median(M[c][i]) for c in cks_fit]))
        bs = np.array(bs)
        ci = np.quantile(bs, [.025, .975], axis=0)
        m6 = f"{np.median(M[1000000]):.2g}" if 1000000 in M else "-"
        print(f"| {NAME[v]} | " + " | ".join(f"{np.median(M[c]):.2g}" if c in M else "-" for c in cks_show) +
              f" | {p:.2f} [{ci[0, 0]:.2f}, {ci[1, 0]:.2f}] | {y6:.2g} [{ci[0, 1]:.2g}, {ci[1, 1]:.2g}] | {m6} | {y7:.2g} [{ci[0, 2]:.2g}, {ci[1, 2]:.2g}] |")
        out[v] = (M, p, y7)
    vs = list(data)
    if "v0" in data:
        M0 = out["v0"][0]
        for v in vs[1:]:
            M = out[v][0]
            cells = []
            for c in cks_show:
                if c in M and c in M0:
                    ci = boot_ratio(M[c], M0[c], 0.5, paired=True)
                    cells.append(f"{c:.0e}: {np.median(M[c]) / np.median(M0[c]):.2f} [{ci[0]:.2f}, {ci[1]:.2f}]")
            print(f"- ratio {NAME[v]} / V0 (median): " + "; ".join(cells))
    return out


def section_C():
    print("\n## C. Ratios above 1: absolute size and growth with the number of calls\n")
    for e in ("0.5", "0.91", "0.99"):
        D = {v: load(f"lk6_e{e}_{v}", 16) for v in ("v0", "v2n2", "va15")}
        if any(x is None for x in D.values()): continue
        growth_table(f"### Kepler e = {e}, 32 configurations: phase abs(dM) [rad]", D, 6)
        growth_table(f"### Kepler e = {e}: abs(dE/E)", D, 5)
        growth_table(f"### Kepler e = {e}: abs(da/a)", D, 3)
    T = {}
    for v in ("v0", "v2n2", "va15"):
        parts = [load(f"tr5_{sd}_{v}", 31) for sd in (3013, 3014)]
        if any(x is None for x in parts): break
        parts[1] = parts[1].copy(); parts[1][:, 0] += 16
        T[v] = np.vstack(parts)
    if len(T) == 3:
        growth_table("### Hierarchical triple, 32 configurations: abs(dE/E)", T, 3, cks_show=(1000, 10000, 100000))
    for e in ("0.5", "0.91", "0.99"):
        D = {}
        for v in ("v0", "v2n2", "va15"):
            rows = []
            for n in (1000, 10000, 100000):
                a = load(f"rvg{n}_e{e}_{v}", 10)
                if a is None: break
                rows.append(np.c_[a[:, 0], np.full(len(a), n), a[:, 1]])
            if len(rows) == 3: D[v] = np.vstack(rows)
        if len(D) == 3:
            growth_table(f"### Reversibility, e = {e}, 32 configurations: abs(dr)/abs(r) after N calls forward and N back", D, 2, cks_show=(1000, 10000, 100000))


if __name__ == "__main__":
    secs = sys.argv[1:] or ["check", "A", "B", "C", "D"]
    for s in secs:
        if s == "D":
            sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
            import rf_rev_fallback
            rf_rev_fallback.main(True)
        else:
            globals()["section_" + s]()
