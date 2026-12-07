#!/usr/bin/env python3
"""Tables for the root-finding replay (2026-12-04). Reads .build/rootfind/out (rf_replay, crf_replay output).
usage: python3 PeTar/test/stig/ar_rootfind/rf_report.py [out dir] > report.txt"""
import glob, os, re, sys
import numpy as np

O = sys.argv[1] if len(sys.argv) > 1 else ".build/rootfind/out"
NCOL = int(os.environ.get("RF_NCOL", "31"))   # 36 for the fix-test output
(IDX, DT, KAP, X, TR, REG, SHORT, OVER, ENER, FIN, BIS, FITFB, GUARD, APPR, NF, PAIRS, TMISS, DE, EPOT) = range(19)
R, V, SD, RECSTEPS, RECDR, RECDV, NS, TMISSREL = 19, 22, 25, 26, 27, 28, 29, 30
TERR = 1.1102230246251565e-16
VARS = ["v0", "v1", "v2", "v3"]
KBINS = [(0, 0.01), (0.01, 0.05), (0.05, 0.1), (0.1, 0.3), (0.3, np.inf)]


def load(name):
    f = os.path.join(O, name + ".bin")
    return np.fromfile(f).reshape(-1, NCOL) if os.path.exists(f) else None


def q(a, ps=(0.5, 0.9, 0.99, 1.0)):
    return np.quantile(a, ps) if len(a) else [np.nan] * len(ps)


def fmt(xs, f="%.3g"):
    return " / ".join(f % x for x in xs)


def reldiff(a, b, col):
    d = np.linalg.norm(a[:, col:col + 3] - b[:, col:col + 3], axis=1)
    return d / np.linalg.norm(b[:, col:col + 3], axis=1)


def section(tag, title):
    d = {v: load(f"{tag}_{v}") for v in VARS + ["ref", "orig"]}
    if d["v0"] is None:
        return
    n = len(d["v0"])
    print(f"\n## {title} ({tag}, {n} calls)\n")
    if d["orig"] is not None:
        phys = [IDX, DT, KAP, X, TR, NF, PAIRS, TMISS, DE, EPOT] + list(range(R, SD + 1)) + [RECSTEPS, RECDR, RECDV, TMISSREL]
        print("copy at variant 0 equals unmodified SDAR in every physical column:", np.array_equal(d["orig"][:, phys], d["v0"][:, phys]))
    a0 = d["v0"]
    if a0[:, RECSTEPS].any():
        print("replay V0 vs recorded call: steps mean %.3f vs %.3f, equal in %.1f %% of calls; relative-orbit position difference 50/90/99/max %s"
              % (a0[:, TR].mean(), a0[:, RECSTEPS].mean(), 100 * (a0[:, TR] == a0[:, RECSTEPS]).mean(), fmt(q(a0[:, RECDR]))))
    print("slow-down factor != 1 in replay: %d calls" % (a0[:, SD] != 1).sum())
    print("\n### 1. End time and trials\n")
    print("| variant | end time hit | bisections | fit fallbacks | dt<=0 guards | trials 50/90/99/max | force evals 50/90/99/max | mean trials | regular | accepted short | rejected overshoot | energy reject | final |")
    print("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for v in VARS + ["ref"]:
        a = d[v]
        if a is None:
            continue
        hit = (np.abs(a[:, TMISS]) <= TERR).mean() * 100
        print(f"| {v} | {hit:.2f} % | {int(a[:, BIS].sum())} | {int(a[:, FITFB].sum())} | {int(a[:, GUARD].sum())} | {fmt(q(a[:, TR]), '%g')} | {fmt(q(a[:, NF]), '%g')} | {a[:, TR].mean():.2f} | "
              + " | ".join("%.3f" % a[:, c].mean() for c in (REG, SHORT, OVER, ENER, FIN)) + " |")
    print("\nMean trials per call by kappa bin (calls in bin):\n")
    print("| kappa | calls | " + " | ".join(VARS) + " | V2/V0 |")
    print("| --- | --- |" + " --- |" * (len(VARS) + 1))
    k = a0[:, KAP]
    for lo, hi in KBINS:
        m = (k >= lo) & (k < hi)
        if not m.any():
            continue
        vals = [d[v][m, TR].mean() for v in VARS]
        print(f"| {lo:g}-{hi:g} | {m.sum()} | " + " | ".join("%.2f" % x for x in vals) + " | %.3f |" % (vals[2] / vals[0]))
    print("\n99 % / max trials by kappa bin:\n")
    print("| kappa | " + " | ".join(VARS) + " |")
    print("| --- |" + " --- |" * len(VARS))
    for lo, hi in KBINS:
        m = (k >= lo) & (k < hi)
        if not m.any():
            continue
        print(f"| {lo:g}-{hi:g} | " + " | ".join("%g / %g" % (np.quantile(d[v][m, TR], .99), d[v][m, TR].max()) for v in VARS) + " |")
    print("\n### 3. Accuracy\n")
    print("| variant | abs(dE)/abs(E_pot) 50/90/99/max | share of calls 10x worse / 10x better than V0 (and above 1e-13) | position diff vs V0 50/90/99/max | velocity diff vs V0 50/90/99/max | position diff vs ref 50/90/99/max | velocity diff vs ref 50/90/99/max |")
    print("| --- | --- | --- | --- | --- | --- | --- |")
    e0 = np.abs(a0[:, DE] / a0[:, EPOT])
    for v in VARS + ["ref"]:
        a = d[v]
        if a is None:
            continue
        e = np.abs(a[:, DE] / a[:, EPOT])
        worse = ((e > 10 * e0) & (e > 1e-13)).mean() * 100
        better = ((e0 > 10 * e) & (e0 > 1e-13)).mean() * 100
        cols = [fmt(q(e)), "%.2f %% / %.2f %%" % (worse, better), fmt(q(reldiff(a, a0, R))), fmt(q(reldiff(a, a0, V)))]
        if d["ref"] is not None:
            cols += [fmt(q(reldiff(a, d["ref"], R))), fmt(q(reldiff(a, d["ref"], V)))]
        print(f"| {v} | " + " | ".join(cols) + " |")
    if d["ref"] is not None:
        print("\nPosition difference vs ref, 99 % / max, by kappa bin:\n")
        print("| kappa | " + " | ".join(VARS) + " |")
        print("| --- |" + " --- |" * len(VARS))
        for lo, hi in KBINS:
            m = (k >= lo) & (k < hi)
            if not m.any():
                continue
            print(f"| {lo:g}-{hi:g} | " + " | ".join("%.2g / %.2g" % tuple(q(reldiff(d[v][m], d["ref"][m], R), (0.99, 1.0))) for v in VARS) + " |")
    print("\nFLOP proxy (sum over calls of force evaluations x pair interactions, relative to V0): " +
          ", ".join("%s %.3f" % (v, d[v][:, PAIRS].sum() / a0[:, PAIRS].sum()) for v in VARS))
    print("Time inside integrateToTime in this run (single run, not the timing test): " +
          ", ".join("%s %.3f s" % (v, d[v][:, NS].sum() * 1e-9) for v in VARS + ["ref", "orig"] if d[v] is not None))


def drift():
    d = {}
    for v in VARS + ["ref"]:
        f = os.path.join(O, f"drift_{v}.bin")
        if os.path.exists(f):
            d[v] = np.fromfile(f).reshape(-1, 19)
    if "v0" not in d:
        return
    print(f"\n## Drift: e = 0.91, {len(d['v0'])} configurations x 1000 consecutive calls of 2^-16, group re-created every 128 calls\n")
    print("Columns: 50 % / 90 % / max over configurations. Exact = analytic Kepler orbit (no perturbers).\n")
    print("| variant | trials per call | abs(da/a) | abs(de) | abs(dE/E) | position vs exact | velocity vs exact | position vs V0 | position vs ref | bisections | sum of tree-step end-time misses (max abs) |")
    print("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for v, a in d.items():
        def pd(b):
            return np.linalg.norm(a[:, 13:16] - b[:, 13:16], axis=1) / np.linalg.norm(b[:, 13:16], axis=1)
        cols = ["%.2f" % (a[:, 6].sum() / (1000 * len(a)))] + [fmt(q(np.abs(a[:, c]), (0.5, 0.9, 1.0))) for c in (1, 2, 3, 4, 5)]
        cols += [fmt(q(pd(d["v0"]), (0.5, 0.9, 1.0))), fmt(q(pd(d["ref"]), (0.5, 0.9, 1.0))) if "ref" in d else "-"]
        cols += ["%d" % a[:, 9].sum(), "%.2g" % np.abs(a[:, 10]).max()]
        print(f"| {v} | " + " | ".join(cols) + " |")


def cluster():
    tags = sorted({re.sub(r"_(orig|v\d)\.txt$", "", os.path.basename(f)) for f in glob.glob(os.path.join(O, "crf_*_v0.txt"))})
    for t in tags:
        print(f"\n## Cluster-dump replay {t}\n")
        rows = {}
        for v in ["orig"] + VARS:
            f = os.path.join(O, f"{t}_{v}.txt")
            if not os.path.exists(f):
                continue
            L = [l.split() for l in open(f) if l.startswith("STIG_CRF")]
            rows[v] = np.array([[float(x) for x in l[2:]] for l in L])
        if "orig" in rows and "v0" in rows:
            same = all(open(g).read() == open(g.replace("_orig/", "_v0/")).read() for g in []) if False else None
            sd = []
            for g in glob.glob(os.path.join(O, f"{t}_orig", "*.state")):
                h = g.replace(f"{t}_orig", f"{t}_v0")
                sd.append(open(g, "rb").read() == open(h, "rb").read())
            print("final states copy V0 = unmodified: %d of %d dumps identical; AR steps equal: %s" % (sum(sd), len(sd), np.array_equal(rows["orig"][:, 5], rows["v0"][:, 5])))
        print("| variant | dumps | sum of wall minima [s] | AR steps | Hermite steps | sum abs(de) | max position diff vs V0 |")
        print("| --- | --- | --- | --- | --- | --- | --- |")
        dt = np.dtype([("id", "i8"), ("m", "f8"), ("x", "f8", 3), ("v", "f8", 3)])
        for v, a in rows.items():
            md = 0.0
            if v not in ("orig", "v0"):
                for g in glob.glob(os.path.join(O, f"{t}_v0", "*.state")):
                    s0 = np.fromfile(g, dtype=dt); s1 = np.fromfile(g.replace(f"{t}_v0", f"{t}_{v}"), dtype=dt)
                    md = max(md, np.abs(s0["x"] - s1["x"]).max())
            print(f"| {v} | {len(a)} | {a[:, 2].sum():.3f} | {int(a[:, 5].sum())} | {int(a[:, 4].sum())} | {np.abs(a[:, 3]).sum():.4g} | {md:.2g} |")
        print("\nPer AR call, by member count (trials mean / 50 / 99 % / max; end time hit; overshoot rejects per call; bisections):\n")
        print("| variant | members | calls | mean | 50 % | 99 % | max | hit | overshoot rejects | accepted short | bisections |")
        print("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
        for v in VARS:
            f = os.path.join(O, f"{t}_{v}", "calls.bin")
            if not os.path.exists(f):
                continue
            c = np.fromfile(f).reshape(-1, 12)
            for nm in sorted(set(c[:, 1].astype(int))):
                m = c[:, 1] == nm
                tr = c[m, 2]
                print(f"| {v} | {nm} | {m.sum()} | {tr.mean():.2f} | {np.median(tr):g} | {np.quantile(tr, .99):g} | {tr.max():g} | {100 * (np.abs(c[m, 11]) <= TERR).mean():.2f} % | {c[m, 5].mean():.3f} | {c[m, 4].mean():.3f} | {int(c[m, 8].sum())} |")


def timing():
    f = os.path.join(O, "timing.txt")
    if not os.path.exists(f):
        return
    T = {}
    for l in open(f):
        m = re.search(r"variant=(\S+) set=(\S+) wall=(\S+) calls (\d+), time in integrateToTime (\S+) s", l)
        if m:
            T.setdefault((m.group(1), m.group(2)), []).append((float(m.group(3)), float(m.group(5))))
    print("\n## Timing (single thread, median of 3 rounds; time inside integrateToTime / process wall)\n")
    print("| variant | old calls [s] | new-seed calls [s] | sum | relative to V0 (unmodified) |")
    print("| --- | --- | --- | --- | --- |")
    base = None
    for v in ["orig", "1", "2", "3"]:
        if (v, "old") not in T:
            continue
        o = np.median([x[1] for x in T[(v, "old")]]); n = np.median([x[1] for x in T[(v, "new")]])
        ow = np.median([x[0] for x in T[(v, "old")]]); nw = np.median([x[0] for x in T[(v, "new")]])
        if base is None:
            base = o + n
        print(f"| {'V0' if v == 'orig' else 'V' + v} | {o:.3f} ({ow:.2f}) | {n:.3f} ({nw:.2f}) | {o + n:.3f} | {(o + n) / base:.3f} |")
        print(f"|  (all rounds) | {', '.join('%.3f' % x[1] for x in T[(v, 'old')])} | {', '.join('%.3f' % x[1] for x in T[(v, 'new')])} | | |")


if __name__ == "__main__":
    section("old", "Real calls, old benchmark run")
    section("new", "Real calls, new seed 20261120")
    for s, t in ((1, "Synthetic: e = 0.99 near pericentre"), (2, "Synthetic: unbound flybys"), (3, "Synthetic: kappa 0.3-3"), (4, "Synthetic: kappa 1e-6 to 1e-3")):
        section(f"syn{s}", t)
    drift()
    cluster()
    timing()
