#!/usr/bin/env python3
"""Tables for the fix test (second round, 2026-12-04). Reads .build/rootfind_fix/out.
usage: python3 PeTar/test/stig/ar_rootfind/rf_fix_report.py [out dir] > report.txt"""
import os, re, sys
import numpy as np

O = sys.argv[1] if len(sys.argv) > 1 else ".build/rootfind_fix/out"
NCOL = 36
(IDX, DT, KAP, X, TR, REG, SHORT, OVER, ENER, FIN, BIS, FITFB, GUARD, APPR, NF, PAIRS, TMISS, DE, EPOT) = range(19)
R, V, SD, NS = 19, 22, 25, 29
NPC, PCACC, PCOVER, NCAP, KAPAPPR = 31, 32, 33, 34, 35
TERR = 1.1102230246251565e-16
VARS = ["v0", "v2", "v2n2", "v2n3", "va14", "va15"]
NAME = {"v0": "V0", "v2": "V2", "v2n2": "V2-2", "v2n3": "V2-3", "va14": "V2-a(1e-14)", "va15": "V2-a(1e-15)", "ref": "ref", "ref16": "ref ds/16"}
rng = np.random.default_rng(1)
VERDICT = {v: {} for v in VARS}


def load(name, nc=NCOL):
    f = os.path.join(O, name + ".bin")
    return np.fromfile(f).reshape(-1, nc) if os.path.exists(f) else None


def q(a, ps=(0.5, 0.9, 0.99, 1.0)):
    return np.quantile(a, ps) if len(a) else [np.nan] * len(ps)


def fmt(xs, f="%.2g"):
    return " / ".join(f % x for x in xs)


def poserr(a, ref, align):
    dr = a[:, R:R + 3] - ref[:, R:R + 3]
    if align:   # compare at the same time: remove v * (t_a - t_ref) (first order; both stop within 1.1e-16 of t_end)
        dr = dr - ref[:, V:V + 3] * (a[:, TMISS] - ref[:, TMISS])[:, None]
    return np.linalg.norm(dr, axis=1) / np.linalg.norm(ref[:, R:R + 3], axis=1)


def boot_ratio(x, y, p, n=400):
    """95 % bootstrap interval of quantile_p(x)/quantile_p(y), paired resampling"""
    idx = rng.integers(0, len(x), size=(n, len(x)))
    r = np.quantile(x[idx], p, axis=1) / np.quantile(y[idx], p, axis=1)
    return np.quantile(r, [0.025, 0.975])


def real_section():
    print("\n## Real 2-member calls\n")
    print("Calibration half: old calls with even index. Evaluation: old calls with odd index (eval-old) and all new-seed calls.")
    print("Position error = relative-orbit position difference to the reference at the end of the call (relative).")
    print("'aligned' compares at the same time (removes v x (t_end miss difference)); 'raw' is the measure of the first round.\n")
    S = {}
    for s in ("old", "new"):
        S[s] = {v: load(f"{s}_{v}") for v in VARS + ["ref", "orig"]}
    n_old = len(S["old"]["v0"])
    ev = {"eval-old": ("old", np.arange(n_old) % 2 == 1), "new": ("new", np.ones(len(S["new"]["v0"]), bool)),
          "cal-old": ("old", np.arange(n_old) % 2 == 0)}
    phys = [IDX, DT, KAP, X, TR, NF, PAIRS, TMISS, DE, EPOT] + list(range(R, SD + 1))
    for s in ("old", "new"):
        print(f"- {s}: copy at V0 equals unmodified SDAR in every physical column: {np.array_equal(S[s]['orig'][:, phys], S[s]['v0'][:, phys])}")
    for tag in ("eval-old", "new", "cal-old"):
        s, m = ev[tag]
        d = S[s]; ref = d["ref"][m]; a0 = d["v0"][m]
        print(f"\n### {tag} ({m.sum()} calls)\n")
        print("| variant | hit | trials 50/90/99/max | mean trials | force evals 50/90/99/max | pieces n: share n=1/2/3/>3 | pieces passed t_end | n capped | dE/Epot 50/90/99/max | pos. aligned 50/90/99/max | pos. raw 50/90/99/max |")
        print("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
        e0a = poserr(a0, ref, 1); e0r = poserr(a0, ref, 0); E0 = np.abs(a0[:, DE] / a0[:, EPOT])
        for v in VARS:
            a = d[v][m]
            hit = 100 * (np.abs(a[:, TMISS]) <= TERR).mean()
            npc = a[:, NPC]
            sh = [(npc <= 1).mean(), (npc == 2).mean(), (npc == 3).mean(), (npc > 3).mean()]
            E = np.abs(a[:, DE] / a[:, EPOT]); ea = poserr(a, ref, 1); er = poserr(a, ref, 0)
            print(f"| {NAME[v]} | {hit:.2f} % | {fmt(q(a[:, TR]), '%g')} | {a[:, TR].mean():.3f} | {fmt(q(a[:, NF]), '%g')} | " +
                  " / ".join("%.3f" % x for x in sh) + f" | {int(a[:, PCOVER].sum())} | {int(a[:, NCAP].sum())} | {fmt(q(E))} | {fmt(q(ea))} | {fmt(q(er))} |")
            if tag != "cal-old":
                VERDICT[v].setdefault("hit", []).append(hit == 100)
                for nm, x, y in (("pos_a", ea, e0a), ("pos_r", er, e0r), ("E", E, E0)):
                    for p in (0.5, 0.99):
                        r = np.quantile(x, p) / np.quantile(y, p)
                        ci = boot_ratio(x, y, p)
                        VERDICT[v].setdefault(nm, []).append((tag, p, r, ci))
        print("\nRatio to V0 (quantile of variant / quantile of V0) with 95 % bootstrap interval:\n")
        print("| variant | pos. aligned 50 % | pos. aligned 99 % | pos. raw 50 % | pos. raw 99 % | dE 50 % | dE 99 % |")
        print("| --- | --- | --- | --- | --- | --- | --- |")
        for v in VARS[1:]:
            a = d[v][m]
            x = {"pa": poserr(a, ref, 1), "pr": poserr(a, ref, 0), "E": np.abs(a[:, DE] / a[:, EPOT])}
            y = {"pa": e0a, "pr": e0r, "E": E0}
            cells = []
            for k in ("pa", "pr", "E"):
                for p in (0.5, 0.99):
                    ci = boot_ratio(x[k], y[k], p)
                    cells.append("%.2f [%.2f, %.2f]" % (np.quantile(x[k], p) / np.quantile(y[k], p), ci[0], ci[1]))
            print(f"| {NAME[v]} | " + " | ".join(cells) + " |")
    # by kappa, eval sets combined
    print("\n### Aligned position error 50 % / 99 % by kappa (eval-old + new)\n")
    KB = [(0, 0.01), (0.01, 0.05), (0.05, 0.1), (0.1, 0.3), (0.3, np.inf)]
    print("| kappa | calls | " + " | ".join(NAME[v] for v in VARS) + " | mean trials " + " / ".join(NAME[v] for v in VARS) + " |")
    print("| --- | --- |" + " --- |" * (len(VARS) + 1))
    cat = lambda v: np.vstack([S["old"][v][ev["eval-old"][1]], S["new"][v]])
    ref = cat("ref"); k = cat("v0")[:, KAP]
    for lo, hi in KB:
        m = (k >= lo) & (k < hi)
        print(f"| {lo:g}-{hi:g} | {m.sum()} | " + " | ".join("%.2g / %.2g" % tuple(q(poserr(cat(v)[m], ref[m], 1), (0.5, 0.99))) for v in VARS) +
              " | " + " / ".join("%.2f" % cat(v)[m, TR].mean() for v in VARS) + " |")


def synth_section():
    print("\n## Synthetic stress sets (2000 calls each; no perturbers)\n")
    print("| set | variant | hit | mean trials | trials 99/max | dE/Epot 50/99/max | pos. aligned vs ref 50/99/max |")
    print("| --- | --- | --- | --- | --- | --- | --- |")
    for s, t in ((1, "e=0.99 peri"), (2, "flybys"), (3, "kappa 0.3-3"), (4, "kappa 1e-6..1e-3")):
        ref = load(f"syn{s}_ref")
        for v in VARS:
            a = load(f"syn{s}_{v}")
            hit = 100 * (np.abs(a[:, TMISS]) <= TERR).mean()
            VERDICT[v].setdefault("hit", []).append(hit == 100)
            print(f"| {t} | {NAME[v]} | {hit:.2f} % | {a[:, TR].mean():.2f} | {fmt(q(a[:, TR], (0.99, 1)), '%g')} | {fmt(q(np.abs(a[:, DE] / a[:, EPOT]), (0.5, 0.99, 1)))} | {fmt(q(poserr(a, ref, 1), (0.5, 0.99, 1)))} |")


def longkep_section(pre="lk", nconf=8, verdict=False):
    print(f"\n## Long run ({pre}): unperturbed Kepler orbit, {nconf} configurations per e, 1e5 calls of 2^-16, period 0.02\n")
    print("Group re-created every 128 calls (tree step 2^-9) keeping its time offset, so no time is lost. Exact = analytic Kepler orbit at the elapsed time.")
    print(f"Columns: median / max over the {nconf} configurations. Phase = |mean anomaly difference| [rad].\n")
    print("| e | variant | trials/call | calls | abs(da/a) | abs(de) | abs(dE/E) | phase | pos. vs exact | max end-time miss | calls missing t_end |")
    print("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for e in ("0.5", "0.91", "0.99"):
        D = {v: load(f"{pre}_e{e}_{v}", 16) for v in VARS}
        for c in (1000, 10000, 100000):
            for v in VARS:
                a = D[v]; m = a[:, 1] == c
                b = a[m]
                med = lambda col: "%.2g / %.2g" % (np.median(np.abs(b[:, col])), np.abs(b[:, col]).max())
                print(f"| {e} | {NAME[v]} | {b[:, 9].mean():.2f} | {c:g} | {med(3)} | {med(4)} | {med(5)} | {med(6)} | {med(7)} | {b[:, 12].max():.2g} | {int(b[:, 11].sum())} |")
                if c in (1000, 100000) and verdict:
                    b0 = D["v0"][D["v0"][:, 1] == c]
                    ci = boot_ratio(np.abs(b[:, 6]), np.abs(b0[:, 6]), 0.5, 2000)
                    VERDICT[v].setdefault("phase", []).append((e, c, np.median(np.abs(b[:, 6])) / np.median(np.abs(b0[:, 6])), ci[0], ci[1], np.abs(b[:, 6]).max() / np.abs(b0[:, 6]).max()))
                if c == 100000 and verdict:
                    b0 = D["v0"][D["v0"][:, 1] == c]
                    ci = boot_ratio(np.abs(b[:, 5]), np.abs(b0[:, 5]), 0.5, 2000)
                    VERDICT[v].setdefault("E_long", []).append((e, np.median(np.abs(b[:, 5])) / np.median(np.abs(b0[:, 5])), ci[0], ci[1], np.abs(b[:, 5]).max() / np.abs(b0[:, 5]).max()))
                    VERDICT[v].setdefault("hit", []).append(b[:, 11].sum() == 0)


def revers_section():
    print("\n## Time reversibility: 1000 calls forward, velocities reversed (new group), 1000 calls, velocities reversed back\n")
    print("16 configurations per e. Distance from the initial relative state, median / max.\n")
    print("| e | variant | trials/call | abs(dr)/abs(r) | abs(dv)/abs(v) | abs(dE/E) | phase [rad] |")
    print("| --- | --- | --- | --- | --- | --- | --- |")
    for e in ("0.5", "0.91", "0.99"):
        for v in VARS + ["ref"]:
            a = load(f"rv_e{e}_{v}", 10)
            md = lambda col: "%.2g / %.2g" % (np.median(np.abs(a[:, col])), np.abs(a[:, col]).max())
            print(f"| {e} | {NAME[v]} | {a[:, 5].mean():.2f} | {md(1)} | {md(2)} | {md(3)} | {md(4)} |")


def triple_section(pres=("tr",), verdict=False):
    print("\n## Hierarchical triple: IMBH 0.015 + inner binary 1e-4 + 1e-4 (a_in 2e-4, e_in 0.1) on an outer orbit (a 0.00535, e 0.1), mutual inclination 30 deg\n")
    print(f"Files {pres}: 8 configurations each (tr) or 16 per seed (tr32_*); random phases and orientation, 1e4 calls of 2^-16, group re-created every 128 calls. Reference: V0 with ds x 1/256; 'ref ds/16' shows the reference's own spread.")
    print("Differences vs the reference at the same elapsed time (time offsets are carried, so the elapsed times agree to 1e-16). Median / max over configurations.\n")
    D = {v: np.vstack([load(f"{p}_{v}", 31) for p in pres]) for v in VARS + ["ref", "ref16"]}
    ref = D["ref"]
    print("| calls | variant | trials/call | abs(dE/E) | inner abs(da/a) | inner abs(de) | outer abs(da/a) | outer abs(de) | inner rel. pos. diff | outer rel. pos. diff |")
    print("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    def relvec(a):
        st = a[:, 8:26].reshape(-1, 3, 6)
        inner = st[:, 2, :3] - st[:, 1, :3]
        outer = 0.5 * (st[:, 1, :3] + st[:, 2, :3]) - st[:, 0, :3]
        return inner, outer
    for c in (1000, 10000):
        mr = ref[:, 1] == c; r = ref[mr]; ri, ro = relvec(r)
        for v in VARS + ["ref16", "ref"]:
            a = D[v]; m = a[:, 1] == c; b = a[m]
            bi, bo = relvec(b)
            md = lambda x: "%.2g / %.2g" % (np.median(np.abs(x)), np.abs(x).max())
            cells = [md(b[:, 3]), md((b[:, 4] - r[:, 4]) / r[:, 4]), md(b[:, 5] - r[:, 5]), md((b[:, 6] - r[:, 6]) / r[:, 6]), md(b[:, 7] - r[:, 7]),
                     md(np.linalg.norm(bi - ri, axis=1) / np.linalg.norm(ri, axis=1)), md(np.linalg.norm(bo - ro, axis=1) / np.linalg.norm(ro, axis=1))]
            print(f"| {c} | {NAME[v]} | {b[:, 26].mean():.2f} | " + " | ".join(cells) + " |")
            if c == 10000 and v in VARS and verdict:
                b0 = D["v0"][D["v0"][:, 1] == c]
                ci = boot_ratio(np.abs(b[:, 3]), np.abs(b0[:, 3]), 0.5, 2000)
                VERDICT[v].setdefault("E_triple", (np.median(np.abs(b[:, 3])) / np.median(np.abs(b0[:, 3])), ci[0], ci[1], np.abs(b[:, 3]).max() / np.abs(b0[:, 3]).max()))
                VERDICT[v]["hit"].append(b[:, 28].sum() == 0)
    print("\nMax slow-down factor seen in the triple runs: %g; calls missing t_end: %d" % (max(D[v][:, 30].max() for v in D), int(sum(D[v][D[v][:, 1] == 10000, 28].sum() for v in D))))


def cluster_section():
    TAGS = ["crf_tradeoff_dump_all", "crf_dump_d.run0", "crf_dump_p100.run0"]
    LBL = {"crf_tradeoff_dump_all": "old 1280", "crf_dump_d.run0": "benchmark 576", "crf_dump_p100.run0": "costly 576"}
    dt = np.dtype([("id", "i8"), ("m", "f8"), ("x", "f8", 3), ("v", "f8", 3)])
    import glob
    for t in TAGS:
        print(f"\n## Cluster-dump replay: {LBL[t]} ({t})\n")
        print("| variant | sum of wall minima [s] | vs V0 | AR steps | Hermite steps | sum abs(de) | max position diff vs V0 |")
        print("| --- | --- | --- | --- | --- | --- | --- |")
        base = None
        for v in VARS:
            L = [l.split() for l in open(os.path.join(O, f"{t}_{v}.txt")) if l.startswith("STIG_CRF")]
            a = np.array([[float(x) for x in l[2:]] for l in L])
            md = 0.0
            if v != "v0":
                for g in glob.glob(os.path.join(O, f"{t}_v0", "*.state")):
                    s0 = np.fromfile(g, dtype=dt); s1 = np.fromfile(g.replace(f"{t}_v0", f"{t}_{v}"), dtype=dt)
                    md = max(md, np.abs(s0["x"] - s1["x"]).max())
            if base is None:
                base = a[:, 2].sum()
            print(f"| {NAME[v]} | {a[:, 2].sum():.3f} | {a[:, 2].sum() / base:.3f} | {int(a[:, 5].sum())} | {int(a[:, 4].sum())} | {np.abs(a[:, 3]).sum():.4g} | {md:.2g} |")
        print("\n| variant | members | calls | mean trials | 50 % | 99 % | max | hit | mean planned pieces (approach) | pieces passed t_end |")
        print("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
        for v in VARS:
            c = np.fromfile(os.path.join(O, f"{t}_{v}", "calls.bin")).reshape(-1, 17)
            hit_all = True
            for nm in sorted(set(c[:, 1].astype(int))):
                m = c[:, 1] == nm; tr = c[m, 2]
                hit = 100 * (np.abs(c[m, 11]) <= TERR).mean(); hit_all &= hit == 100
                mp = c[m, 12][c[m, 12] > 0]
                print(f"| {NAME[v]} | {nm} | {m.sum()} | {tr.mean():.2f} | {np.median(tr):g} | {np.quantile(tr, .99):g} | {tr.max():g} | {hit:.2f} % | {mp.mean() if len(mp) else 0:.2f} | {int(c[m, 14].sum())} |")
            VERDICT[v].setdefault("hit", []).append(hit_all)


def timing_section():
    f = os.path.join(O, "timing.txt")
    T = {}
    for l in open(f):
        m = re.search(r"variant=(\S+) set=(\S+) wall=(\S+) calls (\d+), time in integrateToTime (\S+) s", l)
        if m:
            T.setdefault((m.group(1), m.group(2)), []).append((float(m.group(3)), float(m.group(5))))
    print("\n## Timing (single thread, real calls, time inside integrateToTime, median of 3 rounds; process wall in brackets)\n")
    print("| variant | old [s] | new [s] | sum | vs V0 (unmodified) | all rounds old / new |")
    print("| --- | --- | --- | --- | --- | --- |")
    base = None
    for v in ["orig"] + VARS[1:]:
        o = np.median([x[1] for x in T[(v, "old")]]); n = np.median([x[1] for x in T[(v, "new")]])
        ow = np.median([x[0] for x in T[(v, "old")]]); nw = np.median([x[0] for x in T[(v, "new")]])
        if base is None:
            base = o + n
        VERDICT.setdefault("_time", {})[v] = (o + n) / base
        print(f"| {'V0' if v == 'orig' else NAME[v]} | {o:.3f} ({ow:.2f}) | {n:.3f} ({nw:.2f}) | {o + n:.3f} | {(o + n) / base:.3f} | "
              + ", ".join("%.3f" % x[1] for x in T[(v, 'old')]) + " / " + ", ".join("%.3f" % x[1] for x in T[(v, 'new')]) + " |")


def verdict_section():
    print("\n## Acceptance (ratio of the variant's quantile to V0's; pass if <= 1; [95 % paired bootstrap interval])\n")
    for v in VARS[1:]:
        d = VERDICT[v]
        print(f"### {NAME[v]}")
        print(f"- (1) end time hit in all sets: {all(d['hit'])}")
        for nm, lab in (("pos_a", "(2) position, aligned"), ("pos_r", "(2) position, raw"), ("E", "(4) per-call energy")):
            print(f"- {lab}: " + "; ".join("%s %d%%: %.2f [%.2f, %.2f]" % (t, p * 100, r, ci[0], ci[1]) for t, p, r, ci in d[nm]))
        print("- (3) phase vs V0 (median ratio [CI] / max ratio): " + "; ".join("e=%s %d: %.2f [%.2f, %.2f] / %.2f" % x for x in d["phase"]))
        print("- (4) long-run energy at 1e5 (median ratio [CI] / max ratio): " + "; ".join("e=%s: %.2f [%.2f, %.2f] / %.2f" % x for x in d["E_long"]))
        print("- (4) triple energy at 1e4 (median ratio [CI] / max ratio): %.2f [%.2f, %.2f] / %.2f" % d["E_triple"])
        print(f"- time vs V0: {VERDICT['_time'][v]:.3f}\n")


if __name__ == "__main__":
    real_section()
    synth_section()
    cluster_section()
    longkep_section("lk", 8)
    longkep_section("lk32", 32, verdict=True)
    revers_section()
    triple_section(("tr",))
    triple_section(("tr32_3013", "tr32_3014"), verdict=True)
    timing_section()
    verdict_section()
