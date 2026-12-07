#!/usr/bin/env python3
"""Validation level 2.2-2.4 (2026-12-05): reports for l2_ar nbody output (rows: t dE |L|err steps K kappa.. P m x v ..).
usage: l2_nbody_report.py kozai|flyby|pyth [dir]"""
import sys, math, numpy as np
D = sys.argv[2] if len(sys.argv) > 2 else ".build/val/l2/nb"

def load(f):
    T, dE, dL, st, P = [], [], [], [], []
    for ln in open(f):
        if ln.startswith("#"): continue
        w = ln.split()
        if "P" not in w or (len(w) - w.index("P") - 1) % 7: continue   # incomplete last line of a killed run
        k = w.index("P")
        try: [float(x) for x in w[k + 1:]]
        except ValueError: continue
        T.append(float(w[0])); dE.append(float(w[1])); dL.append(float(w[2])); st.append(int(w[3]))
        P.append(np.array(list(map(float, w[k + 1:]))).reshape(-1, 7))
    return np.array(T), np.array(dE), np.array(dL), np.array(st), P

def el(m1, m2, x1, v1, x2, v2):
    r, v = x2 - x1, v2 - v1; mu = m1 + m2; rr = np.linalg.norm(r); v2_ = v @ v
    a = 1 / (2 / rr - v2_ / mu); ev = ((v2_ - mu / rr) * r - (r @ v) * v) / mu; h = np.cross(r, v)
    return a, np.linalg.norm(ev), h

def cm(p, idx):
    m = p[idx, 0].sum(); return m, (p[idx, 0, None] * p[idx, 1:4]).sum(0) / m, (p[idx, 0, None] * p[idx, 4:7]).sum(0) / m

def kozai():
    print("| run | t reached | e_in max (t < 60) | t of first e max | e_in min (t < 60) | incl. at t = 0 / at e max [deg] | max abs(dL/L) (t < 60) | max abs(dE/E) (t < 60) | steps |")
    print("| --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    out = {}; cross = {}
    for run in ["kozai_sd", "kozai_nosd"]:
        for v in ["ORIG", "ALL"]:
            T, dE, dL, st, P = load(f"{D}/{run}.{v}.txt")
            e, inc = [], []
            for p in P:
                a1, e1, h1 = el(p[0, 0], p[1, 0], p[0, 1:4], p[0, 4:7], p[1, 1:4], p[1, 4:7])
                mi, xi, vi = cm(p, [0, 1])
                a2, e2, h2 = el(mi, p[2, 0], xi, vi, p[2, 1:4], p[2, 4:7])
                e.append(e1); inc.append(math.degrees(math.acos(h1 @ h2 / np.linalg.norm(h1) / np.linalg.norm(h2))))
            e, inc = np.array(e), np.array(inc); m = T < 60
            k = np.argmax(np.where(m, e, -1))
            out[(run, v)] = (e[m].max(), T[k], T, e)
            c99 = T[np.argmax(e > 0.99)]; c995 = T[np.argmax(e > 0.995)]
            cross[(run, v)] = (c99, c995)
            print(f"| {run} {v} | {T[-1]:.2f} | {e[m].max():.8f} | {T[k]:.3f} | {e[m].min():.6f} | {inc[0]:.3f} / {inc[k]:.3f} | {np.abs(dL[m]).max():.2e} | {np.abs(dE[m]).max():.2e} | {st[-1]} |")
    for run in ["kozai_sd", "kozai_nosd"]:
        eo, to = out[(run, "ORIG")][:2]; ea, ta = out[(run, "ALL")][:2]
        print(f"{run}: ALL vs ORIG: 1 - e_max {1-ea:.4e} vs {1-eo:.4e} (rel diff of e_max {abs(ea-eo)/eo:.2e}), t(e_max) {ta:.3f} vs {to:.3f} (rel diff {abs(ta-to)/to:.2e})")
    for k, c in cross.items(): print(f"{k[0]} {k[1]}: first t with e_in > 0.99: {c[0]:.3f}, > 0.995: {c[1]:.3f}")
    # SD vs no-SD reference
    for v in ["ORIG", "ALL"]:
        es, ts = out[("kozai_sd", v)][:2]; en, tn = out[("kozai_nosd", v)][:2]
        print(f"{v}: slow-down vs reference: e_max {es:.8f} vs {en:.8f}, t(e_max) {ts:.3f} vs {tn:.3f}")
    # e(t) agreement over time
    T1, e1 = out[("kozai_nosd", "ORIG")][2:]; T2, e2 = out[("kozai_nosd", "ALL")][2:]
    n = min(len(T1), len(T2))
    for tt in [10, 20, 30, 40, 45, 50, 60, 80]:
        i = np.searchsorted(T1[:n], tt)
        if i < n: print(f"  no-SD e_in at t = {T1[i]:.2f}: ORIG {e1[i]:.10f} ALL {e2[i]:.10f}")

def flyby():
    print("| run | t | binary 1 a | binary 1 e | binary 2 a | binary 2 e | max abs(dL/L) | final dE/E | steps |")
    print("| --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    res = {}
    for run in ["flyby_sd", "flyby_nosd"]:
        for v in ["ORIG", "ALL"]:
            T, dE, dL, st, P = load(f"{D}/{run}.{v}.txt")
            for k in [0, len(T) - 1]:
                p = P[k]
                a1, e1, _ = el(p[0, 0], p[1, 0], p[0, 1:4], p[0, 4:7], p[1, 1:4], p[1, 4:7])
                a2, e2, _ = el(p[2, 0], p[3, 0], p[2, 1:4], p[2, 4:7], p[3, 1:4], p[3, 4:7])
                print(f"| {run} {v} | {T[k]:.3f} | {a1:.10e} | {e1:.10f} | {a2:.10e} | {e2:.10f} | {np.abs(dL[:k+1]).max():.2e} | {dE[k]:.2e} | {st[k]} |")
            res[(run, v)] = (a1, e1, a2, e2)
    for run in ["flyby_sd", "flyby_nosd"]:
        o, a = res[(run, "ORIG")], res[(run, "ALL")]
        print(f"{run}: ALL vs ORIG relative: a1 {abs(a[0]-o[0])/o[0]:.2e} e1 {abs(a[1]-o[1])/o[1]:.2e} a2 {abs(a[2]-o[2])/o[2]:.2e} e2 {abs(a[3]-o[3])/o[3]:.2e}")
    for v in ["ORIG", "ALL"]:
        s, n = res[("flyby_sd", v)], res[("flyby_nosd", v)]
        print(f"{v}: slow-down vs no slow-down relative: a1 {abs(s[0]-n[0])/n[0]:.2e} e1 {abs(s[1]-n[1])/n[1]:.2e} a2 {abs(s[2]-n[2])/n[2]:.2e} e2 {abs(s[3]-n[3])/n[3]:.2e}")

def pyth():
    for v in ["ORIG", "ALL"]:
        T, dE, dL, st, P = load(f"{D}/pyth.{v}.txt")
        p = P[-1]; best = None
        for i, j in [(0, 1), (0, 2), (1, 2)]:
            a, e, _ = el(p[i, 0], p[j, 0], p[i, 1:4], p[i, 4:7], p[j, 1:4], p[j, 4:7])
            if a > 0 and (best is None or a < best[2]): best = (i, j, a, e)
        i, j, a, e = best; k = 3 - i - j
        # escape time: last time the third body was within 3 x (current binary separation scale) ... use: first t after which
        # body k stays unbound from the binary c.m. and receding
        tesc = None
        for n in range(len(T)):
            q = P[n]; mb, xb, vb = cm(q, [i, j])
            r = q[k, 1:4] - xb; w = q[k, 4:7] - vb
            eb = 0.5 * (w @ w) - (mb + q[k, 0]) / np.linalg.norm(r)
            if eb > 0 and r @ w > 0:
                if tesc is None: tesc = T[n]
            else: tesc = None
        mb, xb, vb = cm(p, [i, j]); r = p[k, 1:4] - xb
        print(f"pyth {v}: t {T[-1]:.1f} binary masses {p[i,0]:.0f}+{p[j,0]:.0f} a {a:.10f} e {e:.10f}; escaper mass {p[k,0]:.0f} at r {np.linalg.norm(r):.4f}, "
              f"unbound and receding since t = {tesc}; final dE/E {dE[-1]:.2e} steps {st[-1]}")

{"kozai": kozai, "flyby": flyby, "pyth": pyth}[sys.argv[1]]()
