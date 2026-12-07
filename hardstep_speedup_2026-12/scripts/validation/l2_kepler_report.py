#!/usr/bin/env python3
"""Validation level 2.1 (2026-12-05): Kepler chains (l2_ar kepler). Per quantity (da/a, de, d omega, dM, and dM minus the phase drift caused by the error in a, -1.5 n int da/a dt): final value,
drift per 1e6 calls = mean checkpoint increment (1000 checkpoints) with 95 % CI from the increments (random walk + drift
model), z = drift / its standard error, and whether ALL's drift lies in ORIGINAL's 95 % CI.
usage: l2_kepler_report.py [dir]"""
import sys, numpy as np
D = sys.argv[1] if len(sys.argv) > 1 else ".build/val/l2/kep"
Q = ["da/a", "de", "domega", "dM", "dM - a-induced"]
def load(f):
    a = np.loadtxt(f)
    # phase drift caused by the error in a: dM_a(t) = -1.5 n integral (da/a) dt (n = 1, P = 2 pi); residual column
    t, da = a[:, 1], a[:, 2]
    I = np.concatenate([[0.0], np.cumsum(0.5 * (da[1:] + da[:-1]) * np.diff(t))]) + da[0] * t[0] / 2
    res = a[:, 5] + 1.5 * I
    return np.column_stack([a, res])
print("| set | e | quantity | ORIG final | ALL final | ORIG drift /1e6 calls [95 % CI] | z ORIG | ALL drift /1e6 calls | z ALL | ALL in ORIG CI |")
print("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
for s in "AB":
    for e in ["0.9", "0.99", "0.999", "0.9999"]:
        o, a = load(f"{D}/{s}_{e}_ORIG.txt"), load(f"{D}/{s}_{e}_ALL.txt")
        for k, q in enumerate(Q):
            res = []
            for x in (o, a):
                y = np.concatenate([[0.0], x[:, 2 + k if k < 4 else 7]]); calls = np.concatenate([[0], x[:, 0]])
                d = np.diff(y); per = (calls[-1] - calls[0]) / len(d)
                m, se = d.mean(), d.std(ddof=1) / np.sqrt(len(d))
                res.append((y[-1], m / per * 1e6, 1.96 * se / per * 1e6, m / se if se > 0 else 0))
            (fo, so, co, zo), (fa, sa, ca, za) = res
            ok = abs(sa - so) <= co
            print(f"| {s} | {e} | {q} | {fo:.3e} | {fa:.3e} | {so:.3e} [{so-co:.3e}, {so+co:.3e}] | {zo:.1f} | {sa:.3e} | {za:.1f} | {'yes' if ok else 'NO'} |")
