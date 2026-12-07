#!/usr/bin/env python3
"""Validation level 1 (2026-12-05): compare the initial-state records (l1_force init_<build>.txt) of the ORIGINAL
and the ALL binary: force (acc, jerk, pot), first block step, neighbour counts / nearest / minimum mass / flag,
neighbour list. usage: l1_compare.py <dir with init_ORIG.txt and init_ALL.txt> ..."""
import math, sys

def load(p):
    d = {}
    for ln in open(p):
        w = ln.split()
        key = (w[0], w[1], w[2])
        dt = float(w[5]); f = list(map(float, w[6:13]))
        k = w.index("nb"); nb = w[k + 1:k + 6]; rmin_sq = float(w[k + 6])
        L = w.index("L"); end = w.index("res") if "res" in w else len(w)
        d[key] = (w[3], dt, f, nb, rmin_sq, w[L + 1:end])
    return d

for D in sys.argv[1:]:
    a, b = load(D + "/init_ORIG.txt"), load(D + "/init_ALL.txt")
    assert a.keys() == b.keys(), "different entity sets"
    n = len(a); ndt = nnb = nl = nid = nexact = 0; mda = mdj = mdp = 0.0; g14 = 0
    for k in a:
        x, y = a[k], b[k]
        nid += x[0] != y[0]; ndt += x[1] != y[1]; nnb += x[3] != y[3]; nl += x[5] != y[5]
        fa, fb = x[2], y[2]; nexact += fa == fb
        na = math.sqrt(sum(v * v for v in fa[0:3])); nj = math.sqrt(sum(v * v for v in fa[3:6]))
        da = math.sqrt(sum((fa[i] - fb[i]) ** 2 for i in range(3))) / max(na, 1e-300)
        dj = math.sqrt(sum((fa[i] - fb[i]) ** 2 for i in range(3, 6))) / max(nj, 1e-300)
        dp = abs(fa[6] - fb[6]) / max(abs(fa[6]), 1e-300)
        mda, mdj, mdp = max(mda, da), max(mdj, dj), max(mdp, dp); g14 += max(da, dj) > 1e-14
    print(f"{D}: entities {n} force_bitwise {nexact} maxrel acc {mda:.3e} jerk {mdj:.3e} pot {mdp:.3e} >1e-14 {g14} | "
          f"id_diff {nid} first_step_diff {ndt} nb_scalar_diff {nnb} nb_list_diff {nl}")
