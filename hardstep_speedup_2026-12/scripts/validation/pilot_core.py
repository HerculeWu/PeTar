#!/usr/bin/env python3
"""Validation pilots (2026-12-05): core radius (Casertano & Hut 1985, 6th neighbour, density weighted) and the 1 %
and 10 % Lagrangian radii from the PeTar ASCII snapshots data.<i> of one run directory. Mutual nearest neighbours
closer than 1e-2 are merged into their centre of mass first (binaries count as one system).
usage: pilot_core.py <run dir> [<run dir> ...]  -> lines: run t r_c r_1% r_10%"""
import glob, os, sys
import numpy as np
from scipy.spatial import cKDTree

def systems(m, x):
    d, j = cKDTree(x).query(x, k=2); d, j = d[:, 1], j[:, 1]
    i = np.arange(len(m)); pair = (j[j] == i) & (d < 1e-2) & (i < j)
    a, b = i[pair], j[pair]; keep = np.ones(len(m), bool); keep[a] = keep[b] = False
    M = np.concatenate([m[keep], m[a] + m[b]])
    X = np.concatenate([x[keep], (m[a, None] * x[a] + m[b, None] * x[b]) / (m[a] + m[b])[:, None]])
    return M, X

def core(path):
    with open(path) as f: t = float(f.readline().split()[2])
    d = np.loadtxt(path, skiprows=1, usecols=range(4))
    m, x = systems(d[:, 0], d[:, 1:4])
    dist, idx = cKDTree(x).query(x, k=7)
    rho = (m[idx[:, 1:6]].sum(1)) / (4 / 3 * np.pi * dist[:, 6] ** 3)
    w = rho ** 2; xc = (w[:, None] * x).sum(0) / w.sum()
    r = np.linalg.norm(x - xc, axis=1); rc = np.sqrt((w * r ** 2).sum() / w.sum())
    o = np.argsort(r); cm = np.cumsum(m[o]) / m.sum()
    return t, rc, r[o][np.searchsorted(cm, 0.01)], r[o][np.searchsorted(cm, 0.1)]

for d in sys.argv[1:]:
    fs = sorted(glob.glob(os.path.join(d, "data.[0-9]*")), key=lambda s: int(s.rsplit(".", 1)[1]))
    for f in fs:
        print(os.path.basename(d.rstrip("/")), "%.3f %.5f %.5f %.5f" % core(f))
