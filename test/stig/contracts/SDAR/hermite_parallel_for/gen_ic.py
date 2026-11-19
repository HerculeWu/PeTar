#!/usr/bin/env python3
"""Deterministic Plummer sphere (N=256, G=1, Henon units) with 16 tight pairs,
written in SDAR sample/Hermite input format: N, then 'm x y z vx vy vz r', then 0 groups."""
import math, random, sys
rng = random.Random(20261119)
N, NB = 256, 16
m = 1.0 / N
ps = []
def plummer():
    r = 1.0 / math.sqrt(rng.random() ** (-2.0 / 3.0) - 1.0)
    while True:
        x, y = rng.random(), rng.random() * 0.1
        if y < x * x * (1 - x * x) ** 3.5: break
    v = x * math.sqrt(2.0) * (1 + r * r) ** -0.25
    def iso(a):
        z = 2 * rng.random() - 1; t = 2 * math.pi * rng.random(); s = math.sqrt(1 - z * z)
        return [a * s * math.cos(t), a * s * math.sin(t), a * z]
    return iso(r), iso(v)
sc = 3 * math.pi / 16
for i in range(N - NB):
    p, v = plummer()
    ps.append([m] + [c * sc for c in p] + [c / math.sqrt(sc) for c in v])
for i in range(NB // 2):
    p, v = plummer(); p = [c * sc for c in p]; v = [c / math.sqrt(sc) for c in v]
    a = 2e-3; dv = math.sqrt(2 * m / a) * 0.5
    ps.append([m, p[0] + a / 2, p[1], p[2], v[0], v[1] + dv, v[2]])
    ps.append([m, p[0] - a / 2, p[1], p[2], v[0], v[1] - dv, v[2]])
out = sys.stdout
out.write(f"{len(ps)}\n")
for q in ps: out.write(" ".join(repr(c) for c in q) + " 0.0\n")
out.write("0\n")
