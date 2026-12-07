#!/usr/bin/env python3
"""Validation level 2 (2026-12-05): initial conditions (G = 1) for l2_ar nbody. Writes .build/val/l2/ic/*.txt
(lines: m x y z vx vy vz).
  kozai   SDAR paper (arXiv:2002.07938) sec. 6.1, Table 1: inner 0.9 + 0.1, a = 1e-3, e = 0.9, theta = 1.5;
          outer: inner pair (1.0) + tertiary 2.0, a = 1, e = 0.99, theta = 0.1; phi = psi = 0, E = 3.14 for both
  flyby   sec. 6.3, Table 3 (case SD-3): in1 0.9 + 0.1, a = 1e-3, e = 0.9; in2 0.009 + 0.001, a = 2e-3, e = 0.9
          (theta = 1.5, E = 3.14 for both); outer in1 (1.0) - in2 (0.01): a = -1, e = 1.025, theta = 0.1, F = -2
  pyth    Pythagorean three-body problem: masses 3, 4, 5 at rest at (1, 3), (-2, -1), (1, -1)
Euler rotation z(phi) x(theta) z(psi) applied to the orbit in its plane (periapsis along x)."""
import math, os, numpy as np
O = ".build/val/l2/ic"; os.makedirs(O, exist_ok=True)

def rel(M, a, e, th, ph, ps, anom):
    """relative position / velocity (secondary - primary) for total mass M"""
    if e < 1:
        E = anom; n = math.sqrt(M / a**3); Ed = n / (1 - e * math.cos(E))
        r = np.array([a * (math.cos(E) - e), a * math.sqrt(1 - e * e) * math.sin(E), 0.0])
        v = np.array([-a * math.sin(E) * Ed, a * math.sqrt(1 - e * e) * math.cos(E) * Ed, 0.0])
    else:
        F = anom; A = -a; n = math.sqrt(M / A**3); Fd = n / (e * math.cosh(F) - 1)
        r = np.array([A * (e - math.cosh(F)), A * math.sqrt(e * e - 1) * math.sinh(F), 0.0])
        v = np.array([-A * math.sinh(F) * Fd, A * math.sqrt(e * e - 1) * math.cosh(F) * Fd, 0.0])
    def Rz(x): return np.array([[math.cos(x), -math.sin(x), 0], [math.sin(x), math.cos(x), 0], [0, 0, 1]])
    def Rx(x): return np.array([[1, 0, 0], [0, math.cos(x), -math.sin(x)], [0, math.sin(x), math.cos(x)]])
    R = Rz(ph) @ Rx(th) @ Rz(ps)
    return R @ r, R @ v

def split(m1, m2, r, v, cx, cv):
    M = m1 + m2
    return [(m1, cx - m2 / M * r, cv - m2 / M * v), (m2, cx + m1 / M * r, cv + m1 / M * v)]

def write(name, ps):
    M = sum(p[0] for p in ps); cx = sum(p[0] * p[1] for p in ps) / M; cv = sum(p[0] * p[2] for p in ps) / M
    with open(f"{O}/{name}.txt", "w") as f:
        for m, x, v in ps:
            x, v = x - cx, v - cv
            f.write(f"{m:.17e} {x[0]:.17e} {x[1]:.17e} {x[2]:.17e} {v[0]:.17e} {v[1]:.17e} {v[2]:.17e}\n")
    print("wrote", f"{O}/{name}.txt")

z = np.zeros(3)
# Kozai triple: outer orbit of (inner pair, tertiary)
ro, vo = rel(3.0, 1.0, 0.99, 0.1, 0, 0, 3.14)
(mi, xi, vi), (m3, x3, v3) = split(1.0, 2.0, ro, vo, z, z)
rin, vin = rel(1.0, 1e-3, 0.9, 1.5, 0, 0, 3.14)
write("kozai", split(0.9, 0.1, rin, vin, xi, vi) + [(m3, x3, v3)])
# binary-binary hyperbolic flyby
ro, vo = rel(1.01, -1.0, 1.025, 0.1, 0, 0, -2.0)
(m1, x1, v1), (m2, x2, v2) = split(1.0, 0.01, ro, vo, z, z)
r1, w1 = rel(1.0, 1e-3, 0.9, 1.5, 0, 0, 3.14)
r2, w2 = rel(0.01, 2e-3, 0.9, 1.5, 0, 0, 3.14)
write("flyby", split(0.9, 0.1, r1, w1, x1, v1) + split(0.009, 0.001, r2, w2, x2, v2))
print("flyby initial separation", np.linalg.norm(ro))
write("pyth", [(3.0, np.array([1.0, 3.0, 0.0]), z), (4.0, np.array([-2.0, -1.0, 0.0]), z), (5.0, np.array([1.0, -1.0, 0.0]), z)])
