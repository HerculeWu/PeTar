#!/usr/bin/env python3
"""IMBH King benchmark initial conditions (and the no-IMBH twin) for PeTar.

Food: .scratch/hard-step-taskflow/issues/03-imbh-king-benchmark-and-baseline.md
Spec: .scratch/hard-step-taskflow/spec.md, section "Benchmark".

Recipe
  1. mcluster (read-only use): King model W0 (default 7), N equal-mass stars, no binaries,
     Henon units (G = 1, M_stars = 1).
  2. Shift the stars to zero centre of mass and zero momentum.
  3. IMBH set: prepend an IMBH of mass fraction f (of the total mass, default 0.015) at
     (0,0,0) with velocity (0,0,0). It is free to move during the run.
     Twin set: the same stars without the IMBH.
  4. For each set separately: U = exact pairwise sum (G = 1, no softening, IMBH included),
     rescale all star velocities so that Q = -T/U = 0.5, asserted to 1e-12.
     Positions are not rescaled: they stay in Henon units of the star-only model.

NOTE: the rescale is global. With the IMBH the deeper central potential is not matched
by the stellar velocity profile, so the core is NOT in local equilibrium at t = 0; it
relaxes (contracts around the IMBH) during the first crossing times. That is acceptable
for a performance benchmark: it only needs a dominant cluster around the IMBH.

Output: <out>/imbh.input and <out>/twin.input (PeTar input via tools/initdata.sh, no SE
columns), plus the raw 7-column files <out>/imbh.dat, <out>/twin.dat.
"""
import argparse
import os
import subprocess
import sys

import numpy as np

Q_TARGET = 0.5
Q_TOL = 1e-12
HERE = os.path.dirname(os.path.abspath(__file__))
PETAR_ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
WORKSPACE = os.path.dirname(PETAR_ROOT)
DEFAULT_MCLUSTER = os.path.join(WORKSPACE, ".build", "mcluster", "mcluster_sse")


def potential_energy(m, x, chunk=512):
    """Exact pairwise U = -sum_{i<j} m_i m_j / r_ij (G = 1, no softening), O(N^2) in chunks."""
    n = len(m)
    u = 0.0
    for i0 in range(0, n, chunk):
        i1 = min(n, i0 + chunk)
        # pairs (i, j) with i in [i0, i1) and j > i
        for j0 in range(i0, n, chunk):
            j1 = min(n, j0 + chunk)
            dx = x[i0:i1, None, :] - x[None, j0:j1, :]
            r = np.sqrt(np.einsum("ijk,ijk->ij", dx, dx))
            mm = m[i0:i1, None] * m[None, j0:j1]
            if j0 == i0:
                iu = np.triu_indices(i1 - i0, k=1)
                u -= np.sum(mm[iu] / r[iu])
            else:
                u -= np.sum(mm / r)
    return u


def kinetic_energy(m, v):
    return 0.5 * np.sum(m * np.einsum("ij,ij->i", v, v))


def _virialise(m, x, v, star_mask):
    """Scale star velocities so that -T/U = Q_TARGET; asserts the result."""
    u = potential_energy(m, x)
    t = kinetic_energy(m, v)
    v = v.copy()
    v[star_mask] *= np.sqrt(Q_TARGET * -u / t)
    q = -kinetic_energy(m, v) / u
    assert abs(q - Q_TARGET) <= Q_TOL, f"virial ratio {q!r} differs from {Q_TARGET} by > {Q_TOL}"
    return v, q


def build_ics(m, x, v, imbh_frac=0.015):
    """Return ((m, x, v) with the IMBH as particle 0, (m, x, v) twin without it).

    m, x, v: star masses (N,), positions (N,3), velocities (N,3) in Henon units.
    imbh_frac: IMBH mass / total mass (stars + IMBH).
    """
    m = np.asarray(m, dtype=np.float64)
    x = np.asarray(x, dtype=np.float64)
    v = np.asarray(v, dtype=np.float64)
    assert 0.0 < imbh_frac < 1.0
    mtot = m.sum()
    xs = x - (m[:, None] * x).sum(axis=0) / mtot
    vs = v - (m[:, None] * v).sum(axis=0) / mtot

    m_imbh = imbh_frac / (1.0 - imbh_frac) * mtot
    mi = np.concatenate(([m_imbh], m))
    xi = np.vstack((np.zeros(3), xs))
    vi = np.vstack((np.zeros(3), vs))
    mask = np.ones(len(mi), dtype=bool)
    mask[0] = False
    vi, _ = _virialise(mi, xi, vi, mask)

    vt, _ = _virialise(m, xs, vs, np.ones(len(m), dtype=bool))
    return (mi, xi, vi), (m.copy(), xs, vt)


def run_mcluster(mcluster, n, w0, seed, workdir):
    """King model, equal mass, no binaries, N-body (Henon) units. Returns m, x, v."""
    os.makedirs(workdir, exist_ok=True)
    cmd = [mcluster, "-N", str(n), "-P", "1", "-W", str(w0), "-f", "0", "-b", "0",
           "-u", "0", "-C", "5", "-s", str(seed), "-o", "king"]
    with open(os.path.join(workdir, "mcluster.log"), "w") as log:
        subprocess.run(cmd, cwd=workdir, stdout=log, stderr=subprocess.STDOUT, check=True)
    d = np.loadtxt(os.path.join(workdir, "king.dat.10"))
    assert d.shape == (n, 7), d.shape
    return d[:, 0], d[:, 1:4], d[:, 4:7]


def write_petar_input(m, x, v, path_dat):
    """Write 7 columns with full precision, then convert with PeTar's tools/initdata.sh."""
    np.savetxt(path_dat, np.column_stack((m, x, v)), fmt="%.17g")
    path_input = os.path.splitext(path_dat)[0] + ".input"
    subprocess.run(["bash", os.path.join(PETAR_ROOT, "tools", "initdata.sh"),
                    "-f", path_input, path_dat], check=True, stdout=subprocess.DEVNULL)
    return path_input


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--n", type=int, default=10000, help="number of stars (default 10000)")
    ap.add_argument("--w0", type=float, default=7.0, help="King W0 (default 7)")
    ap.add_argument("--seed", type=int, default=20261119, help="mcluster seed")
    ap.add_argument("--imbh-frac", type=float, default=0.015, help="IMBH mass / total mass (default 0.015)")
    ap.add_argument("--mcluster", default=DEFAULT_MCLUSTER, help="mcluster_sse binary")
    ap.add_argument("--out", required=True, help="output directory")
    a = ap.parse_args(argv)

    m, x, v = run_mcluster(a.mcluster, a.n, a.w0, a.seed, os.path.join(a.out, "mcluster"))
    imbh, twin = build_ics(m, x, v, a.imbh_frac)
    for name, (mm, xx, vv) in (("imbh", imbh), ("twin", twin)):
        path = write_petar_input(mm, xx, vv, os.path.join(a.out, name + ".dat"))
        q = -kinetic_energy(mm, vv) / potential_energy(mm, xx)
        print(f"{name}: N={len(mm)} M={mm.sum():.10g} Q={q:.15f} -> {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
