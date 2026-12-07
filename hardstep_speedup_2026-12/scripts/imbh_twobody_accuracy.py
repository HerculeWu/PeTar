#!/usr/bin/env python3
"""IMBH + one star: orbital-element drift with AR versus Hermite (several eta), through PeTar itself.

Food: archive/hard-step-taskflow/issues/04-taskflow-cluster-loop-v1.md (parameter tuning, step 1:
is Hermite accurate enough for IMBH-bound stars that a smaller --r-bin moves out of AR?)

The pair is fully inside r_in (no tree force), in Henon units (G = 1) with the benchmark masses
(IMBH 0.015228, star 1e-4). It starts at apocentre. --n-field light particles at rest on a sphere of
radius 100 bring the mean mass to the benchmark's <m> = 1.0151e-4. This matters: PeTar divides eta
by (m_max/<m>)^(1/4) per cluster (hard.hpp, HardIntegrator::initial), about 3.5 for the IMBH, and
r_in scales with (m/<m>)^(1/3). The shell exerts no force inside and does not move noticeably by t=18.
- AR mode:      --r-bin large, so the pair is an AR group.
- Hermite mode: --r-bin tiny, so the pair stays two Hermite singles, --hermite-eta <eta>.
Per snapshot it computes a, e and the relative two-body energy, and prints, per case, the drift
|da/a|, |de| and max |dE/E_bin| after n_orb orbits, and the process wall time.

usage: imbh_twobody_accuracy.py --petar BIN --out DIR [--a 2e-3] [--e 0.5] [--n-orb 2000]
                                [--modes ar,h0.1,h0.07,h0.05]
Run through tools/run.sh (it starts PeTar directly, one process at a time).
"""
import argparse
import glob
import math
import os
import re
import subprocess
import time

M_IMBH = 0.015228426395939089
M_STAR = 1e-4


MEAN_MASS = 0.00010151269137045   # benchmark <m> (IMBH run, N = 10001)


def field_shell(n):
    """n equal-mass particles at rest on a Fibonacci sphere of radius 100, so that the mean mass
    of all n + 2 particles equals MEAN_MASS."""
    if n == 0:
        return []
    m = (MEAN_MASS * (n + 2) - M_IMBH - M_STAR) / n
    out = []
    for k in range(n):
        z = 1 - 2 * (k + 0.5) / n
        rho, phi = math.sqrt(1 - z * z), math.pi * (3 - math.sqrt(5)) * k
        out.append((m, (100 * rho * math.cos(phi), 100 * rho * math.sin(phi), 100 * z), (0, 0, 0), 3 + k))
    return out


def two_body_ic(a, e):
    """IMBH and star in the centre-of-mass frame, star at apocentre on the +x axis."""
    mt = M_IMBH + M_STAR
    r = a * (1 + e)
    v = math.sqrt(mt * (1 - e) / (a * (1 + e)))   # vis-viva at apocentre
    # relative vector star - IMBH = (r, 0, 0), (0, v, 0)
    f_s, f_b = M_IMBH / mt, M_STAR / mt
    return [(M_IMBH, (-f_b * r, 0, 0), (0, -f_b * v, 0), 1),
            (M_STAR, (f_s * r, 0, 0), (0, f_s * v, 0), 2)]


def write_input(path, ptcls):
    with open(path, "w") as f:
        f.write(f"0 {len(ptcls)} 0\n")
        for m, x, v, pid in ptcls:
            f.write(" ".join(f"{q:.17g}" for q in (m, *x, *v)) + f" 0 0 {pid}" + " 0" * 10 + "\n")


def elements(m1, x1, v1, m2, x2, v2):
    mt = m1 + m2
    dx = [b - a for a, b in zip(x1, x2)]
    dv = [b - a for a, b in zip(v1, v2)]
    r = math.sqrt(sum(q * q for q in dx))
    v2s = sum(q * q for q in dv)
    eps = 0.5 * v2s - mt / r                      # specific orbital energy
    a = -mt / (2 * eps)
    h = (dx[1] * dv[2] - dx[2] * dv[1], dx[2] * dv[0] - dx[0] * dv[2], dx[0] * dv[1] - dx[1] * dv[0])
    h2 = sum(q * q for q in h)
    e = math.sqrt(max(0.0, 1 + 2 * eps * h2 / (mt * mt)))
    return a, e, eps


def read_snapshot(path):
    """Return {id: (m, x, v)} from a PeTar ASCII snapshot (first line is the header)."""
    out = {}
    with open(path) as f:
        f.readline()
        for line in f:
            c = line.split()
            if len(c) < 10:
                continue
            out[int(float(c[9]))] = (float(c[0]), tuple(map(float, c[1:4])), tuple(map(float, c[4:7])))
    return out


def run_case(a, petar, mode, args):
    period = 2 * math.pi * math.sqrt(a ** 3 / (M_IMBH + M_STAR))
    t_end = args.n_orb * period
    d = os.path.join(args.out, f"a{a:g}_e{args.e:g}_{mode}")
    os.makedirs(d, exist_ok=True)
    for f in glob.glob(os.path.join(d, "data.*")):
        os.remove(f)
    write_input(os.path.join(d, "pair.input"), two_body_ic(a, args.e) + field_shell(args.n_field))
    opts = ["-u", "0", "-b", "0", "-t", f"{t_end:.17g}", "-o", f"{t_end / args.n_out:.17g}",
            "-s", f"{args.dt_soft:g}", "-r", "0.1", "--r-ratio", "0.1", "--r-search-min", "0.2",
            "-w", "1", "--write-group-info", "0", "-i", "1"]
    if mode == "ar":
        opts += ["--r-bin", "0.05"]
    else:
        opts += ["--r-bin", "1e-7", "--hermite-eta", mode[1:]]
    env = dict(os.environ, OMP_NUM_THREADS="1")
    t0 = time.time()
    with open(os.path.join(d, "stdout"), "w") as fo, open(os.path.join(d, "stderr"), "w") as fe:
        rc = subprocess.run([os.path.abspath(petar)] + opts + ["pair.input"], cwd=d, env=env,
                            stdout=fo, stderr=fe).returncode
    wall = time.time() - t0
    if rc != 0:
        return dict(mode=mode, error=f"rc={rc}, see {d}")
    snaps = sorted((f for f in glob.glob(os.path.join(d, "data.*")) if re.fullmatch(r"data\.\d+", os.path.basename(f))),
                   key=lambda f: int(f.rsplit(".", 1)[1]))
    el = []
    for f in snaps:
        p = read_snapshot(f)
        if 1 in p and 2 in p:
            el.append(elements(*p[1], *p[2]))
    if len(el) < 2:
        return dict(mode=mode, error=f"no usable snapshots in {d}")
    a0, e0, eps0 = el[0]
    a1, e1, _ = el[-1]
    dE = max(abs(x[2] - eps0) / abs(eps0) for x in el)
    return dict(mode=mode, n_snap=len(el), da_rel=(a1 - a0) / a0, de=e1 - e0, max_dE_rel=dE, wall=wall)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--petar", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--a", default="2e-3", help="comma-separated semi-major axes")
    ap.add_argument("--e", type=float, default=0.5)
    ap.add_argument("--n-orb", type=int, default=2000)
    ap.add_argument("--n-out", type=int, default=50, help="snapshots per run")
    ap.add_argument("--dt-soft", type=float, default=1.0 / 512)
    ap.add_argument("--modes", default="ar,h0.1,h0.07,h0.05")
    ap.add_argument("--n-field", type=int, default=1000, help="light shell particles setting <m> (0 = pair only)")
    args = ap.parse_args()
    print(f"# e={args.e} n_orb={args.n_orb} n_field={args.n_field}")
    print(f"{'a':>8} {'mode':>6} {'da/a':>11} {'de':>11} {'max|dE/E|':>11} {'wall[s]':>8}")
    for a in map(float, args.a.split(",")):
        for mode in args.modes.split(","):
            r = run_case(a, args.petar, mode, args)
            if "error" in r:
                print(f"{a:8.2g} {mode:>6} ERROR {r['error']}")
            else:
                print(f"{a:8.2g} {mode:>6} {r['da_rel']:11.3e} {r['de']:11.3e} {r['max_dE_rel']:11.3e} {r['wall']:8.1f}",
                      flush=True)


if __name__ == "__main__":
    main()
