#!/usr/bin/env python3
"""IMBH King benchmark runner: cluster-integration-loop utilisation baseline.

Food: archive/hard-step-taskflow/issues/03-imbh-king-benchmark-and-baseline.md

The PeTar binary must be built with -D OMP_PROFILE (see README_imbh_king.md here); at exit it prints
one line to stderr (src/stig_cluster_loop_profile.hpp):

  STIG_CLUSTER_LOOP n_thread= n_loop= wall= busy= hard_wall= dom_steps= dom_total=
                    dom_hermite= dom_ar= dom_nptcl_max=

  wall       summed wall time of the cluster-integration loop (driveForMultiClusterOMP)
  busy       summed per-thread time inside cluster integration (existing OMP_PROFILE timers)
  hard_wall  summed wall time of the hard step (SystemHard drift: single + multi clusters)
  dom_*      time inside clusters that were dominant in their step (cost > step busy / threads):
             total, Hermite step (predict+force+correct), AR groups; max particle count.

utilisation = busy / (wall * n_thread)

Usage (each PeTar run goes through tools/run.sh, one run per call):
  bench_imbh_king.py run   --petar <bin> --input <file.input> --t-end T --out <dir> [--tag name]
  bench_imbh_king.py report <dir> [<dir> ...]     # median of runs + spread per tag
"""
import argparse
import glob
import json
import os
import statistics
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
RUN_SH = os.path.abspath(os.path.join(HERE, "..", "..", "..", "tools", "run.sh"))
PREFIX = "STIG_CLUSTER_LOOP"
INT_KEYS = ("n_thread", "n_loop", "dom_steps", "dom_nptcl_max")


def parse_profile_line(line):
    """Parse a STIG_CLUSTER_LOOP line into a dict with derived utilisation and split."""
    tok = line.split()
    assert tok and tok[0] == PREFIX, line
    p = {}
    for kv in tok[1:]:
        k, v = kv.split("=", 1)
        p[k] = int(v) if k in INT_KEYS else float(v)
    p["utilisation"] = p["busy"] / (p["wall"] * p["n_thread"]) if p["wall"] > 0 else 0.0
    dt = p["dom_total"]
    p["dom_hermite_frac"] = p["dom_hermite"] / dt if dt > 0 else 0.0
    p["dom_ar_frac"] = p["dom_ar"] / dt if dt > 0 else 0.0
    return p


def find_profile_line(text):
    lines = [ln for ln in text.splitlines() if ln.startswith(PREFIX + " ")]
    assert len(lines) == 1, f"expected one {PREFIX} line, got {len(lines)}"
    return lines[0]


def cmd_run(a):
    os.makedirs(a.out, exist_ok=True)
    k = len(glob.glob(os.path.join(a.out, f"{a.tag}.run*.json")))
    rundir = os.path.join(a.out, f"{a.tag}.run{k}")
    os.makedirs(rundir, exist_ok=True)
    # -u 0: Henon units (G = 1); -b 0: no primordial binaries; -o t_end: one output/profile
    # print at the end; -w 0: no files written (pure timing run).
    long_opt = ["--long", os.path.abspath(a.long)] if a.long else []   # ticket with a Long-run: line
    cmd = [RUN_SH] + long_opt + ["--", "env", "OMP_STACKSIZE=128M", os.path.abspath(a.petar),
           "-u", "0", "-b", "0", "-t", str(a.t_end), "-o", str(a.t_end),
           "-w", "0"] + a.extra + [os.path.abspath(a.input)]   # options must precede the input file
    t0 = time.time()
    with open(os.path.join(rundir, "stdout"), "w") as fo, open(os.path.join(rundir, "stderr"), "w") as fe:
        rc = subprocess.run(cmd, cwd=rundir, stdout=fo, stderr=fe).returncode
    elapsed = time.time() - t0
    err = open(os.path.join(rundir, "stderr")).read()
    if rc != 0:
        print(err[-2000:], file=sys.stderr)
        raise SystemExit(f"petar run failed rc={rc} (see {rundir})")
    p = parse_profile_line(find_profile_line(err))
    p.update(tag=a.tag, run=k, process_wall=elapsed, input=os.path.abspath(a.input), t_end=a.t_end)
    with open(os.path.join(a.out, f"{a.tag}.run{k}.json"), "w") as f:
        json.dump(p, f, indent=1)
    print(json.dumps(p))


def summarise(values):
    med = statistics.median(values)
    return med, min(values), max(values)


def cmd_report(a):
    rows = {}
    for d in a.dirs:
        for fn in sorted(glob.glob(os.path.join(d, "*.run*.json"))):
            p = json.load(open(fn))
            rows.setdefault(p["tag"], []).append(p)
    keys = [("hard_wall", "hard-step wall [s]", "{:.2f}"),
            ("wall", "cluster-loop wall [s]", "{:.2f}"),
            ("utilisation", "cluster-loop utilisation", "{:.3f}"),
            ("dom_hermite_frac", "dominant: Hermite-step fraction", "{:.3f}"),
            ("dom_ar_frac", "dominant: AR fraction", "{:.3f}"),
            ("dom_steps", "dominant-cluster steps", "{:.0f}"),
            ("dom_nptcl_max", "dominant: max particles", "{:.0f}"),
            ("process_wall", "process wall [s]", "{:.1f}")]
    print("| metric | " + " | ".join(f"{t} (median [min, max], n={len(r)})" for t, r in rows.items()) + " |")
    print("| --- | " + " | ".join("---" for _ in rows) + " |")
    for k, name, fmt in keys:
        cells = []
        for r in rows.values():
            med, lo, hi = summarise([p[k] for p in r])
            cells.append(f"{fmt.format(med)} [{fmt.format(lo)}, {fmt.format(hi)}]")
        print(f"| {name} | " + " | ".join(cells) + " |")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--petar", required=True)
    r.add_argument("--input", required=True)
    r.add_argument("--t-end", type=float, required=True)
    r.add_argument("--out", required=True)
    r.add_argument("--tag", default="imbh")
    r.add_argument("--long", default=None, help="ticket path passed to run.sh --long (needs its Long-run: line)")
    r.add_argument("extra", nargs="*", help="extra petar options (after --)")
    rp = sub.add_parser("report")
    rp.add_argument("dirs", nargs="+")
    a = ap.parse_args(argv)
    return cmd_run(a) if a.cmd == "run" else cmd_report(a)


if __name__ == "__main__":
    sys.exit(main())
