#!/usr/bin/env python3
"""4c slowdown diagnosis (2026-12-06): one line per run directory (.build/val/pilot/<run>) with the PeTar process time,
the cluster-loop profile (STIG_CLUSTER_LOOP: loop wall, busy, utilisation = busy / (wall n_thread), dominant-cluster
time and its Hermite / AR split), the work counts from PeTar's per-output profile ("Number per step": AR steps and
Hermite steps per tree step, averaged over the outputs; times the tree steps of each output interval = totals), and
the cost per unit of work of the dominant cluster (us per Hermite step, us per AR step; these attribute all Hermite / AR
steps to the dominant cluster, which holds most of them)."""
import os, re, sys

def run(d):
    o = {"run": os.path.basename(d.rstrip("/"))}
    t = open(os.path.join(d, "time.txt")).read().split()
    o["inner"] = float(t[5]) if len(t) > 5 and t[5] != "none" else float("nan")
    err = open(os.path.join(d, "stderr"), errors="replace").read()
    m = re.search(r"STIG_CLUSTER_LOOP (.*)", err)
    if m:
        kv = dict(x.split("=") for x in m.group(1).split())
        for k in ("n_thread", "wall", "busy", "dom_total", "dom_hermite", "dom_ar", "dom_nptcl_max"): o[k] = float(kv[k])
        o["util"] = o["busy"] / (o["wall"] * o["n_thread"])
        o["dom_frac"] = o["dom_total"] / o["wall"]
    lines = open(os.path.join(d, "stdout"), errors="replace").read().splitlines()
    ar = h4 = 0.0; nstep_prev = 0; step = None
    for i, l in enumerate(lines):
        if l.startswith("Tree step number:"): step = int(l.split()[-1])
        if l.startswith("**** Number per step"):
            v = lines[i + 2].split()
            n = step if step is not None else 0
            ar += float(v[6]) * n; h4 += float(v[10]) * n
    o["AR_steps"] = ar; o["H4_steps"] = h4
    if "dom_ar" in o and ar > 0: o["us_per_AR"] = 1e6 * o["dom_ar"] / ar
    if "dom_hermite" in o and h4 > 0: o["us_per_H4"] = 1e6 * o["dom_hermite"] / h4
    return o

if __name__ == "__main__":
    keys = ["run", "inner", "n_thread", "wall", "util", "dom_frac", "dom_total", "dom_hermite", "dom_ar", "AR_steps", "H4_steps", "us_per_H4", "us_per_AR", "dom_nptcl_max"]
    print("| " + " | ".join(keys) + " |"); print("|" + " --- |" * len(keys))
    for d in sys.argv[1:]:
        o = run(d)
        print("| " + " | ".join(("%.4g" % o[k]) if isinstance(o.get(k), float) else str(o.get(k, "")) for k in keys) + " |")
