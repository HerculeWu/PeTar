#!/usr/bin/env python3
"""Validation level 2.5 (2026-12-05): 20 real groups (run_l2_groups.sh). Per group: members, steps ORIG / ALL, max |dE/E|
of each build and the ratio ALL / ORIG, members unbound from the rest at the end (ejection), minimum pair separation
(the driver has no radii, so a merger cannot happen; the minimum separation is reported instead), secant calls.
usage: l2_groups_report.py [dir]"""
import sys, re, numpy as np
sys.argv = [sys.argv[0], "pyth"] + sys.argv[1:]
src = open(__file__.replace("l2_groups_report.py", "l2_nbody_report.py")).read().split('{"kozai"')[0]
exec(src)
O = sys.argv[2] if len(sys.argv) > 2 else ".build/val/l2/g20out"
def unbound(p):
    out = []
    for k in range(len(p)):
        rest = [i for i in range(len(p)) if i != k]; m, x, v = cm(p, rest)
        r = p[k, 1:4] - x; w = p[k, 4:7] - v
        out.append(0.5 * (w @ w) - (m + p[k, 0]) / np.linalg.norm(r) > 0)
    return out
def minsep(P):
    return min(min(np.linalg.norm(p[i, 1:4] - p[j, 1:4]) for i in range(len(p)) for j in range(i + 1, len(p))) for p in P)
print("| group | n | steps ORIG / ALL | max abs(dE/E) ORIG | ALL | ratio ALL/ORIG | unbound members at end ORIG / ALL | min pair sep. ORIG / ALL | secant calls (ALL) |")
print("| --- | --- | --- | --- | --- | --- | --- | --- | --- |")
ratios = []; ej = 0
for g in range(20):
    r = {}
    for v in ["ORIG", "ALL"]:
        T, dE, dL, st, P = load(f"{O}/g{g:02d}.{v}.txt")
        r[v] = (st[-1], np.abs(dE).max(), unbound(P[-1]), minsep(P), len(P[-1]))
    sec = re.search(r"secant (\d+)", open(f"{O}/g{g:02d}.ALL.err").read()).group(1)
    ra = r["ALL"][1] / r["ORIG"][1] if r["ORIG"][1] > 0 else float("nan"); ratios.append(ra)
    ej += r["ALL"][2] != r["ORIG"][2]
    print(f"| g{g:02d} | {r['ORIG'][4]} | {r['ORIG'][0]} / {r['ALL'][0]} | {r['ORIG'][1]:.2e} | {r['ALL'][1]:.2e} | {ra:.2f} | {sum(r['ORIG'][2])} / {sum(r['ALL'][2])} | {r['ORIG'][3]:.2e} / {r['ALL'][3]:.2e} | {sec} |")
ratios = np.array(ratios)
print(f"\nenergy error ratio ALL/ORIG: median {np.median(ratios):.2f}, geometric mean {np.exp(np.mean(np.log(ratios))):.2f}, min {ratios.min():.2f}, max {ratios.max():.2f}; groups whose set of unbound members differs: {ej}")

# end-state classes over the three call schedules (seeds 1, 2, 3): B = still one bound system, E<k> = bound pair
# plus k unbound receding members (escape), D = no bound pair (dissolved)
def state(p):
    n = len(p); best = None
    for i in range(n):
        for j in range(i + 1, n):
            a, e, _ = el(p[i, 0], p[j, 0], p[i, 1:4], p[i, 4:7], p[j, 1:4], p[j, 4:7])
            eb = -p[i, 0] * p[j, 0] / (2 * a) if a > 0 else 1
            if eb < 0 and (best is None or eb < best[0]): best = (eb, i, j)
    if best is None: return "D"
    _, i, j = best; core = [i, j]; esc = 0
    changed = True
    while changed:   # attach members bound to the current core
        changed = False
        for k in range(n):
            if k in core: continue
            m, x, v = cm(p, core); r = p[k, 1:4] - x; w = p[k, 4:7] - v
            if 0.5 * (w @ w) - (m + p[k, 0]) / np.linalg.norm(r) < 0: core.append(k); changed = True
    esc = n - len(core)
    return "B" if esc == 0 else f"E{esc}"
print("\n| group | ORIG s1 s2 s3 | ALL s1 s2 s3 |")
print("| --- | --- | --- |")
cnt = {"ORIG": {}, "ALL": {}}
for g in range(20):
    row = {}
    for v in ["ORIG", "ALL"]:
        ss = []
        for d in [O, O + "_s2", O + "_s3"]:
            T, dE, dL, st, P = load(f"{d}/g{g:02d}.{v}.txt"); c = state(P[-1]); ss.append(c); cnt[v][c] = cnt[v].get(c, 0) + 1
        row[v] = " ".join(ss)
    print(f"| g{g:02d} | {row['ORIG']} | {row['ALL']} |")
print(f"\nend states over 60 runs per build: ORIG {dict(sorted(cnt['ORIG'].items()))}, ALL {dict(sorted(cnt['ALL'].items()))}")
