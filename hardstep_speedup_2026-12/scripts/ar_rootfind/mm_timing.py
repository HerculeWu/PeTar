#!/usr/bin/env python3
"""Multi-member test (2026-12-04): saved-cluster timing, median of the rounds in .build/tsmm/timing<r>.log
(run_mm.sh timing <r>). usage (workspace root): python3 PeTar/test/stig/ar_rootfind/mm_timing.py"""
import re, glob, statistics as st, collections
d = collections.defaultdict(list)
for f in sorted(glob.glob('.build/tsmm/timing[0-9].log')):
    for l in open(f):
        m = re.search(r'set=(\S+) build=(\S+) dumps \d+ wall ([\d.]+) ar ([\d.]+) .* ar_steps (\d+)', l)
        if m: d[(m.group(1), m.group(2))].append((float(m.group(3)), float(m.group(4)), int(m.group(5))))
NAME = {"off": "macro off", "on": "on, SDAR working tree (a)", "mm0": "(a), diag. copy", "mm1": "(b), diag. copy",
        "mm2": "(c), diag. copy", "final": "consolidated = (b)"}
SET = {"tradeoff_dump_all": "benchmark (1280)", "dump_d.run0": "old (576)", "dump_p100.run0": "p100 (576)"}
print("| dump set | build | rounds | hard wall [s] median [min, max] | vs off | AR time [s] | vs off | AR steps |")
print("| --- | --- | --- | --- | --- | --- | --- | --- |")
for s in SET:
    w0 = st.median(x[0] for x in d[(s, "off")]); a0 = st.median(x[1] for x in d[(s, "off")])
    for b in NAME:
        v = d[(s, b)]
        if not v: continue
        w = [x[0] for x in v]; a = [x[1] for x in v]
        print(f"| {SET[s]} | {NAME[b]} | {len(v)} | {st.median(w):.3f} [{min(w):.3f}, {max(w):.3f}] | {st.median(w)/w0:.3f} | {st.median(a):.3f} | {st.median(a)/a0:.3f} | {v[0][2]:,} |")
