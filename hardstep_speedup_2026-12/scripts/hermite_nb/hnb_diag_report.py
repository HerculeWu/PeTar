#!/usr/bin/env python3
"""Hermite neighbour force diagnosis (2026-12-05): tables from the replay logs of run_diag.sh (.build/hnbd/log).
   python3 PeTar/test/stig/hermite_nb/hnb_diag_report.py [round prefix, default r] [set ...]
Per variant: median over rounds of hard wall, predictAll (LT) and calcAccJerkNBList (LT) times, ratio of medians vs
base of the same rounds, tsc cycles per list entry of calcAccJerkNBList and per predicted single of predictAll."""
import glob, os, re, statistics as st, sys

W = os.path.abspath(os.path.join(os.path.dirname(__file__), '../../../..'))
L = os.path.join(W, '.build/hnbd/log')
pre = sys.argv[1] if len(sys.argv) > 1 else 'r'
sets = sys.argv[2:] or ['benchmark', 'old', 'p100']


def parse(fn):
    t = open(fn).read()
    m = re.search(r'HB_WALL \S+ dumps \d+ wall ([\d.]+) tsc_hz ([\d.e+]+)', t)
    if not m:
        return None
    d = {'wall': float(m.group(1)), 'hz': float(m.group(2))}
    m = re.search(r'HNB_LT (.*)', t)
    if m:
        f = m.group(1).split()
        d.update({f[i]: float(f[i + 1]) for i in range(0, len(f), 2)})
    return d


for s in sets:
    runs = {}
    for fn in glob.glob(os.path.join(L, f'{pre}[0-9]*_{s}_*.err')):
        b = os.path.basename(fn)[:-4]
        rnd, v = b.split('_')[0], b[len(b.split('_')[0]) + len(s) + 2:]
        d = parse(fn)
        if d:
            runs.setdefault(v, {})[rnd] = d
    if 'base' not in runs:
        continue
    print(f'\n### {s} (rounds {pre}*: {len(runs["base"])})\n')
    print('| variant | n | hard wall [s] | / base | predictAll [s] | NBList [s] | NBList / base | cyc / list entry | predict cyc / single |')
    print('| --- | --- | --- | --- | --- | --- | --- | --- | --- |')
    b = runs['base']
    order = sorted(runs, key=lambda v: (v != 'base', v))
    for v in order:
        R = runs[v]
        rr = sorted(set(R) & set(b))
        if not rr:
            continue
        hz = R[rr[0]]['hz']
        wall = st.median(R[r]['wall'] for r in rr)
        wb = st.median(b[r]['wall'] for r in rr)
        line = f'| {v} | {len(rr)} | {wall:.3f} | {wall / wb:.3f} |'
        if 'nblist_cyc' in R[rr[0]]:
            pc = st.median(R[r]['predict_cyc'] for r in rr)
            nc = st.median(R[r]['nblist_cyc'] for r in rr)
            nb = st.median(b[r]['nblist_cyc'] for r in rr)
            je = R[rr[0]]['nblist_jlist']
            ps = R[rr[0]]['predict_singles']
            line += f' {pc / hz:.3f} | {nc / hz:.3f} | {nc / nb:.3f} | {nc / je:.1f} | {pc / ps:.1f} |'
        else:
            line += ' | | | | |'
        print(line)
    r0 = b[sorted(b)[0]]
    if 'nblist_calls' in r0:
        print(f'\ncounts: predictAll calls {r0["predict_calls"]:.0f}, predicted singles {r0["predict_singles"]:.0f}, '
              f'calcAccJerkNBList calls {r0["nblist_calls"]:.0f}, active singles {r0["nblist_act"]:.0f}, '
              f'list entries (active x list) {r0["nblist_jlist"]:.0f}')
