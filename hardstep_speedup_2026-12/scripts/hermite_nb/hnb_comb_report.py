#!/usr/bin/env python3
"""Combined version A + B + C(Q) + E (2026-12-05): tables from .build/hnbd (run_diag.sh rounds c1..c5, acc round).
   python3 PeTar/test/stig/hermite_nb/hnb_comb_report.py [timing] [bitwise] [accuracy] [skip]   (workspace root)
timing: hard wall median [min, max] of the rounds, ratio of medians vs base with bootstrap 95 % CI (rounds resampled
independently, as hnb_report.py), light-timer predictAll / calcAccJerkNBList times and cycles per list entry."""
import glob, os, re, statistics as st, sys, filecmp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hnb_report as H

W = os.path.abspath(os.path.join(os.path.dirname(__file__), '../../../..'))
B = os.path.join(W, '.build/hnbd')
H.B = B
SETS = ['benchmark', 'old', 'p100']
VARS = ['base', 'AE', 'QB', 'XE']
ROUNDS = ['c1', 'c2', 'c3', 'c4', 'c5']


def parse(fn):
    t = open(fn).read()
    m = re.search(r'HB_WALL \S+ dumps \d+ wall ([\d.]+) tsc_hz ([\d.e+]+)', t)
    d = {'wall': float(m.group(1)), 'hz': float(m.group(2))}
    m = re.search(r'HNB_LT (.*)', t)
    f = m.group(1).split()
    d.update({f[i]: float(f[i + 1]) for i in range(0, len(f), 2)})
    return d


def timing(VARS=VARS, ROUNDS=ROUNDS):
    for s in SETS:
        R = {v: [parse(f'{B}/log/{r}_{s}_{v}.err') for r in ROUNDS] for v in VARS}
        bw = [d['wall'] for d in R['base']]
        bn = [d['nblist_cyc'] for d in R['base']]
        print(f'\n### {s}\n')
        print('| version | hard wall [s] [min, max] | / base [95 % CI] | predictAll [s] | NBList [s] | NBList / base [95 % CI] | cycles / list entry | predict cycles / single |')
        print('| --- | --- | --- | --- | --- | --- | --- | --- |')
        for v in VARS:
            w = [d['wall'] for d in R[v]]; n = [d['nblist_cyc'] for d in R[v]]; p = [d['predict_cyc'] for d in R[v]]
            hz = R[v][0]['hz']; je = R[v][0]['nblist_jlist']; ps = R[v][0]['predict_singles']
            lo, hi = H.boot_ratio(bw, w); lo2, hi2 = H.boot_ratio(bn, n)
            print(f'| {v} | {st.median(w):.3f} [{min(w):.3f}, {max(w):.3f}] | {st.median(w)/st.median(bw):.3f} [{lo:.3f}, {hi:.3f}] '
                  f'| {st.median(p)/hz:.3f} | {st.median(n)/hz:.3f} | {st.median(n)/st.median(bn):.3f} [{lo2:.3f}, {hi2:.3f}] '
                  f'| {st.median(n)/je:.1f} | {st.median(p)/ps:.1f} |')
        d = R['base'][0]
        print(f'\ncounts: predictAll calls {d["predict_calls"]:.0f}, predicted singles {d["predict_singles"]:.0f}, '
              f'calcAccJerkNBList calls {d["nblist_calls"]:.0f}, active singles {d["nblist_act"]:.0f}, list entries {d["nblist_jlist"]:.0f}')


def timing_g():
    """rounds g1..g5: base, XE, XEj (XE assembled with -Wa,-mbranches-within-32B-boundaries)"""
    print('\n## Rounds g1..g5 (base, XE, XEj)')
    timing(VARS=['base', 'XE', 'XEj'], ROUNDS=['g1', 'g2', 'g3', 'g4', 'g5'])


def cmpdirs(a, b):
    fa = sorted(glob.glob(f'{a}/*.state'))
    nd = sum(1 for f in fa if not filecmp.cmp(f, f'{b}/{os.path.basename(f)}', shallow=False))
    return nd, len(fa)


def bitwise():
    print('\n## Bitwise (final states, differing clusters / clusters, summed over rounds)\n')
    pairs = [('AE', 'base'), ('XE', 'QB'), ('XE', 'base')]
    print('| pair | ' + ' | '.join(SETS) + ' |')
    print('| --- |' + ' --- |' * len(SETS))
    for x, y in pairs:
        row = []
        for s in SETS:
            nd = nt = 0
            for r in ROUNDS:
                a, b = cmpdirs(f'{B}/out/{r}/{s}_{x}', f'{B}/out/{r}/{s}_{y}'); nd += a; nt += b
            row.append(f'{nd} / {nt}')
        print(f'| {x} vs {y} | ' + ' | '.join(row) + ' |')
    row = []
    for s in SETS:
        a, b = cmpdirs(f'{B}/out/acc/{s}_XE', f'{B}/out/acc/{s}_XSE'); row.append(f'{a} / {b}')
    print('| XE vs XSE (acc round) | ' + ' | '.join(row) + ' |')
    row = []
    for s in SETS:
        a, b = cmpdirs(f'{B}/out/acc/{s}_XE', f'{B}/out/c1/{s}_XE'); row.append(f'{a} / {b}')
    print('| XE acc vs XE c1 | ' + ' | '.join(row) + ' |')
    # per-cluster dE / E_pot lines of the replay output
    row = []
    for s in SETS:
        a = open(f'{B}/log/acc_{s}_XE.txt').read().split('\n'); b = open(f'{B}/log/acc_{s}_XSE.txt').read().split('\n')
        key = lambda x: [w for k, w in enumerate(x.split()) if k != 4]   # field 4 is the cluster's wall time
        row.append(f'{sum(1 for x, y in zip(a, b) if key(x) != key(y))} / {len([x for x in a if x])}')
    print('| dE, dE_SD, E_pot per cluster XE vs XSE | ' + ' | '.join(row) + ' |')


def accuracy():
    print()
    H.SETS = SETS
    H.accuracy(vs=('XE', 'XSE'), rnd='acc')


def skip():
    print('\n## Option A inside the combined build (XKE = XE + counters, round k0)\n')
    print('| set | kernel blocks | blocks with polynomial | blocks skipped | valid lanes | lanes inside r_out | scalar far() calls | far() true |')
    print('| --- | --- | --- | --- | --- | --- | --- | --- |')
    for s in SETS:
        t = open(f'{B}/log/k0_{s}_XKE.err').read()
        f = re.search(r'HNB_QSKIP (.*)', t).group(1).split(); d = {f[i]: int(f[i + 1]) for i in range(0, len(f), 2)}
        print(f'| {s} | {d["blocks"]/1e6:.2f} M | {d["blocks_poly"]/1e6:.2f} M | {1 - d["blocks_poly"]/d["blocks"]:.1%} '
              f'| {d["valid_lanes"]/1e6:.1f} M | {d["inner_lanes"]/d["valid_lanes"]:.1%} | {d["far_calls"]/1e3:.0f} k | {d["far_true"]/d["far_calls"]:.1%} |')


if __name__ == '__main__':
    for p in sys.argv[1:] or ['timing', 'bitwise', 'accuracy', 'skip']:
        globals()[p]()
