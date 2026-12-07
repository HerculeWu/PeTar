#!/usr/bin/env python3
"""Combined patch (2026-12-05): tables from .build/comb (run_replay.sh rounds acc, r1..r5).
   python3 PeTar/test/stig/combined/comb_report.py [timing] [bitwise] [accuracy]      (workspace root)
timing:   hard wall median [min, max] of rounds r1..r5, ratio of medians vs ORIG with bootstrap 95 % CI (rounds resampled
          independently, hermite_nb/hnb_report.boot_ratio), AR steps.
bitwise:  OFF vs ORIG (round acc), and each variant's rounds against round r1 (run-to-run).
accuracy: per-cluster |dE| / |E_pot| quantiles (clusters resampled, paired) and final-state difference vs ORIG
          (max over particles |dx| / r_rms, |dv| / v_rms). ALL and ORIG from round acc, SEC and HNB from round r1."""
import filecmp, glob, os, re, statistics as st, sys
W = os.path.abspath(os.path.join(os.path.dirname(__file__), '../../../..'))
sys.path.insert(0, os.path.join(W, 'PeTar/test/stig/hermite_nb'))
import hnb_report as H

B = os.path.join(W, '.build/comb')
SETS = ['benchmark', 'old', 'p100']
VARS = ['ORIG', 'SEC', 'HNB', 'ALL']
ROUNDS = ['r1', 'r2', 'r3', 'r4', 'r5']


def parse(fn):
    m = re.search(r'HB_WALL \S+ dumps (\d+) wall ([\d.]+) tsc_hz \S+ ar_steps (\d+) hermite_steps (\d+)', open(fn).read())
    return {'n': int(m.group(1)), 'wall': float(m.group(2)), 'ar': int(m.group(3)), 'h': int(m.group(4))}


def timing():
    print('## Timing: hard step of all clusters of a set, one thread, 5 interleaved rounds\n')
    print('| set | version | hard wall [s] median [min, max] | / ORIG [95 % CI] | speed-up | AR steps | Hermite steps |')
    print('| --- | --- | --- | --- | --- | --- | --- |')
    for s in SETS:
        R = {v: [parse(f'{B}/log/{r}_{s}_{v}.err') for r in ROUNDS] for v in VARS}
        bw = [d['wall'] for d in R['ORIG']]
        for v in VARS:
            w = [d['wall'] for d in R[v]]
            lo, hi = H.boot_ratio(bw, w)
            q = st.median(w) / st.median(bw)
            ci = '1' if v == 'ORIG' else f'{q:.3f} [{lo:.3f}, {hi:.3f}]'
            print(f'| {s} | {v} | {st.median(w):.3f} [{min(w):.3f}, {max(w):.3f}] | {ci} | {1/q:.2f}x | {R[v][0]["ar"]:,} | {R[v][0]["h"]:,} |')
    print()


def cmpdirs(a, b):
    fa = sorted(glob.glob(f'{a}/*.state'))
    return sum(1 for f in fa if not filecmp.cmp(f, f'{b}/{os.path.basename(f)}', shallow=False)), len(fa)


def bitwise():
    print('## Bitwise (final states: differing clusters / clusters)\n')
    print('| pair | ' + ' | '.join(SETS) + ' |')
    print('| --- |' + ' --- |' * len(SETS))
    row = [cmpdirs(f'{B}/out/acc/{s}_OFF', f'{B}/out/acc/{s}_ORIG') for s in SETS]
    print('| OFF vs ORIG (round acc) | ' + ' | '.join(f'{a} / {b}' for a, b in row) + ' |')
    # per-cluster dE, dE_SD, E_pot lines (field 4 = the cluster's wall time, left out)
    key = lambda x: [w for k, w in enumerate(x.split()) if k != 4]
    row = []
    for s in SETS:
        a = [l for l in open(f'{B}/log/acc_{s}_OFF.txt') if l.strip()]; b = [l for l in open(f'{B}/log/acc_{s}_ORIG.txt') if l.strip()]
        row.append(f'{sum(1 for x, y in zip(a, b) if key(x) != key(y)) + abs(len(a) - len(b))} / {len(a)}')
    print('| OFF vs ORIG, per-cluster dE, dE_SD, E_pot | ' + ' | '.join(row) + ' |')
    for v in VARS:
        rr = ['acc'] + ROUNDS[1:] if v == 'ALL' else ROUNDS[1:]
        row = []
        for s in SETS:
            nd = nt = 0
            for r in rr:
                a, b = cmpdirs(f'{B}/out/{r}/{s}_{v}', f'{B}/out/r1/{s}_{v}'); nd += a; nt += b
            row.append(f'{nd} / {nt}')
        print(f'| {v}: rounds {",".join(rr)} vs r1 | ' + ' | '.join(row) + ' |')
    row = [cmpdirs(f'{B}/out/r1/{s}_ALL', f'{B}/out/r1/{s}_ORIG') for s in SETS]
    print('| ALL vs ORIG (r1) | ' + ' | '.join(f'{a} / {b}' for a, b in row) + ' |')
    print()


def dE(rnd, s, v):
    d = {}
    for l in open(f'{B}/log/{rnd}_{s}_{v}.txt'):
        w = l.split()
        if w: d[w[1]] = abs(float(w[5])) / abs(float(w[7]))
    return d


def accuracy():
    src = {'ORIG': 'acc', 'ALL': 'acc', 'SEC': 'r1', 'HNB': 'r1'}
    print('## Energy error per cluster: |dE| / |E_pot| of the hard step (dE = HardIntegrator energy.de)\n')
    print('Ratio vs ORIG with bootstrap 95 % CI (clusters resampled, paired, 2000 draws).\n')
    print('| set | version | 50 % | 50 % / ORIG [95 % CI] | 99 % | 99 % / ORIG [95 % CI] | max |')
    print('| --- | --- | --- | --- | --- | --- | --- |')
    for s in SETS:
        e0 = dE('acc', s, 'ORIG'); names = sorted(e0); a = [e0[k] for k in names]
        print(f'| {s} | ORIG | {H.qtile(a, .5):.3e} | | {H.qtile(a, .99):.3e} | | {max(a):.3e} |')
        for v in ['SEC', 'HNB', 'ALL']:
            e = dE(src[v], s, v); b = [e[k] for k in names]
            l5, h5 = H.boot_q(a, b, .5); l9, h9 = H.boot_q(a, b, .99)
            print(f'| {s} | {v} | {H.qtile(b, .5):.3e} | {H.qtile(b, .5)/H.qtile(a, .5):.3f} [{l5:.3f}, {h5:.3f}] | {H.qtile(b, .99):.3e} '
                  f'| {H.qtile(b, .99)/H.qtile(a, .99):.3f} [{l9:.3f}, {h9:.3f}] | {max(b):.3e} |')
    print('\n## Final-state difference vs ORIG (per cluster: max over particles |dx| / r_rms, |dv| / v_rms)\n')
    print('| set | version | clusters equal | dx 50 % | dx 90 % | dx 99 % | dx max | dv 50 % | dv 99 % | dv max |')
    print('| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |')
    for s in SETS:
        files = sorted(glob.glob(f'{B}/out/acc/{s}_ORIG/*.state'))
        for v in ['SEC', 'HNB', 'ALL']:
            dx, dv = [], []; eq = 0
            for f in files:
                x, y = H.dstate(f, f'{B}/out/{src[v]}/{s}_{v}/{os.path.basename(f)}'); dx.append(x); dv.append(y); eq += (x == 0 and y == 0)
            print(f'| {s} | {v} | {eq} / {len(files)} | {H.qtile(dx, .5):.2e} | {H.qtile(dx, .9):.2e} | {H.qtile(dx, .99):.2e} | {max(dx):.2e} '
                  f'| {H.qtile(dv, .5):.2e} | {H.qtile(dv, .99):.2e} | {max(dv):.2e} |')
    print()


if __name__ == '__main__':
    for p in sys.argv[1:] or ['timing', 'bitwise', 'accuracy']:
        globals()[p]()
