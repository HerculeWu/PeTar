#!/usr/bin/env python3
"""Hermite neighbour force tests (2026-12-04): tables from .build/hnb (run_hnb.sh rounds r1..r5, accuracy runs).
usage (workspace root): python3 PeTar/test/stig/hermite_nb/hnb_report.py [timing|bitwise|accuracy]..."""
import glob, os, sys, random, statistics as st, filecmp, struct, math

B = '.build/hnb'
SETS = ['benchmark', 'old', 'p100']
VARS = ['base', 'A', 'E', 'AE', 'C', 'CA', 'CE', 'CAE', 'B', 'BE']
ROUNDS = ['r1', 'r2', 'r3', 'r4', 'r5']


def parse(f):
    d = {}
    for l in open(f):
        w = l.split()
        if not w: continue
        if w[0] == 'HB_WALL':
            d['wall'] = float(w[5]); d['hz'] = float(w[7])
        elif w[0] == 'HBP' and w[2] == 'total':
            d['total'] = int(w[3])
        elif w[0] == 'HBP' and w[2] == 'cat':
            d[w[3]] = int(w[4])
    return d


def boot_ratio(a, b, n=10000, seed=1):
    """ratio median(b)/median(a); rounds resampled independently"""
    rnd = random.Random(seed); r = []
    for _ in range(n):
        r.append(st.median(rnd.choices(b, k=len(b))) / st.median(rnd.choices(a, k=len(a))))
    r.sort()
    return r[int(0.025 * n)], r[int(0.975 * n) - 1]


def timing():
    print('## Timing (one thread, secant on; medians of 5 interleaved rounds; ratio vs base with bootstrap 95 % CI)\n')
    for s in SETS:
        print(f'### {s}\n')
        print('| version | hard wall [s] [min, max] | / base [95 % CI] | block 2 [s] (timers build) | block 2 / base [95 % CI] | block 1 [s] |')
        print('| --- | --- | --- | --- | --- | --- |')
        base = [parse(f'{B}/log/{r}_{s}_base.err')['wall'] for r in ROUNDS]
        bb = [parse(f'{B}/log/{r}_{s}_base.bd.err') for r in ROUNDS]
        b2 = [d['nbf'] / d['hz'] for d in bb]
        for v in VARS:
            w = [parse(f'{B}/log/{r}_{s}_{v}.err')['wall'] for r in ROUNDS]
            dd = [parse(f'{B}/log/{r}_{s}_{v}.bd.err') for r in ROUNDS]
            n2 = [d['nbf'] / d['hz'] for d in dd]
            n1 = [d['herm'] / d['hz'] for d in dd]
            lo, hi = boot_ratio(base, w)
            lo2, hi2 = boot_ratio(b2, n2)
            print(f'| {v} | {st.median(w):.3f} [{min(w):.3f}, {max(w):.3f}] | {st.median(w)/st.median(base):.3f} [{lo:.3f}, {hi:.3f}] '
                  f'| {st.median(n2):.3f} | {st.median(n2)/st.median(b2):.3f} [{lo2:.3f}, {hi2:.3f}] | {st.median(n1):.3f} |')
        print()


def bitwise():
    print('## Bitwise check (final states of every cluster vs base of the same round)\n')
    print('| version | ' + ' | '.join(SETS) + ' |')
    print('| --- |' + ' --- |' * len(SETS))
    for v in VARS + [x + '.bd' for x in VARS]:
        row = []
        for s in SETS:
            nd = nt = 0
            for r in ROUNDS:
                for f in glob.glob(f'{B}/out/{r}/{s}_base/*.state'):
                    nt += 1
                    g = f'{B}/out/{r}/{s}_{v}/{os.path.basename(f)}'
                    if not os.path.exists(g) or not filecmp.cmp(f, g, shallow=False): nd += 1
            row.append(f'{nd} / {nt}')
        print(f'| {v} | ' + ' | '.join(row) + ' |')
    print()


def states(f):
    data = open(f, 'rb').read()
    return [struct.unpack_from('q7d', data, 64 * k) for k in range(len(data) // 64)]


def qtile(a, q):
    a = sorted(a); return a[min(len(a) - 1, int(q * len(a)))]


def boot_q(a, b, q, n=2000, seed=2):
    """ratio quantile_q(b)/quantile_q(a); clusters resampled (paired)"""
    rnd = random.Random(seed); r = []; idx = list(range(len(a)))
    for _ in range(n):
        k = rnd.choices(idx, k=len(idx))
        qa = qtile([a[i] for i in k], q); qb = qtile([b[i] for i in k], q)
        r.append(qb / qa if qa > 0 else float('nan'))
    r.sort()
    return r[int(0.025 * n)], r[int(0.975 * n) - 1]


def dstate(fa, fb):
    """max over particles of |dx| / r_rms and |dv| / v_rms (r_rms, v_rms about the cluster mean of a)"""
    a, b = states(fa), states(fb)
    n = len(a)
    cx = [sum(p[2 + d] for p in a) / n for d in range(3)]
    cv = [sum(p[5 + d] for p in a) / n for d in range(3)]
    rr = math.sqrt(sum(sum((p[2 + d] - cx[d]) ** 2 for d in range(3)) for p in a) / n) or 1.0
    vr = math.sqrt(sum(sum((p[5 + d] - cv[d]) ** 2 for d in range(3)) for p in a) / n) or 1.0
    dx = max(math.sqrt(sum((p[2 + d] - q[2 + d]) ** 2 for d in range(3))) for p, q in zip(a, b)) / rr
    dv = max(math.sqrt(sum((p[5 + d] - q[5 + d]) ** 2 for d in range(3))) for p, q in zip(a, b)) / vr
    return dx, dv


def accuracy(vs=('B', 'BS'), rnd='acc'):
    print('## Accuracy (energy error per cluster: |dE| / |E_pot| of the hard step, dE = HardIntegrator energy.de)\n')
    print('| set | version | 50 % | 50 % / base [95 % CI] | 99 % | 99 % / base [95 % CI] | max |')
    print('| --- | --- | --- | --- | --- | --- | --- |')
    for s in SETS:
        def load(v):
            return {l.split()[1]: abs(float(l.split()[5])) / abs(float(l.split()[7])) for l in open(f'{B}/log/{rnd}_{s}_{v}.txt')}
        e0 = load('base'); names = sorted(e0)
        a = [e0[k] for k in names]
        print(f'| {s} | base | {qtile(a, .5):.3e} | | {qtile(a, .99):.3e} | | {max(a):.3e} |')
        for v in vs:
            e = load(v); b = [e[k] for k in names]
            l5, h5 = boot_q(a, b, .5); l9, h9 = boot_q(a, b, .99)
            print(f'| {s} | {v} | {qtile(b, .5):.3e} | {qtile(b, .5)/qtile(a, .5):.3f} [{l5:.3f}, {h5:.3f}] | {qtile(b, .99):.3e} '
                  f'| {qtile(b, .99)/qtile(a, .99):.3f} [{l9:.3f}, {h9:.3f}] | {max(b):.3e} |')
    print('\n## Final-state difference vs base (per cluster: max over particles |dx| / r_rms, |dv| / v_rms)\n')
    print('| set | version | clusters equal | dx 50 % | dx 90 % | dx 99 % | dx max | dv 50 % | dv 99 % | dv max |')
    print('| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |')
    for s in SETS:
        files = sorted(glob.glob(f'{B}/out/{rnd}/{s}_base/*.state'))
        for v in vs:
            dx, dv = [], []; eq = 0
            for f in files:
                g = f'{B}/out/{rnd}/{s}_{v}/{os.path.basename(f)}'
                x, y = dstate(f, g); dx.append(x); dv.append(y); eq += (x == 0 and y == 0)
            print(f'| {s} | {v} | {eq} / {len(files)} | {qtile(dx, .5):.2e} | {qtile(dx, .9):.2e} | {qtile(dx, .99):.2e} | {max(dx):.2e} '
                  f'| {qtile(dv, .5):.2e} | {qtile(dv, .99):.2e} | {max(dv):.2e} |')
    print()


if __name__ == '__main__':
    parts = sys.argv[1:] or ['timing', 'bitwise', 'accuracy']
    for p in parts: globals()[p]()
