#!/usr/bin/env python3
"""Hard-step time breakdown (2026-12-04): tables from .build/hbd/log (run_hb.sh round 1..5, exact).
usage (workspace root): python3 PeTar/test/stig/hard_breakdown/hb_report.py"""
import glob, os, re, random, statistics as st, filecmp

B = '.build/hbd'
SETS = ['benchmark', 'old', 'p100']
SETN = {'benchmark': 'benchmark (1280 clusters)', 'old': 'old (576)', 'p100': 'p100 (576)'}
CATS = ['other', 'herm', 'nbf', 'ar_int', 'ar_pert', 'ar_sdpert', 'ar_rest', 'grp', 'energy']
# report rows: (label, categories, indent)
ROWS = [('1. Hermite integration (predict, correct, step size, scheduling)', ['herm'], 0),
        ('2. Hermite neighbour forces', ['nbf'], 0),
        ('in the Hermite step', ['nbf@herm'], 1),
        ('for new or changed groups (initialisation)', ['nbf@grp'], 1),
        ('3. AR total', ['ar_int', 'ar_pert', 'ar_sdpert', 'ar_rest'], 0),
        ('3a. AR internal force', ['ar_int'], 1),
        ('3b. AR perturber force (incl. perturber prediction)', ['ar_pert', 'ar_sdpert'], 1),
        ('calcAccPert', ['ar_pert'], 2),
        ('slow-down perturbation (calcSlowDownPert)', ['ar_sdpert'], 2),
        ('3c. AR rest (integrator, step control, end-time root finding, slow-down)', ['ar_rest'], 1),
        ('4. Group creation and splitting', ['grp'], 0),
        ('5. Other', ['other', 'energy'], 0),
        ('energy check (HARD_CHECK_ENERGY)', ['energy'], 1),
        ('total', CATS, 0)]


def parse(f):
    d = {}
    for l in open(f):
        w = l.split()
        if w[0] == 'HB_WALL':
            d['wall'] = float(w[5]); d['hz'] = float(w[7]); d['ar_steps'] = int(w[9]); d['h_steps'] = int(w[11])
        elif w[0] == 'HBP' and w[2] == 'total':
            for k in range(2, len(w) - 1, 2): d[w[k]] = int(w[k + 1])
        elif w[0] == 'HBP' and w[2] == 'sampled':
            d['smp_n'] = int(w[4]) + int(w[5]); d['smp_k'] = int(w[7]) + int(w[8]); d['smp_cyc'] = int(w[10]) + int(w[11]); d['floor'] = int(w[13])
        elif w[0] == 'HBP' and w[2] == 'cat':
            c = w[3]; d[c] = int(w[4]); d['calls_' + c] = int(w[6])
            for kv in w[8:]:
                k, v = kv.split('='); d[c + '@' + k] = int(v)
    return d


def load(build):
    out = {}
    for s in SETS:
        out[s] = [parse(f) for f in sorted(glob.glob(f'{B}/log/r[1-9]_{s}_{build}.err'))]
    return out


def secs(d, cats):
    return sum(d.get(c, 0) for c in cats) / d['hz']


def boot_ratio(a, b, n=10000, seed=1):
    rnd = random.Random(seed); r = []
    for _ in range(n):
        r.append(st.median(rnd.choices(b, k=len(b))) / st.median(rnd.choices(a, k=len(a))))
    r.sort()
    return r[int(0.025 * n)], r[int(0.975 * n) - 1]


bd = {'off': load('off.bd'), 'on': load('on.bd')}
nobd = {'off': load('off.nobd'), 'on': load('on.nobd')}

print('## Breakdown per dump set\n')
for s in SETS:
    nr = len(bd['off'][s])
    print(f'### {SETN[s]}\n')
    print(f'Median of {nr} rounds; share = median / sum of the block medians (1-5). ratio = on / off with bootstrap 95 % CI.\n')
    print('| block | off [s] | off share | on [s] | on share | on / off [95 % CI] |')
    print('| --- | --- | --- | --- | --- | --- |')
    tot = {m: sum(st.median(secs(d, [c]) for d in bd[m][s]) for c in CATS) for m in ('off', 'on')}
    for lab, cats, ind in ROWS:
        v = {m: [secs(d, cats) for d in bd[m][s]] for m in ('off', 'on')}
        med = {m: st.median(v[m]) for m in v}
        lo, hi = boot_ratio(v['off'], v['on']) if med['off'] > 0 else (float('nan'), float('nan'))
        name = ('&nbsp;&nbsp;' * 2 * ind) + lab
        if lab == 'total': name = '**total (timed region)**'
        sh = {m: 100 * med[m] / tot[m] for m in med}
        print(f"| {name} | {med['off']:.3f} | {sh['off']:.1f} % | {med['on']:.3f} | {sh['on']:.1f} % | {med['on']/med['off']:.3f} [{lo:.3f}, {hi:.3f}] |")
    d0 = bd['off'][s][0]; d1 = bd['on'][s][0]
    print(f"\nCounts (off / on): AR steps {d0['ar_steps']:,} / {d1['ar_steps']:,}; Hermite steps (single + group) {d0['h_steps']:,} / {d1['h_steps']:,}; "
          f"pair-force calls {d0['pairs']:,} / {d1['pairs']:,}; force phases {d0['phases']:,} / {d1['phases']:,}; "
          f"AR internal-force calls {d0['calls_ar_int']:,} / {d1['calls_ar_int']:,}; calcAccPert calls {d0['calls_ar_pert']:,} / {d1['calls_ar_pert']:,}; "
          f"slow-down perturbation calls {d0['calls_ar_sdpert']:,} / {d1['calls_ar_sdpert']:,}.")
    ctx = {m: {k: st.median(secs(d, [f'{c}@grp' for c in ('ar_int', 'ar_pert', 'ar_sdpert')]) for d in bd[m][s]) for k in [0]} for m in bd}
    print(f"AR force time spent inside group initialisation (counted in block 3, context grp): off {ctx['off'][0]:.4f} s, on {ctx['on'][0]:.4f} s.")
    for m in ('off', 'on'):
        up = st.median(((d['smp_n'] - d['smp_k']) * d['floor'] + d['ar_int']) / d['hz'] for d in bd[m][s])
        mc = st.median(d['smp_cyc'] / d['smp_k'] for d in bd[m][s]); fl = st.median(d['floor'] for d in bd[m][s])
        print(f"AR internal force, secant {m}: {bd[m][s][0]['smp_n']:,} calls, every 16th timed: {mc:.1f} cycles per timed call, rdtsc floor {fl} cycles; "
              f"upper bound without the floor subtraction {up:.3f} s.")
    tails = [d['tail_est'] / d['nbf'] for d in bd['off'][s]]
    print(f"Estimated part of block 2 (force tail of the last i particle per phase, see method): {100*st.median(tails):.1f} % of block 2 (off); "
          f"capped phases {d0['capped']:,} of {d0['phases']:,}.\n")

print('## Timer overhead (hard wall, breakdown on vs off)\n')
print('| dump set | secant | wall, timers off [s] | wall, timers on [s] | on / off [95 % CI] | overhead |')
print('| --- | --- | --- | --- | --- | --- |')
for s in SETS:
    for m in ('off', 'on'):
        a = [d['wall'] for d in nobd[m][s]]; b = [d['wall'] for d in bd[m][s]]
        lo, hi = boot_ratio(a, b)
        r = st.median(b) / st.median(a)
        print(f'| {SETN[s]} | {m} | {st.median(a):.3f} [{min(a):.3f}, {max(a):.3f}] | {st.median(b):.3f} [{min(b):.3f}, {max(b):.3f}] | {r:.4f} [{lo:.4f}, {hi:.4f}] | {100*(r-1):+.2f} % |')

print('\n## Consistency: timed-region cycles vs steady_clock wall (timers on)\n')
for s in SETS:
    for m in ('off', 'on'):
        x = [d['total'] / d['hz'] / d['wall'] for d in bd[m][s]]
        print(f'- {s} secant {m}: sum of categories / wall = {min(x):.4f} .. {max(x):.4f}')

print('\n## Bitwise check of the final states\n')
for s in SETS:
    for m in ('off', 'on'):
        dirs = sorted(glob.glob(f'{B}/out/r[1-9]/{s}_{m}.bd')) + sorted(glob.glob(f'{B}/out/r[1-9]/{s}_{m}.nobd'))
        ref = f'{B}/out/r1/{s}_{m}.nobd'
        files = sorted(os.listdir(ref))
        bad = 0
        for dd in dirs:
            if dd == ref: continue
            m_, mis, err = filecmp.cmpfiles(ref, dd, files, shallow=False)
            bad += len(mis) + len(err)
        print(f'- {s} secant {m}: {len(files)} state files x {len(dirs)} runs (timers on and off, all rounds) vs r1 timers off: {bad} differ')

ex = {s: parse(f'{B}/log/rx_{s}_off.exact.err') for s in SETS if os.path.exists(f'{B}/log/rx_{s}_off.exact.err')}
if ex:
    print('\n## Validation of the force-tail estimate (build off.exact: rdtsc at every pair)\n')
    print('| dump set | block 2 [s] | tail estimated [s] | tail exact [s] | est / exact | (est - exact) / block 2 |')
    print('| --- | --- | --- | --- | --- | --- |')
    for s, d in ex.items():
        hz = d['hz']
        print(f"| {SETN[s]} | {d['nbf']/hz:.3f} | {d['tail_est']/hz:.4f} | {d['tail_exact']/hz:.4f} | {d['tail_est']/d['tail_exact']:.3f} | {100*(d['tail_est']-d['tail_exact'])/d['nbf']:+.2f} % |")
