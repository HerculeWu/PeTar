#!/usr/bin/env python3
"""Multi-member test of the SDAR secant change (2026-12-04): per-call comparison of the candidates against V0.
Input: records of the diagnostic copy (.build/tsmm/sdar_mm, TS_MM_COMPARE=1). Every compared call ran from the same start
state three times: reference (original logic, ds/16), secant core without fallback B (S), original logic (V0). Each
candidate's result for a call is exactly S's or V0's, so the candidates are built offline:
  (a) as specified: kappa > 0.1 -> V0; else S, and |dE/E_pot| of S > 3.9e-15 -> V0 (cost S + V0)
  (b) as (a) for 2 members; n > 2: kappa > 0.1 -> V0, else S (no fallback B)
  (c) as (a) for 2 members; n > 2: V0
Errors: position = max over member pairs of |dr_ij|/|r_ij| vs the reference (time-aligned); energy = |dE/E_pot| of the call.
Acceptance (as before): ratio of the 50 % and 99 % quantiles to V0 <= 1 or the 95 % bootstrap interval includes 1;
end time hit (|t - t_end| <= 1.1e-16) in 100 % of calls.
usage (workspace root): python3 PeTar/test/stig/ar_rootfind/mm_compare.py cluster | synth"""
import numpy as np, sys, glob, os

O = '.build/tsmm/out'
F = dict(zip("tag n dt kappa gate st_s st_0 st_r tm_s tm_0 tm_r de_s de_0 de_r pe_s pe_0 ve_s ve_0 n_tree".split(), range(19)))
KMAX, EMAX, TERR = 0.1, 3.9e-15, 1.1102230246251565e-16
rng = np.random.default_rng(7)


def load(fn):
    a = np.fromfile(fn).reshape(-1, 19)
    bad = a[:, F['n']] < 0
    return a[~bad], int(bad.sum())


def cand(a, which):
    """per call: use S? (bool), steps"""
    n = a[:, F['n']]; gate = a[:, F['gate']] > 0; post = np.abs(a[:, F['de_s']]) > EMAX
    st_s, st_0 = a[:, F['st_s']], a[:, F['st_0']]
    if which == 'V0':
        return np.zeros(len(a), bool), st_0
    if which == 'S':
        return np.ones(len(a), bool), st_s
    useS_a = ~gate & ~post
    steps_a = np.where(gate, st_0, np.where(post, st_s + st_0, st_s))
    multi = n > 2
    if which == 'a':
        return useS_a, steps_a
    if which == 'b':
        return np.where(multi, ~gate, useS_a), np.where(multi, np.where(gate, st_0, st_s), steps_a)
    if which == 'c':
        return np.where(multi, False, useS_a), np.where(multi, st_0, steps_a)
    raise ValueError(which)


def metrics(a, useS):
    pe = np.where(useS, a[:, F['pe_s']], a[:, F['pe_0']])
    de = np.abs(np.where(useS, a[:, F['de_s']], a[:, F['de_0']]))
    tm = np.abs(np.where(useS, a[:, F['tm_s']], a[:, F['tm_0']]))
    return pe, de, tm


def boot(x, y, q, nb=400):
    i = rng.integers(0, len(x), size=(nb, len(x)))
    with np.errstate(divide='ignore', invalid='ignore'):
        r = np.quantile(x[i], q, axis=1) / np.quantile(y[i], q, axis=1)
    return np.nanquantile(r, [0.025, 0.975])


def cell(x, y, q):
    if len(x) < 20: return "n/a", True
    with np.errstate(divide='ignore', invalid='ignore'):
        r = np.quantile(x, q) / np.quantile(y, q)
    lo, hi = boot(x, y, q)
    ok = (r <= 1) or (lo <= 1 <= hi)
    return f"{r:.2f} [{lo:.2f}, {hi:.2f}]" + ("" if ok else " **FAIL**"), ok


def table(groups, cands=('a', 'b', 'c', 'S'), floors=None):
    print("| set | members | calls | candidate | S used | steps/call (V0 = 1) | pos 50 % | pos 99 % | dE 50 % | dE 99 % | end time hit (V0) | failing | pass |")
    print("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    res = {}
    for name, a in groups:
        if len(a) == 0: continue
        u0, s0 = cand(a, 'V0'); p0, e0, t0 = metrics(a, u0)
        nn = a[:, F['n']]
        mem = f"{int(nn.min())}" if nn.min() == nn.max() else f"{int(nn.min())}-{int(nn.max())}"
        for c in cands:
            u, s = cand(a, c); p, e, t = metrics(a, u)
            cells, oks = zip(*[cell(x, y, q) for x, y in ((p, p0), (e, e0)) for q in (0.5, 0.99)])
            hit = (t <= TERR).mean()
            fl = ((p > 2 * p0) & (p > floors[0])) | ((e > 2 * e0) & (e > floors[1])) if floors else np.zeros(len(a), bool)
            ok = all(oks) and hit == 1.0
            res[(name, c)] = ok
            print(f"| {name} | {mem} | {len(a)} | {c} | {100*u.mean():.1f} % | {s.sum()/s0.sum():.3f} | " + " | ".join(cells) +
                  f" | {100*hit:.2f} % ({100*(t0 <= TERR).mean():.2f} %) | {fl.sum()} | {'pass' if ok else 'FAIL'} |")
    return res


def cluster():
    sets = [("benchmark", "cmp_tradeoff_dump_all"), ("old", "cmp_dump_d.run0"), ("p100", "cmp_dump_p100.run0")]
    D = {}
    for nm, d in sets:
        a, bad = load(f'{O}/{d}/mmlog.bin'); D[nm] = a
        print(f"{nm}: {len(a)} records ({bad} with an interrupt, dropped); members: " +
              ", ".join(f"{int(k)}: {int((a[:, F['n']] == k).sum())}" for k in np.unique(a[:, F['n']])))
    # floors (largest V0 error where truncation is negligible: kappa < 0.01), calibration half = even dump index
    allc = np.concatenate([D[k][D[k][:, F['tag']] % 2 == 0] for k in D])
    lo = allc[:, F['kappa']] < 0.01
    floors = (allc[lo, F['pe_0']].max(), np.abs(allc[lo, F['de_0']]).max())
    print(f"\nfloors (calibration half, kappa < 0.01, {lo.sum()} calls): position {floors[0]:.3g}, |dE/Epot| {floors[1]:.3g}")
    print("reference error check (V0 vs reference, all calls): position 50/99 % " + " / ".join(f"{np.quantile(np.concatenate([D[k][:, F['pe_0']] for k in D]), q):.2g}" for q in (.5, .99)))
    for half, hname in ((0, "calibration (even dumps)"), (1, "evaluation (odd dumps)")):
        print(f"\n## {hname}\n")
        G = []
        for nm in D:
            a = D[nm][D[nm][:, F['tag']] % 2 == half]
            for lab, m in (("2", a[:, F['n']] == 2), ("3", a[:, F['n']] == 3), ("4", a[:, F['n']] == 4), ("5+", a[:, F['n']] >= 5), ("3+", a[:, F['n']] >= 3)):
                G.append((f"{nm} n={lab}", a[m]))
        table(G, floors=floors)
    print("\n## all dumps, n >= 3, whole set (cost and fallback B statistics)\n")
    print("| set | calls n>=3 | kappa gate | S dE > 3.9e-15 | V0 dE > 3.9e-15 among them | median dE S / V0 (those) | steps/call V0 / S / (a) / (b) |")
    print("| --- | --- | --- | --- | --- | --- | --- |")
    for nm in D:
        a = D[nm][D[nm][:, F['n']] >= 3]
        g = a[:, F['gate']] > 0; post = ~g & (np.abs(a[:, F['de_s']]) > EMAX); v0b = post & (np.abs(a[:, F['de_0']]) > EMAX)
        st = [cand(a, c)[1].mean() for c in ('V0', 'S', 'a', 'b')]
        print(f"| {nm} | {len(a)} | {g.sum()} | {post.sum()} ({100*post.sum()/max(1,(~g).sum()):.1f} %) | {v0b.sum()} | "
              f"{np.median(np.abs(a[post, F['de_s']])):.2g} / {np.median(np.abs(a[post, F['de_0']])):.2g} | " + " / ".join(f"{x:.1f}" for x in st) + " |")


def synth():
    fs = sorted(glob.glob(f'{O}/ch_cmp_*.bin.log'))
    G = []
    for f in fs:
        a, bad = load(f)
        G.append((os.path.basename(f)[7:-8], a))
    allc = np.concatenate([a for _, a in G])
    lo = allc[:, F['kappa']] < 0.01
    floors = (allc[lo, F['pe_0']].max(), np.abs(allc[lo, F['de_0']]).max()) if lo.any() else (1e-14, 1e-14)
    print(f"floors (kappa < 0.01, {lo.sum()} calls): position {floors[0]:.3g}, |dE/Epot| {floors[1]:.3g}\n")
    table(G, floors=floors)


if __name__ == "__main__":
    {"cluster": cluster, "synth": synth}[sys.argv[1]]()
