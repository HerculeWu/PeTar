#!/usr/bin/env python3
"""Multi-member test of the SDAR secant change (2026-12-04): long chains (1e5 calls of 2^-16, 2 starts) and reversibility
of the synthetic hierarchical groups (mm_replay chain / revers). Candidates m9 = V0 (original logic), m0 = (a),
m1 = (b), m2 = (c); ref = V0 with ds/16.
Chains: per start, max over the 10 checkpoints of |E - E0|/|E0| and of the element differences to the reference chain at
the same checkpoint (|da|/a, |de|) for each hierarchy level; the table gives the larger of the two starts.
usage (workspace root): python3 PeTar/test/stig/ar_rootfind/mm_chain.py"""
import numpy as np, glob, os

O = '.build/tsmm/out'
NROW = 38
M = [("m9", "V0"), ("m0", "a"), ("m1", "b"), ("m2", "c")]


def chains():
    cases = sorted({os.path.basename(f)[6:-8] for f in glob.glob(f'{O}/ch_lc_*_ref.bin')})
    print("| case | cand. | steps/call | misses | max abs(dE/E) | inner da/a | inner de | outer da/a | outer de | 3rd da/a | 3rd de | bitwise = V0 |")
    print("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for c in cases:
        ref = np.fromfile(f'{O}/ch_lc_{c}_ref.bin').reshape(-1, NROW)
        v0 = np.fromfile(f'{O}/ch_lc_{c}_m9.bin').reshape(-1, NROW)
        rows = []
        for tag, name in M + [("ref", "ref")]:
            a = np.fromfile(f'{O}/ch_lc_{c}_{tag}.bin').reshape(-1, NROW)
            cells = []
            for conf in np.unique(a[:, 0]):
                m = a[:, 0] == conf; r = ref[ref[:, 0] == conf]
                x = a[m]
                vals = [np.abs(x[:, 3]).max()]
                for l in range(3):
                    ia, ie = 4 + 2 * l, 5 + 2 * l
                    vals += [np.nanmax(np.abs(x[:, ia] - r[:, ia]) / r[:, ia]), np.nanmax(np.abs(x[:, ie] - r[:, ie]))]
                cells.append(vals)
            v = np.nanmax(np.array(cells), axis=0)
            last = a[a[:, 1] == a[:, 1].max()]
            st = last[:, 10].mean(); miss = last[:, 12].sum()
            same = "yes" if (len(a) == len(v0) and np.array_equal(a[:, 3:10], v0[:, 3:10], equal_nan=True)) else "no"
            fmt = lambda q: "-" if np.isnan(q) else f"{q:.2g}"
            print(f"| {c} | {name} | {st:.2f} | {int(miss)} | " + " | ".join(fmt(q) for q in v) + f" | {same if name != 'ref' else '-'} |")


def revers():
    cases = sorted({os.path.basename(f)[3:-7] for f in glob.glob(f'{O}/rv_*_m9.bin')})
    print("\n| case | cand. | max pairwise abs(dr)/r (4 starts: median / max) | abs(dv)/v median / max | max abs(dE/E) | steps fwd + back per call | misses |")
    print("| --- | --- | --- | --- | --- | --- | --- |")
    for c in cases:
        for tag, name in M:
            a = np.fromfile(f'{O}/rv_{c}_{tag}.bin').reshape(-1, 8)
            print(f"| {c} | {name} | {np.median(a[:, 1]):.2g} / {a[:, 1].max():.2g} | {np.median(a[:, 2]):.2g} / {a[:, 2].max():.2g} | "
                  f"{np.abs(a[:, 3]).max():.2g} | {(a[:, 4] + a[:, 5]).sum() / (len(a) * 4000):.2f} | {int(a[:, 7].sum())} |")


def many():
    """12 starts x 1e5 calls, e_in = 0.9 (ch_lc12_*): per start the max |dE/E| over the checkpoints; median ratio to V0"""
    rng = np.random.default_rng(3)
    print("\n| case (12 starts) | cand. | steps/call | max abs(dE/E) per start: median [min, max] | median ratio to V0 [95 % bootstrap] | starts worse than V0 |")
    print("| --- | --- | --- | --- | --- | --- |")
    for c in sorted({os.path.basename(f)[8:-7] for f in glob.glob(f'{O}/ch_lc12_*_m9.bin')}):
        per = {}
        for tag, name in M[:3]:
            a = np.fromfile(f'{O}/ch_lc12_{c}_{tag}.bin').reshape(-1, NROW)
            per[name] = (np.array([np.abs(a[a[:, 0] == k, 3]).max() for k in np.unique(a[:, 0])]), a[a[:, 1] == a[:, 1].max(), 10].mean())
        x0 = per["V0"][0]
        for name, (x, st) in per.items():
            i = rng.integers(0, len(x), size=(2000, len(x)))
            r = np.median(x[i], axis=1) / np.median(x0[i], axis=1)
            print(f"| {c} | {name} | {st:.2f} | {np.median(x):.2g} [{x.min():.2g}, {x.max():.2g}] | {np.median(x)/np.median(x0):.2f} "
                  f"[{np.quantile(r, .025):.2f}, {np.quantile(r, .975):.2f}] | {(x > x0).sum()} of {len(x)} |")


if __name__ == "__main__":
    chains()
    revers()
    many()
