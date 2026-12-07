#!/usr/bin/env python3
"""Fallback rules (section D of the third round, 2026-12-04): which cheap check sends the failing calls of V2, V2-2 and
V2-a(1e-15) back to V0. Offline on the per-call replay output: every call of these sets starts from a recorded or
synthetic state, so the fallback result of a call is exactly V0's result for that call.
usage (workspace root): python3 PeTar/test/stig/ar_rootfind/rf_rev_fallback.py [nosyn]"""
import numpy as np, sys
O3 = '.build/rootfind_rev/out'; O2 = '.build/rootfind_fix/out'
KAP, TR, DE, EPOT, TMISS, R, V = 2, 4, 17, 18, 16, 19, 22
WDTMAX, DHMAX = 42, 44
FLOOR_P, FLOOR_E = 1e-14, 1e-14   # set in main() from V0's round-off-dominated calls
rng = np.random.default_rng(5)


def pe(a, ref):
    dr = a[:, R:R+3] - ref[:, R:R+3] - ref[:, V:V+3] * (a[:, TMISS] - ref[:, TMISS])[:, None]
    return np.linalg.norm(dr, axis=1) / np.linalg.norm(ref[:, R:R+3], axis=1)


def load(name, nc=51, d=O3):
    return np.fromfile(f'{d}/{name}.bin').reshape(-1, nc)


# time model: time = a x calls + b x trials (fit on the measured timing, real calls)
def time_model():
    import re, collections, statistics as st
    d = collections.defaultdict(list)
    for l in open(f'{O3}/timing.txt'):
        m = re.search(r'round=(\d) variant=(\S+) set=(\S+) .*integrateToTime ([\d.]+)', l)
        if m: d[(m.group(2), m.group(3))].append(float(m.group(4)))
    rows = []
    for v in ("v0", "v2", "v2n2", "va15", "v2s", "v2s2", "v2e2"):
        t = st.median(d[(v, 'old')]) + st.median(d[(v, 'new')])
        tr = load(f'old_{v}')[:, TR].sum() + load(f'new_{v}')[:, TR].sum()
        n = len(load(f'old_{v}')) + len(load(f'new_{v}'))
        rows.append((n, tr, t))
    A = np.array([[r[0], r[1]] for r in rows]); y = np.array([r[2] for r in rows])
    ab, *_ = np.linalg.lstsq(A, y, rcond=None)
    t0 = st.median(d[('orig', 'old')]) + st.median(d[('orig', 'new')])
    return ab, t0, rows


def sets(with_syn=True):
    """per-call data: dict name -> (variant arrays, V0 array, error function)"""
    S = {}
    for s in ("old", "new"):
        ref = load(f'{s}_ref', 36, O2)
        n = len(ref)
        idx = {"cal": np.arange(n) % 2 == 0, "eval-old": np.arange(n) % 2 == 1} if s == "old" else {"eval-new": np.ones(n, bool)}
        D = {v: load(f'{s}_{v}') for v in ("v0", "v2", "v2n2", "va15")}
        for tag, m in idx.items():
            S[tag] = ({v: D[v][m] for v in D}, ref[m])
    for s, t in (() if not with_syn else ((1, "syn e=0.99 peri"), (2, "syn flybys"), (3, "syn kappa 0.3-3"), (4, "syn kappa 1e-6..1e-3"))):
        ref = load(f'syn{s}_ref', 36, O2)
        S[t] = ({v: load(f'syn{s}_{v}') for v in ("v0", "v2", "v2n2", "va15")}, ref)
    for s, t in (() if not with_syn else ((5, "Kepler e=0.5"), (6, "Kepler e=0.91"), (7, "Kepler e=0.99"))):
        S[t] = ({v: load(f'syn{s}_{v}') for v in ("v0", "v2", "v2n2", "va15")}, None)
    return S


EXDR = 46


def errs(a, ref):
    if ref is None:   # Kepler sets: analytic end state
        return a[:, EXDR], np.abs(a[:, DE] / a[:, EPOT])
    return pe(a, ref), np.abs(a[:, DE] / a[:, EPOT])


def failing(a, a0, ref):
    p, E = errs(a, ref); p0, E0 = errs(a0, ref)
    return ((p > 2 * p0) & (p > FLOOR_P)) | ((E > 2 * E0) & (E > FLOOR_E))


def apply_rule(a, a0, rule):
    """returns (fallback mask, a-priori?, extra trials). rule = (kind, params)"""
    kind, par = rule
    k = a0[:, KAP]
    E = np.abs(a[:, DE] / a[:, EPOT])
    gate_k = k > par.get("kmax", np.inf)
    post = np.zeros(len(a), bool)
    if "emax" in par: post |= E > par["emax"]
    if "wmax" in par: post |= a[:, WDTMAX] > par["wmax"]
    if "hmax" in par: post |= a[:, DHMAX] > par["hmax"]
    post &= ~gate_k
    return gate_k, post


def result(a, a0, gate_k, post):
    out = a.copy()
    fb = gate_k | post
    out[fb] = a0[fb]
    trials = np.where(gate_k, a0[:, TR], np.where(post, a[:, TR] + a0[:, TR], a[:, TR]))
    calls_extra = post.sum()   # one more integrateToTime per redone call
    return out, trials, calls_extra


def boot_ratio(x, y, p, n=400):
    i = rng.integers(0, len(x), size=(n, len(x)))
    r = np.quantile(x[i], p, axis=1) / np.quantile(y[i], p, axis=1)
    return np.quantile(r, [0.025, 0.975])


def main(with_syn=True):
    ab, t0, rows = time_model()
    print(f"time model: t = {ab[0]*1e6:.3f} us x calls + {ab[1]*1e6:.4f} us x trials; V0 unmodified {t0:.3f} s")
    for r, v in zip(rows, ("v0", "v2", "v2n2", "va15", "v2s", "v2s2", "v2e2")):
        print(f"  {v}: measured {r[2]:.3f} s, model {ab[0]*r[0]+ab[1]*r[1]:.3f} s")
    S = sets(with_syn)
    global FLOOR_P, FLOOR_E
    D, ref = S["cal"]; p0, E0 = errs(D["v0"], ref); lo = D["v0"][:, KAP] < 0.01
    print(f"V0 per-call error where truncation is negligible (calibration half, kappa < 0.01, {lo.sum()} calls): position 50/99/99.9/max " +
          " / ".join("%.2g" % x for x in np.quantile(p0[lo], [.5, .99, .999, 1])) + ", |dE/Epot| " + " / ".join("%.2g" % x for x in np.quantile(E0[lo], [.5, .99, .999, 1])))
    for fp, fe in ((1e-14, 1e-14), (3e-14, 3e-14)):
        FLOOR_P, FLOOR_E = fp, fe
        for v in ("v2", "v2n2", "va15"):
            Fm = failing(D[v], D["v0"], ref)
            print(f"  sensitivity: floor {fp:.0e} / {fe:.0e}: {v} failing on cal {Fm.sum()}, smallest kappa {D['v0'][Fm, KAP].min() if Fm.any() else float('nan'):.4g}")
    FLOOR_P, FLOOR_E = p0[lo].max(), E0[lo].max()
    print(f"floor used: position {FLOOR_P:.3g}, |dE/Epot| {FLOOR_E:.3g} (largest V0 value on those calls)")
    for v in ("v2", "v2n2", "va15"):
        D, ref = S["cal"]; a, a0 = D[v], D["v0"]
        F = failing(a, a0, ref); k = a0[:, KAP]; E = np.abs(a[:, DE] / a[:, EPOT]); W = a[:, WDTMAX]; H = a[:, DHMAX]
        print(f"\n### {v}: calibration half, {F.sum()} failing calls of {len(F)} ({100*F.mean():.2f} %)")
        if F.sum() == 0: continue
        print(f"failing calls: kappa min {k[F].min():.4g}, |dE/Epot| (variant) min {E[F].min():.3g}, wdt_max min {W[F].min():.4g}, dH_max min {H[F].min():.3g}")
        rules = []
        km = k[F].min() * 0.999; rules.append(("kappa gate", {"kmax": km}))
        em = E[F].min() * 0.999; rules.append(("energy gate", {"emax": em}))
        wm = W[F].min() * 0.999; rules.append(("step gate (wdt_max)", {"wmax": wm}))
        hm = H[F].min() * 0.999; rules.append(("dH gate (dH_max)", {"hmax": hm}))
        best = None
        for kk in sorted(set(np.r_[np.quantile(k[F], [0.02, 0.05, 0.1, 0.2, 0.3, 0.5]), [0.03, 0.05, 0.08, 0.1, 0.15, 0.2, 0.3]])):
            if kk <= km: continue
            rem = F & (k <= kk)
            for nm, X, key in (("energy", E, "emax"), ("step", W, "wmax")):
                thr = X[rem].min() * 0.999 if rem.any() else np.inf
                g, p = apply_rule(a, a0, ("c", {"kmax": kk, key: thr}))
                _, tr, ce = result(a, a0, g, p)
                cost = ab[0] * (len(a) + ce) + ab[1] * tr.sum()
                cand = (cost, f"kappa gate + {nm} gate", {"kmax": kk, key: thr})
                if best is None or cand[0] < best[0]: best = cand
                if nm == "energy" and (best is None or True): pass
            # keep best combo per kind
        rules.append((best[1] + " (cheapest on cal)", best[2]))
        for name, par in rules:
            print(f"\n- {name}: " + ", ".join(f"{kk} = {vv:.4g}" for kk, vv in par.items()))
            print("| set | failing | caught | fallback a priori | fallback a posteriori | trials/call (V0 / variant / with fallback) | time vs V0 (model) | pos 50 % | pos 99 % | dE 50 % | dE 99 % |")
            print("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
            for tag, (D2, ref2) in S.items():
                b, b0 = D2[v], D2["v0"]
                F2 = failing(b, b0, ref2)
                g, p = apply_rule(b, b0, ("r", par))
                out, tr, ce = result(b, b0, g, p)
                caught = (F2 & (g | p)).sum()
                tm = ""
                if tag in ("cal", "eval-old", "eval-new"):
                    t_fb = ab[0] * (len(b) + ce) + ab[1] * tr.sum(); t_v0 = ab[0] * len(b) + ab[1] * b0[:, TR].sum()
                    tm = f"{t_fb / t_v0:.3f}"
                po, Eo = errs(out, ref2); p0, E0 = errs(b0, ref2)
                cells = []
                for x, y in ((po, p0), (Eo, E0)):
                    for q in (0.5, 0.99):
                        ci = boot_ratio(x, y, q)
                        cells.append(f"{np.quantile(x, q)/np.quantile(y, q):.2f} [{ci[0]:.2f}, {ci[1]:.2f}]")
                print(f"| {tag} | {F2.sum()} | {caught} ({100*caught/max(F2.sum(),1):.0f} %) | {100*g.mean():.2f} % | {100*p.mean():.2f} % | {b0[:, TR].mean():.2f} / {b[:, TR].mean():.2f} / {tr.mean():.2f} | {tm} | " + " | ".join(cells) + " |")


if __name__ == "__main__":
    main(with_syn=len(sys.argv) < 2)
