#!/usr/bin/env python3
"""SDAR secant end-time change (2026-12-04), test 2: the real SDAR code (rf_replay.on, built against the SDAR working
tree with -DAR_TIME_SYNC_SECANT) on the recorded and synthetic calls, against the replay model "V2-2 + fallback"
(kappa > 0.1 -> V0, |dE/Epot| > 3.9e-15 -> V0) built offline from round 3's V0 and V2-2 outputs.
Every call starts from a recorded or synthetic state, so the model result of a call is exactly V0's or V2-2's result.
usage (workspace root): python3 PeTar/test/stig/ar_rootfind/ts_compare.py [time_error_max]"""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rf_rev_fallback as F

OT = '.build/tsync/out'
NCAP, TR = 34, 4
KMAX, EMAX = 0.1, 3.9e-15
cols = [F.TMISS, F.DE, F.EPOT] + list(range(F.R, F.R + 3)) + list(range(F.V, F.V + 3))
TERR = float(sys.argv[1]) if len(sys.argv) > 1 else None


def model(a2, a0):
    gate = a0[:, F.KAP] > KMAX
    post = ~gate & (np.abs(a2[:, F.DE] / a2[:, F.EPOT]) > EMAX)
    out = np.where((gate | post)[:, None], a0, a2)
    tr = np.where(gate, a0[:, TR], np.where(post, a2[:, TR] + a0[:, TR], a2[:, TR]))
    return out, tr, gate, post


SETS = [("old", "old"), ("new", "new")] + [(f"syn{s}", f"syn{s}") for s in range(1, 8)]
NAMES = {"old": "real old", "new": "real new", "syn1": "syn e=0.99 peri", "syn2": "syn flybys", "syn3": "syn kappa 0.3-3",
         "syn4": "syn kappa 1e-6..1e-3", "syn5": "Kepler e=0.5", "syn6": "Kepler e=0.91", "syn7": "Kepler e=0.99"}


def main():
    S = F.sets(True)
    # floors as in round 3 (largest V0 error on calibration calls with kappa < 0.01)
    D, ref = S["cal"]; p0, E0 = F.errs(D["v0"], ref); lo = D["v0"][:, F.KAP] < 0.01
    F.FLOOR_P, F.FLOOR_E = p0[lo].max(), E0[lo].max()
    print(f"floors: position {F.FLOOR_P:.3g}, |dE/Epot| {F.FLOOR_E:.3g}\n")
    print("## Per-call identity: real SDAR vs replay model\n")
    print("| set | calls | path equal | end state, dE, time miss bitwise equal | trials equal | secant / A / B (real) | secant / A / B (model) | max abs(time miss) | end time hit |")
    print("| --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    real = {}
    for tag, f in SETS:
        a = np.fromfile(f'{OT}/{f}.bin').reshape(-1, 51)
        a0 = F.load(f'{f}_v0'); a2 = F.load(f'{f}_v2n2')
        m, tr, g, p = model(a2, a0)
        path_m = np.where(g, 1, np.where(p, 2, 0)); path = a[:, NCAP]
        same = np.all((a[:, cols] == m[:, cols]) | (np.isnan(a[:, cols]) & np.isnan(m[:, cols])), axis=1)
        tm = np.abs(a[:, F.TMISS]); hit = (tm <= TERR).mean() if TERR else float('nan')
        cnt = lambda q: " / ".join(str(int((q == k).sum())) for k in (0, 1, 2))
        print(f"| {NAMES[tag]} | {len(a)} | {(path == path_m).sum()} | {same.sum()} | {(a[:, TR] == tr).sum()} | {cnt(path)} | {cnt(path_m)} | {tm.max():.3g} | {100*hit:.1f} % |")
        real[tag] = a
    # statistics of the real code in the round-3 layout
    print("\n## Real SDAR code, round-3 statistics (ratios to V0, [95 % bootstrap])\n")
    print("| set | failing (V2-2) | caught | fallback A / B | trials/call (V0 / V2-2 / real) | pos 50 % | pos 99 % | dE 50 % | dE 99 % |")
    print("| --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for tag, (D2, ref2) in S.items():
        key = {"cal": "old", "eval-old": "old", "eval-new": "new", **{v: k for k, v in NAMES.items()}}[tag]
        a = real[key]
        if tag == "cal": a = a[np.arange(len(a)) % 2 == 0]
        if tag == "eval-old": a = a[np.arange(len(a)) % 2 == 1]
        b2, b0 = D2["v2n2"], D2["v0"]
        Fm = F.failing(b2, b0, ref2)
        fb = a[:, NCAP] > 0
        po, Eo = F.errs(a, ref2); p0, E0 = F.errs(b0, ref2)
        cells = []
        for x, y in ((po, p0), (Eo, E0)):
            for q in (0.5, 0.99):
                ci = F.boot_ratio(x, y, q)
                cells.append(f"{np.quantile(x, q)/np.quantile(y, q):.2f} [{ci[0]:.2f}, {ci[1]:.2f}]")
        print(f"| {tag} | {Fm.sum()} | {(Fm & fb).sum()} | {100*(a[:, NCAP] == 1).mean():.2f} % / {100*(a[:, NCAP] == 2).mean():.2f} % | "
              f"{b0[:, TR].mean():.2f} / {b2[:, TR].mean():.2f} / {a[:, TR].mean():.2f} | " + " | ".join(cells) + " |")


if __name__ == "__main__":
    main()
