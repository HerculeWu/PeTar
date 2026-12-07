#!/usr/bin/env python3
"""Validation level 3 (2026-12-06): statistics of the binary-single scattering ensembles (run_l3.sh output in
.build/val/l3/<setting>/<grp>.<first>.txt), A (ORIGINAL) / A' (ORIGINAL, impact parameter x (1 + 1e-13)) / B (ALL).
usage: l3_report.py <l3 dir> > report.md
Items per setting: outcome table; final a, e, E_b and escaper speed of the flyby / exchange outcomes, resonance
lifetime (pooled KS + Kuiper); signed dE/E0 and d|L|/|L0| (paired Wilcoxon); steps per scattering (MW + AD)."""
import glob, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ens_stats as E

CATS = ["flyby", "exchange", "ionisation", "merger", "unresolved"]
COLS = ["i", "outcome", "t_end", "a", "e", "Eb", "vesc", "tres", "dE", "dL", "steps", "b", "e0", "mesc"]


def load(d, g):
    rows = {}
    for f in glob.glob(os.path.join(d, g + ".*.txt")):
        for l in open(f):
            if l.startswith("#"): continue
            v = l.split()
            if len(v) < len(COLS): continue
            rows[int(v[0])] = v
    return rows


def main(top):
    out = ["# Level 3 binary-single scattering: A / A' / B", ""]
    for s in ["em05", "em2", "im05", "im2"]:
        d = os.path.join(top, s)
        R = {g: load(d, g) for g in ("A", "Ap", "B")}
        idx = sorted(set(R["A"]) & set(R["Ap"]) & set(R["B"]))
        if not idx: continue
        arr = {}
        for g in R:
            arr[g] = {c: np.array([R[g][i][k] for i in idx]) for k, c in enumerate(COLS)}
            for c in COLS[2:]: arr[g][c] = arr[g][c].astype(float)
        frac = {g: {c: np.mean(arr[g]["outcome"] == c) for c in CATS} for g in arr}
        out.append("## %s (%d scatterings per group)" % (s, len(idx)))
        out.append("")
        out.append("| group | " + " | ".join(CATS) + " | median steps | median abs(dE/E0) |")
        out.append("|" + " --- |" * (len(CATS) + 3))
        for g in ("A", "Ap", "B"):
            out.append("| %s | " % g + " | ".join("%.4f" % frac[g][c] for c in CATS) + " | %.0f | %.2e |" % (
                np.median(arr[g]["steps"]), np.median(np.abs(arr[g]["dE"]))))
        out.append("")
        items = [dict(name="outcome fractions", kind="table", A=arr["A"]["outcome"], Ap=arr["Ap"]["outcome"], B=arr["B"]["outcome"], cats=CATS)]
        for c, lab in (("a", "final a (flyby+exchange)"), ("e", "final e (flyby+exchange)"), ("Eb", "final E_b (flyby+exchange)"),
                       ("vesc", "escaper v_inf (flyby+exchange)"), ("tres", "resonance lifetime (t_res > 0)")):
            vals = {}
            for g in arr:
                v = arr[g][c].copy()
                ok = np.isin(arr[g]["outcome"], ["flyby", "exchange"]) if c != "tres" else (arr[g]["tres"] > 0)
                v[~ok] = np.nan; vals[g] = v
            items.append(dict(name=lab, kind="pooled", A=vals["A"], Ap=vals["Ap"], B=vals["B"]))
        items.append(dict(name="signed dE/E0", kind="signed", A=arr["A"]["dE"], Ap=arr["Ap"]["dE"], B=arr["B"]["dE"]))
        items.append(dict(name="signed d|L|/|L0|", kind="signed", A=arr["A"]["dL"], Ap=arr["Ap"]["dL"], B=arr["B"]["dL"]))
        items.append(dict(name="AR steps per scattering", kind="scalar", A=arr["A"]["steps"], Ap=arr["Ap"]["steps"], B=arr["B"]["steps"]))
        rows = E.evaluate(items)
        out.append(E.table(rows, s + ": tests"))
        same = {g: np.mean(arr[g]["outcome"] == arr["A"]["outcome"]) for g in ("Ap", "B")}
        out.append("Same outcome as A for the same index: A' %.4f, B %.4f." % (same["Ap"], same["B"]))
        out.append("")
    print("\n".join(out))


if __name__ == "__main__":
    main(sys.argv[1])
