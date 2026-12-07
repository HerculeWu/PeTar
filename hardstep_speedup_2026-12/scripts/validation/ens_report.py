#!/usr/bin/env python3
"""Validation level 4 ensembles (2026-12-06): per-run quantities and A / A' / B tests (ens_stats.py) of the PeTar
ensembles run by ens_run.sh (.build/val/ens/<set>/<i>_<A|Ap|B>/).
usage: ens_report.py <set> [<ens dir>]  (set: 4d, 4b, 4c)  -> markdown on stdout; per-run cache summary.json

Per-run quantities
  all: process time (time_inner.txt), t reached, |Error_cum| / |E_tot(0)| (physical), signed slow-down Error_cum / |E_tot(0)|
  4d : number of "Binary Merge" events; merger a, e, m1 + m2 (pooled); final N_real
  4b : snapshots data.0..20 (t = 0..20): Lagrangian radii 10 / 50 / 90 % and core radius (Casertano-Hut, 6th neighbour,
       density weighted) about the density centre, with mutual nearest bound pairs merged into their c.m. (curves);
       at t = 20: number of bound pairs (mutual nearest neighbours with negative two-body energy), their
       E_b = G m1 m2 / (2 a) (pooled), escapers (E = v^2/2 + pot > 0 and r > 2 r_90)
  4c : snapshots data.0..9 (t = 0, 2, .., 18): IMBH (id 1) companion = the star with the most negative two-body energy
       with the IMBH; at t = 18 its a and e (pooled); companion changes between snapshots (count); IMBH distance from the
       density centre (curve, and the time mean as a scalar); core radius curve
Column layout of the ASCII snapshots (PeTar tools/analysis/data.py): mass pos(3) vel(3) binary_state [radius dm
time_record time_interrupt with --with-interrupt] r_search id mass_bk status r_in r_out acc_soft(3) pot pot_soft n_nb."""
import glob, json, os, re, sys
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ens_stats as E

W = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))


def energy_lines(d):
    t_last, e0, cum, sd_cum = None, None, None, None
    for l in open(os.path.join(d, "stdout"), errors="replace"):
        if l.startswith("Time:"): t_last = float(l.split()[1])
        elif l.startswith("Physic:"):
            f = l.split()
            try: tot = float(f[4]); c = float(f[3])
            except (ValueError, IndexError): continue
            if e0 is None: e0 = tot
            cum = c
        elif l.startswith("Slowdown:"):
            try: sd_cum = float(l.split()[3])
            except (ValueError, IndexError): pass
    return t_last, e0, cum, sd_cum


def snap(path, base):
    off = 4 if base else 0
    d = np.loadtxt(path, skiprows=1)
    m, x, v = d[:, 0], d[:, 1:4], d[:, 4:7]
    ident = d[:, 9 + off].astype(np.int64); pot = d[:, 17 + off]
    with open(path) as f: t = float(f.readline().split()[2])
    return t, m, x, v, ident, pot


def bound_pairs(m, x, v, G=1.0):
    dist, j = cKDTree(x).query(x, k=2); j = j[:, 1]
    i = np.arange(len(m)); mut = (j[j] == i) & (i < j)
    a_, b_ = i[mut], j[mut]
    dx = x[b_] - x[a_]; dv = v[b_] - v[a_]
    r = np.linalg.norm(dx, axis=1); v2 = np.sum(dv * dv, 1); mu = G * (m[a_] + m[b_])
    en = 0.5 * v2 - mu / r
    ok = en < 0
    return a_[ok], b_[ok], (-mu / (2 * en))[ok]


def structure(m, x, v):
    a_, b_, semi = bound_pairs(m, x, v)
    keep = np.ones(len(m), bool); keep[a_] = keep[b_] = False
    M = np.concatenate([m[keep], m[a_] + m[b_]])
    X = np.concatenate([x[keep], (m[a_, None] * x[a_] + m[b_, None] * x[b_]) / (m[a_] + m[b_])[:, None]])
    dist, idx = cKDTree(X).query(X, k=7)
    rho = M[idx[:, 1:6]].sum(1) / (4 / 3 * np.pi * dist[:, 6] ** 3)
    w = rho ** 2; xc = (w[:, None] * X).sum(0) / w.sum()
    r = np.linalg.norm(X - xc, axis=1); rc = np.sqrt((w * r ** 2).sum() / w.sum())
    o = np.argsort(r); cm = np.cumsum(M[o]) / M.sum()
    lag = [r[o][np.searchsorted(cm, q)] for q in (0.1, 0.5, 0.9)]
    return xc, rc, lag, a_, b_, semi


def run_summary(d, set_):
    js = os.path.join(d, "summary.json")
    if os.path.exists(js) and os.path.getmtime(js) > os.path.getmtime(os.path.join(d, "stdout")):
        return json.load(open(js))
    s = {}
    try: s["time"] = float(open(os.path.join(d, "time_inner.txt")).read().split()[-1])
    except Exception: s["time"] = float("nan")
    t, e0, cum, sd = energy_lines(d)
    s["t"] = t; s["abs_err_cum"] = abs(cum / e0) if (e0 and cum is not None) else float("nan")
    s["sd_err_cum"] = sd / abs(e0) if (e0 and sd is not None) else float("nan")
    err = open(os.path.join(d, "stderr"), errors="replace").read()
    if set_ == "4d":
        # threads can interleave their stderr; count every merge, keep the parameters only of clean blocks
        s["n_merge"] = err.count("Binary Merge: time:")
        mg = []
        for q in re.findall(r"Binary Merge: time: (\S+)\n *semi +ecc +incline.*stab\n\s*(\S+)\s+(\S+)(?:\s+\S+){6}\s+(\S+)\s+(\S+)", err):
            try: [float(x) for x in q[1:]]; mg.append(q)
            except ValueError: pass
        s["n_merge_unparsed"] = s["n_merge"] - len(mg)
        s["merge_a"] = [float(q[1]) for q in mg]; s["merge_e"] = [float(q[2]) for q in mg]
        s["merge_m"] = [float(q[3]) + float(q[4]) for q in mg]
        n = None
        for l in open(os.path.join(d, "stdout"), errors="replace"):
            if l.startswith("Time:"): n = int(l.split()[3])
        s["N_final"] = n
    elif set_ == "4b":
        curves = {"r10": [], "r50": [], "r90": [], "rc": []}
        for k in range(21):
            f = os.path.join(d, "data.%d" % k)
            if not os.path.exists(f): break
            tt, m, x, v, ident, pot = snap(f, False)
            xc, rc, lag, a_, b_, semi = structure(m, x, v)
            for q, val in zip(("r10", "r50", "r90"), lag): curves[q].append(float(val))
            curves["rc"].append(float(rc))
            if k == 20:
                s["n_bin"] = int(len(a_)); s["Eb"] = (m[a_] * m[b_] / (2 * semi)).tolist()
                en = 0.5 * np.sum(v * v, 1) + pot; r = np.linalg.norm(x - xc, axis=1)
                s["n_esc"] = int(np.sum((en > 0) & (r > 2 * lag[2])))
        s.update(curves)
    elif set_ == "4c":
        comp, wander, rcs = [], [], []
        for k in range(10):
            f = os.path.join(d, "data.%d" % k)
            if not os.path.exists(f): break
            tt, m, x, v, ident, pot = snap(f, False)
            ih = np.where(ident == 1)[0][0]
            xc, rc, lag, *_ = structure(m, x, v)
            dx = x - x[ih]; dv = v - v[ih]; r = np.linalg.norm(dx, axis=1); r[ih] = np.inf
            en = 0.5 * np.sum(dv * dv, 1) - (m + m[ih]) / r
            j = int(np.argmin(en))
            if en[j] < 0:
                mu = m[j] + m[ih]; a = -mu / (2 * en[j])
                h = np.cross(dx[j], dv[j]); e = np.sqrt(max(0.0, 1 - np.dot(h, h) / (mu * a)))
                comp.append((int(ident[j]), float(a), float(e)))
            else: comp.append((-1, float("nan"), float("nan")))
            wander.append(float(np.linalg.norm(x[ih] - xc))); rcs.append(float(rc))
        s["comp_id"] = [c[0] for c in comp]
        s["comp_a"] = comp[-1][1] if comp else float("nan"); s["comp_e"] = comp[-1][2] if comp else float("nan")
        s["n_comp_change"] = int(sum(1 for a, b in zip(s["comp_id"], s["comp_id"][1:]) if a != b))
        s["wander"] = wander; s["wander_mean"] = float(np.mean(wander)) if wander else float("nan"); s["rc"] = rcs
    json.dump(s, open(js, "w"))
    return s


def main(set_, top):
    d0 = os.path.join(top, set_)
    idx = sorted({int(os.path.basename(p).split("_")[0]) for p in glob.glob(os.path.join(d0, "*_A"))})
    S = {}
    for g in ("A", "Ap", "B"):
        S[g] = []
    use = []
    for i in idx:
        dirs = [os.path.join(d0, "%d_%s" % (i, g)) for g in ("A", "Ap", "B")]
        if not all(os.path.exists(os.path.join(x, "time_inner.txt")) for x in dirs): continue
        use.append(i)
        for g, x in zip(("A", "Ap", "B"), dirs): S[g].append(run_summary(x, set_))
    n = len(use)
    col = lambda g, k: np.array([s.get(k, np.nan) for s in S[g]], float)
    out = ["## Set %s: %d indices with all three groups" % (set_, n), ""]
    tend = {"4d": 2.0, "4b": 20.0, "4c": 18.0}[set_]
    for g in ("A", "Ap", "B"):
        t = col(g, "t"); tm = col(g, "time")
        out.append("- %s: runs reaching t_end %d / %d; process time median %.1f s (min %.1f, max %.1f), total %.2f h" % (
            g, int(np.sum(t >= tend - 1e-9)), n, np.nanmedian(tm), np.nanmin(tm), np.nanmax(tm), np.nansum(tm) / 3600))
    # runs stopped by the run.sh time limit do not reach t_end: count them per group, and test the other items only on
    # the indices where all three groups reached t_end (curves and t_end quantities need complete runs)
    done_ = {g: col(g, "t") >= tend - 1e-9 for g in S}
    unfinished = {g: (~done_[g]).astype(float) for g in S}
    keep = done_["A"] & done_["Ap"] & done_["B"]
    if not keep.all():
        out.append("Indices not used for the tests (a group did not reach t_end): %s" % ", ".join(
            "%d (%s)" % (use[j], "/".join(g for g in S if not done_[g][j])) for j in np.where(~keep)[0]))
        for g in S: S[g] = [s for s, k in zip(S[g], keep) if k]
        n = int(keep.sum())
    out.append("")
    items = [dict(name="runs not reaching t_end (all indices)", kind="count", A=unfinished["A"], Ap=unfinished["Ap"], B=unfinished["B"])]
    sc = lambda name, k, kind="scalar": items.append(dict(name=name, kind=kind, A=col("A", k), Ap=col("Ap", k), B=col("B", k)))
    pl = lambda name, k: items.append(dict(name=name, kind="pooled", A=[np.asarray(s.get(k, []), float) for s in S["A"]],
                                           Ap=[np.asarray(s.get(k, []), float) for s in S["Ap"]], B=[np.asarray(s.get(k, []), float) for s in S["B"]]))
    def cv(name, k):
        L = min(min(len(s.get(k, [])) for s in S[g]) for g in S)
        if L < 2: return
        items.append(dict(name=name, kind="curve", **{g: np.array([s[k][:L] for s in S[g]], float) for g in S}))
    if set_ == "4d":
        sc("merger count per run", "n_merge", "count"); pl("merger a (pooled)", "merge_a"); pl("merger e (pooled)", "merge_e")
        pl("merger m1 + m2 (pooled)", "merge_m"); sc("final N", "N_final")
    elif set_ == "4b":
        for k, lab in (("r10", "Lagrangian r_10 (t = 0..20)"), ("r50", "Lagrangian r_50"), ("r90", "Lagrangian r_90"), ("rc", "core radius")): cv(lab, k)
        sc("bound pairs at t = 20", "n_bin"); pl("E_b of bound pairs at t = 20 (pooled)", "Eb"); sc("escapers at t = 20", "n_esc", "count")
    elif set_ == "4c":
        sc("IMBH companion a at t = 18", "comp_a"); sc("IMBH companion e at t = 18", "comp_e")
        sc("companion changes (9 intervals)", "n_comp_change", "count"); sc("IMBH wander (time mean)", "wander_mean")
        cv("IMBH wander curve", "wander"); cv("core radius", "rc")
    sc("abs(Error_cum)/abs(E0)", "abs_err_cum"); sc("signed slow-down Error_cum/abs(E0)", "sd_err_cum", "signed")
    sc("process time [s]", "time")
    rows = E.evaluate(items)
    out.append(E.table(rows, set_ + ": tests (B = ALL vs A = ORIGINAL; A' = null)"))
    med = lambda g, k: np.nanmedian(col(g, k))
    keys = {"4d": ["n_merge", "N_final", "abs_err_cum"], "4b": ["n_bin", "n_esc", "abs_err_cum"], "4c": ["comp_a", "n_comp_change", "wander_mean", "abs_err_cum"]}[set_]
    out.append("| median | " + " | ".join(keys) + " |"); out.append("|" + " --- |" * (len(keys) + 1))
    for g in ("A", "Ap", "B"): out.append("| %s | " % g + " | ".join("%.4g" % med(g, k) for k in keys) + " |")
    out.append("")
    print("\n".join(out))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else os.path.join(W, ".build", "val", "ens"))
