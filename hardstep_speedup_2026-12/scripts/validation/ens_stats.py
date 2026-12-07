#!/usr/bin/env python3
"""Validation levels 3/4 (2026-12-06): statistical tests for the A / A' / B ensembles.

Every item compares B (ALL) with A (ORIGINAL) and, as the null reference, A' (ORIGINAL with a last-digit change of r_out,
or of the impact parameter in L3) with A. Groups share the initial conditions per index i, so A_i, A'_i, B_i are paired.

Tests (two-sided):
  scalar   per-run scalars: Mann-Whitney U and Anderson-Darling k-sample (both reported, the smaller p is used);
           effect = |AUC - 0.5| (Mann-Whitney common-language effect size)
  signed   per-run signed errors: paired Wilcoxon signed-rank of B_i - A_i; effect = |median(B_i - A_i)|
  count    counts per run: exact Poisson test of the totals (conditional binomial) and Mann-Whitney of the per-run
           counts (negative-binomial-robust); the larger p is used; effect = |total_B / total_A - 1|
  pooled   pooled distributions: KS and Kuiper (the smaller p); effect = KS D
  curve    curves on a common time grid (runs x times): bootstrap distance of Anders et al. (2009 style): D = RMS over
           time of (mean_B - mean_A) / sqrt(var_A/n + var_B/n); p from 2000 label permutations within the pairs
           (sign flips of the paired differences); effect = D
  table    outcome tables: chi-square contingency (Fisher-free); effect = max |fraction_B - fraction_A|
Holm correction over all items of a set (B vs A p values). Pass: p_Holm(B vs A) > 0.01 AND effect(B vs A) <= the 95 %
bootstrap upper bound of effect(A' vs A) (indices resampled with replacement, 1000 draws; for pooled values the runs
or scatterings are resampled). An item whose B-vs-A effect exceeds that bound but has p_Holm > 0.01 is reported as
"effect > null" (fail of the second condition)."""
import numpy as np
from scipy import stats

RNG = np.random.default_rng(20261206)
NBOOT = 1000


def kuiper(x, y):
    x = np.sort(np.asarray(x, float)); y = np.sort(np.asarray(y, float))
    z = np.concatenate([x, y])
    cx = np.searchsorted(x, z, side="right") / len(x); cy = np.searchsorted(y, z, side="right") / len(y)
    V = np.max(cx - cy) + np.max(cy - cx)
    ne = len(x) * len(y) / (len(x) + len(y))
    lam = (np.sqrt(ne) + 0.155 + 0.24 / np.sqrt(ne)) * V
    if lam < 0.4: return V, 1.0
    j = np.arange(1, 101)
    p = 2 * np.sum((4 * j ** 2 * lam ** 2 - 1) * np.exp(-2 * j ** 2 * lam ** 2))
    return V, float(min(max(p, 0.0), 1.0))


def _clean(v):
    v = np.asarray(v, float); return v[np.isfinite(v)]


def eff_scalar(a, b):
    a, b = _clean(a), _clean(b)
    if len(a) == 0 or len(b) == 0: return np.nan
    u = stats.mannwhitneyu(b, a, alternative="two-sided").statistic
    return abs(u / (len(a) * len(b)) - 0.5)


def p_scalar(a, b):
    a, b = _clean(a), _clean(b)
    if len(a) < 2 or len(b) < 2 or (np.all(a == a[0]) and np.all(b == a[0])): return 1.0, "MW/AD n/a"
    pm = stats.mannwhitneyu(b, a, alternative="two-sided").pvalue
    try:
        pa = stats.anderson_ksamp([a, b], method=stats.PermutationMethod(n_resamples=999, random_state=1)).pvalue
    except Exception:
        pa = stats.anderson_ksamp([a, b]).significance_level
    return float(min(pm, pa)), "MW %.3g AD %.3g" % (pm, pa)


def eff_signed(a, b):
    d = np.asarray(b, float) - np.asarray(a, float); d = d[np.isfinite(d)]
    return abs(np.median(d)) if len(d) else np.nan


def p_signed(a, b):
    d = np.asarray(b, float) - np.asarray(a, float); d = d[np.isfinite(d)]
    if len(d) < 2 or np.all(d == 0): return 1.0, "Wilcoxon n/a"
    p = stats.wilcoxon(d).pvalue
    return float(p), "Wilcoxon %.3g" % p


def eff_count(a, b):
    sa, sb = np.sum(a), np.sum(b)
    return abs(sb / sa - 1) if sa > 0 else (0.0 if sb == 0 else np.inf)


def p_count(a, b):
    sa, sb = int(np.sum(a)), int(np.sum(b))
    pp = stats.binomtest(sb, sa + sb, len(b) / (len(a) + len(b))).pvalue if sa + sb > 0 else 1.0
    pm = p_scalar(a, b)[0]
    return float(max(pp, pm)), "Poisson %.3g MW %.3g (totals %d vs %d)" % (pp, pm, sa, sb)


def eff_pooled(a, b):
    a, b = _clean(a), _clean(b)
    if len(a) == 0 or len(b) == 0: return np.nan
    return stats.ks_2samp(a, b).statistic


def p_pooled(a, b):
    a, b = _clean(a), _clean(b)
    if len(a) < 2 or len(b) < 2: return 1.0, "KS/Kuiper n/a"
    pk = stats.ks_2samp(a, b).pvalue; V, pv = kuiper(a, b)
    return float(min(pk, pv)), "KS %.3g Kuiper %.3g (n %d / %d)" % (pk, pv, len(a), len(b))


def curve_dist(A, B):
    A = np.asarray(A, float); B = np.asarray(B, float)
    n = min(len(A), len(B))
    va = np.nanvar(A, axis=0, ddof=1) / n; vb = np.nanvar(B, axis=0, ddof=1) / n
    s = np.sqrt(va + vb); s[s == 0] = np.inf
    return float(np.sqrt(np.nanmean(((np.nanmean(B, 0) - np.nanmean(A, 0)) / s) ** 2)))


def eff_curve(A, B): return curve_dist(A, B)


def p_curve(A, B):
    A = np.asarray(A, float); B = np.asarray(B, float)
    D0 = curve_dist(A, B); n = len(A); cnt = 0
    for _ in range(2000):
        f = RNG.random(n) < 0.5
        A2 = np.where(f[:, None], B, A); B2 = np.where(f[:, None], A, B)
        cnt += curve_dist(A2, B2) >= D0
    p = (cnt + 1) / 2001
    return float(p), "bootstrap distance D %.3g, permutation p %.3g" % (D0, p)


def eff_table(a, b, cats):
    fa = np.array([np.mean(np.asarray(a) == c) for c in cats]); fb = np.array([np.mean(np.asarray(b) == c) for c in cats])
    return float(np.max(np.abs(fb - fa)))


def p_table(a, b, cats):
    t = np.array([[np.sum(np.asarray(a) == c) for c in cats], [np.sum(np.asarray(b) == c) for c in cats]])
    t = t[:, t.sum(0) > 0]
    if t.shape[1] < 2: return 1.0, "chi2 n/a (one outcome)"
    p = stats.chi2_contingency(t).pvalue
    return float(p), "chi2 %.3g, counts A %s B %s" % (p, t[0].tolist(), t[1].tolist())


KIND = {"scalar": (p_scalar, eff_scalar), "signed": (p_signed, eff_signed), "count": (p_count, eff_count),
        "pooled": (p_pooled, eff_pooled), "curve": (p_curve, eff_curve)}


def null_bound(kind, A, Ap, pooled_units=None, cats=None):
    """95 % bootstrap upper bound of effect(A' vs A); paired indices resampled (pooled: per-run lists resampled)."""
    vals = []
    n = len(A)
    for _ in range(NBOOT):
        idx = RNG.integers(0, n, n)
        if kind == "pooled" and isinstance(A, np.ndarray):   # one value per unit (NaN = not applicable)
            vals.append(eff_pooled(A[idx], Ap[idx]))
        elif kind == "pooled":
            a = np.concatenate([A[i] for i in idx]) if len(idx) else []; ap = np.concatenate([Ap[i] for i in idx])
            vals.append(eff_pooled(a, ap))
        elif kind == "table":
            vals.append(eff_table(np.asarray(A)[idx], np.asarray(Ap)[idx], cats))
        elif kind == "curve":
            vals.append(eff_curve(np.asarray(A)[idx], np.asarray(Ap)[idx]))
        else:
            vals.append(KIND[kind][1](np.asarray(A, float)[idx], np.asarray(Ap, float)[idx]))
    vals = np.asarray(vals, float); vals = vals[np.isfinite(vals)]
    return float(np.quantile(vals, 0.95)) if len(vals) else np.nan


def evaluate(items):
    """items: list of dict(name, kind, A, Ap, B[, cats]); A/Ap/B per run (pooled: list of arrays per run).
    Returns rows with p values, Holm-corrected p, effects, null bound and verdict."""
    rows = []
    for it in items:
        k = it["kind"]; A, Ap, B = it["A"], it["Ap"], it["B"]
        if k == "pooled":
            a, ap, b = (x if isinstance(x, np.ndarray) else (np.concatenate(x) if len(x) else np.array([])) for x in (A, Ap, B))
            p, txt = p_pooled(a, b); pn, _ = p_pooled(a, ap)
            e, en = eff_pooled(a, b), eff_pooled(a, ap)
        elif k == "table":
            p, txt = p_table(A, B, it["cats"]); pn, _ = p_table(A, Ap, it["cats"])
            e, en = eff_table(A, B, it["cats"]), eff_table(A, Ap, it["cats"])
        else:
            pf, ef = KIND[k]
            p, txt = pf(A, B); pn, _ = pf(A, Ap)
            e, en = ef(A, B), ef(A, Ap)
        bound = null_bound(k, A, Ap, cats=it.get("cats"))
        rows.append(dict(name=it["name"], kind=k, p=p, p_null=pn, eff=e, eff_null=en, bound=bound, txt=txt,
                         nA=len(A), nB=len(B)))
    # Holm over B-vs-A p values
    m = len(rows); order = np.argsort([r["p"] for r in rows]); run = 0.0
    for rank, i in enumerate(order):
        run = max(run, min(1.0, (m - rank) * rows[i]["p"])); rows[i]["p_holm"] = run
    for r in rows:
        ok_p = r["p_holm"] > 0.01
        ok_e = not (np.isfinite(r["eff"]) and np.isfinite(r["bound"]) and r["eff"] > r["bound"])
        r["verdict"] = "pass" if (ok_p and ok_e) else ("FAIL p" if not ok_p else "effect > null")
    return rows


def table(rows, title):
    out = ["### " + title, "", "| item | test | p (B vs A) | p Holm | p (A' vs A) | effect B vs A | effect A' vs A | null 95 % bound | verdict |",
           "| --- | --- | --- | --- | --- | --- | --- | --- | --- |"]
    for r in rows:
        out.append("| %s | %s | %.3g | %.3g | %.3g | %.3g | %.3g | %.3g | %s |" % (
            r["name"], r["txt"], r["p"], r["p_holm"], r["p_null"], r["eff"], r["eff_null"], r["bound"], r["verdict"]))
    n_fail = sum(r["verdict"] != "pass" for r in rows)
    out.append(""); out.append("%d items, %d pass, %d not pass." % (len(rows), len(rows) - n_fail, n_fail)); out.append("")
    return "\n".join(out)
