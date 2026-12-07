#!/usr/bin/env python3
"""Validation pilots (2026-12-05): summary of one PeTar run directory (.build/val/pilot/<case>_<variant>).
Prints wall time, last Time: reached, cumulative physical energy error (absolute Error_cum, Error_cum / |Total| at
the start, and the largest |Error/Total| of one output interval), the slow-down energy error (absolute Error_cum and
the largest absolute Error of one output interval), |L| error, number of hard_large_energy dumps, 'Binary Merge' count,
and the last STIG_TS counters (make_kdiag.sh) when present."""
import glob, os, re, sys

def summary(d):
    out = {}
    tt = open(os.path.join(d, "time.txt")).read().split()
    out["wall"] = float(tt[1]); out["rc"] = int(tt[3])
    t_last, e0, ecum, emax_step, lerr = None, None, None, 0.0, None
    sd_cum, sd_max, ecum_abs = None, 0.0, None
    lines = open(os.path.join(d, "stdout"), errors="replace").read().splitlines()
    for i, l in enumerate(lines):
        if l.startswith("Time:"):
            t_last = float(l.split()[1])
        elif l.startswith("Physic:") and i + 1 < len(lines):
            f = l.split()
            if len(f) >= 5:
                try:
                    r, err, cum, tot = float(f[1]), float(f[2]), float(f[3]), float(f[4])
                except ValueError:
                    continue
                if e0 is None: e0 = tot
                ecum_abs = cum; ecum = cum / abs(e0); emax_step = max(emax_step, abs(r))
        elif l.startswith("Slowdown:"):
            f = l.split()
            try: sd_cum = float(f[3]); sd_max = max(sd_max, abs(float(f[2])))
            except (ValueError, IndexError): pass
        elif l.startswith("Angular Momentum:"):
            m = re.search(r"\|L\|err_cum:\s*(\S+)", l)
            if m: lerr = float(m.group(1))
    out.update(t=t_last, dE_cum_abs=ecum_abs, dE_cum=ecum, dE_step_max=emax_step, dEsd_cum_abs=sd_cum, dEsd_step_max_abs=sd_max, L_err_cum=lerr)
    out["n_large_dump"] = len(glob.glob(os.path.join(d, "hard_large_energy.*")))
    err = open(os.path.join(d, "stderr"), errors="replace").read()
    out["mergers"] = err.count("Binary Merge")
    ts = [l for l in err.splitlines() if l.startswith("STIG_TS")]
    if ts:
        f = ts[-1].split(); c = dict(zip(f[2::2], f[3::2]))
        n = int(c["secant"]) + int(c["fallback_kappa"]) + int(c["fallback_energy"])
        out["ts_time"] = float(f[1]); out["ar_calls"] = n
        out["frac_fallback_kappa"] = int(c["fallback_kappa"]) / n if n else float("nan")
        out["kappa_max"] = float(c["kappa_max"]); out["frac_fallback_energy"] = int(c["fallback_energy"]) / n if n else float("nan")
    return out

if __name__ == "__main__":
    for d in sys.argv[1:]:
        s = summary(d)
        print(os.path.basename(d.rstrip("/")), " ".join(f"{k}={v:.4g}" if isinstance(v, float) else f"{k}={v}" for k, v in s.items()))
