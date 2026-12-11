#!/usr/bin/env python
"""Covariance clones of the adopted November orbit through the lunar passes of
2026 Nov 12 (backward) and Nov 26 (forward), with HPOP (gravity only, no maneuvers).

Reads orbits/2026-11-22_to_11-30/CE6_state_epoch2026-11-24.0TT.json (state_fo +
covariance_hpop_formal at Nov 24.0 TT). Writes checks/clones_summary.json and prints flyby distance/time spread, osculating
elements before/after, and the geocentric sky spread for follow-up planning.

    python scripts/nov_clones.py [--n 1000] [--scale 1.0]
"""
import argparse, json, os, sys
from pathlib import Path

import numpy as np

sys.path.append(os.path.expanduser("~/ciscluar/hpop"))
import hpop_api as hpop  # noqa: E402
from astropy.time import Time  # noqa: E402

from nov_paths import ROOT, CHECKS, STATE  # noqa: E402


def pct(x, q=(2.5, 16, 50, 84, 97.5)):
    return [float(v) for v in np.percentile(x, q)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=1000)
    ap.add_argument("--scale", type=float, default=1.0, help="covariance multiplier")
    a = ap.parse_args()
    S = json.load(open(STATE))
    x0 = np.array(S["state_fo"]); C = np.array(S["covariance_hpop_formal"]) * a.scale
    ep = Time(S["epoch_jd_tt"], format="jd", scale="tt")
    rng = np.random.default_rng(42)
    X = np.vstack([x0, rng.multivariate_normal(x0, C, a.n)])        # member 0 = nominal
    step = 900.0
    fw = hpop.propagate_many(X, ep, "2026-12-31", step_sec=step, scale="utc", srp=False, procs=9)
    bw = hpop.propagate_many(X, ep, "2026-11-05", step_sec=step, scale="utc", srp=False, procs=9)
    nom = hpop.propagate(x0, ep, scale="tt", start="2026-11-04", end="2027-01-01", srp=False)

    out = dict(n=a.n, cov_scale=a.scale, epoch=S["epoch_iso_tt"])
    for lab, R in (("forward", fw), ("backward", bw)):
        t = R["times"]; st = R["states"]
        rm = nom.states(t, "earth_icrf")[:, :3] - nom.states(t, "moon_icrf")[:, :3]   # geocentric Moon
        dm = np.linalg.norm(st[:, :, :3] - rm[None], axis=2)                          # (N, T)
        windows = [("2026-11-25T12:00", "2026-11-27T12:00"), ("2026-12-08T00:00", "2026-12-11T12:00"),
                   ("2026-12-21T12:00", "2026-12-25T12:00")] if lab == "forward" else \
                  [("2026-11-11T12:00", "2026-11-14T12:00")]
        for w0, w1 in windows:
            m = (t >= Time(w0)) & (t <= Time(w1))
            if not m.any():
                continue
            k = np.argmin(dm[:, m], axis=1)
            dmin = dm[:, m][np.arange(len(k)), k]; tmin = t[m][k]
            key = f"flyby_{w0[:10]}"
            out[key] = dict(nominal_km=float(dmin[0]), nominal_utc=tmin[0].iso[:16],
                            dist_km_pct=pct(dmin[1:]), time_h_pct=pct((tmin[1:].jd - tmin[0].jd) * 24))
            print(f"{lab} pass {w0[:10]}: nominal {dmin[0]/1e3:.1f}k km at {tmin[0].iso[:16]} UTC; "
                  f"clones 2.5/16/50/84/97.5% = {', '.join(f'{v/1e3:.1f}' for v in pct(dmin[1:]))}k km; "
                  f"time ±{np.std((tmin[1:].jd - tmin[0].jd) * 24) * 60:.0f} min")
        # osculating elements at checkpoints
        checks = ["2026-11-24T00:00", "2026-12-01T00:00", "2026-12-12T19:27", "2026-12-15T00:00", "2026-12-30T00:00"] \
            if lab == "forward" else ["2026-11-18T00:00", "2026-11-08T00:00"]
        for c in checks:
            j = int(np.argmin(np.abs((t - Time(c)).sec)))
            K = [hpop.to_keplerian(s) for s in st[:, j]]
            el = {q: np.array([kk[q] for kk in K]) for q in ("a", "e", "i", "raan")}
            r = st[:, j, :3]; u = r / np.linalg.norm(r, axis=1)[:, None]
            sep = np.degrees(np.arccos(np.clip(u[1:] @ u[0], -1, 1)))
            radec0 = (np.degrees(np.arctan2(u[0, 1], u[0, 0])) % 360, np.degrees(np.arcsin(u[0, 2])))
            P = 2 * np.pi * np.sqrt(el["a"] ** 3 / 398600.4418) / 86400
            out[f"elements_{c[:10]}"] = {q: [float(el[q][0]), float(np.std(el[q][1:]))] for q in el} | \
                dict(P_d=[float(P[0]), float(np.std(P[1:]))], geo_sep_deg_pct=pct(sep),
                     nominal_geo_radec_deg=radec0, r_km=float(np.linalg.norm(r[0])))
            print(f"  {c[:10]}: a {el['a'][0]:.0f}±{np.std(el['a'][1:]):.0f} km  e {el['e'][0]:.4f}±{np.std(el['e'][1:]):.4f}  "
                  f"i {el['i'][0]:.3f}±{np.std(el['i'][1:]):.3f}  Ω {el['raan'][0]:.3f}±{np.std(el['raan'][1:]):.3f}  "
                  f"P {P[0]:.2f}±{np.std(P[1:]):.2f} d   geocentric RA/Dec {radec0[0]/15:.2f}h {radec0[1]:+.1f}°, "
                  f"sky spread 50/84/97.5% {pct(sep)[2]*3600:.0f}/{pct(sep)[3]*3600:.0f}/{pct(sep)[4]*3600:.0f}\"")
    (CHECKS / f"clones_summary{'' if a.scale == 1 else f'_x{a.scale:g}'}.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
