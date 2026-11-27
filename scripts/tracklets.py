#!/usr/bin/env python
"""Accept ATLAS detections only as self-consistent tracklets.

Input: measure_atlas *_cands.csv (every clean trail candidate in every frame,
fixed-shape astrometry).  Per site-night, work with the offset from the fo
prediction (dRA*cosDec, dDec); a real target's offset is constant or drifts
slowly and linearly through the night, while unrelated sources are not.
Search all candidate pairs from different frames as seeds, collect at most
one candidate per frame within --tol (+3x centroid error) of the seed line,
refit, and keep the largest consistent set.  Accept:

  tracklet  >= 3 frames, mag spread <= --dmag
  pair      2 frames, both S/N >= 6, |dmag| <= 0.6, offset within 3 sigma + 2"

and always require the median mag inside --mag-range and the offset within
--k-sigma * sigma + 5" of the prediction.

Writes <out>/<label>_tracklets.csv and <out>/<label>.obs (MPC 80 col).

    tracklets.py meas/*_cands.csv --out meas --label CE6_atlas
"""
import argparse, csv, itertools, math, sys
from pathlib import Path
import numpy as np
from astropy.time import Time

sys.path.insert(0, str(Path(__file__).parent))
from measure_atlas import mpc_line  # noqa: E402

LON = {"T05": -156.257, "T08": -155.576, "M22": 20.811, "W68": -70.732}


def best_track(c, tol, max_drift):
    """c: list of candidate dicts (one site-night). Returns list of indices."""
    t = np.array([float(x["mjd_mid"]) for x in c]) * 24.0
    x = np.array([float(v["off_ra"]) for v in c]); y = np.array([float(v["off_dec"]) for v in c])
    ce = np.array([float(v["cen_err"]) for v in c])
    fr = np.array([v["obsid"] for v in c])
    best, best_res = [], np.inf
    for i, j in itertools.combinations(range(len(c)), 2):
        if fr[i] == fr[j] or abs(t[j] - t[i]) < 1e-4:
            continue
        vx = (x[j] - x[i]) / (t[j] - t[i]); vy = (y[j] - y[i]) / (t[j] - t[i])
        if math.hypot(vx, vy) > max_drift:
            continue
        for _ in range(2):
            px = x[i] + vx * (t - t[i]) if _ == 0 else cx[0] + cx[1] * (t - tm)
            py = y[i] + vy * (t - t[i]) if _ == 0 else cy[0] + cy[1] * (t - tm)
            res = np.hypot(x - px, y - py)
            ok = res < tol + 3 * ce
            # one candidate per frame: the closest to the line
            members = []
            for f in np.unique(fr[ok]):
                k = np.where(ok & (fr == f))[0]
                members.append(int(k[np.argmin(res[k])]))
            if len(members) < 2:
                break
            tm = t[members].mean()
            A = np.c_[np.ones(len(members)), t[members] - tm]
            cx, *_ = np.linalg.lstsq(A, x[members], rcond=None)
            cy, *_ = np.linalg.lstsq(A, y[members], rcond=None)
        else:
            if math.hypot(cx[1], cy[1]) > max_drift:
                continue
            px = cx[0] + cx[1] * (t - tm); py = cy[0] + cy[1] * (t - tm)
            r = np.hypot(x - px, y - py)[members].sum()
            if len(members) > len(best) or (len(members) == len(best) and r < best_res):
                best, best_res = sorted(members, key=lambda k: t[k]), r
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cands", nargs="+")
    ap.add_argument("--out", required=True)
    ap.add_argument("--label", required=True)
    ap.add_argument("--desig", default="CE6ATLS")
    ap.add_argument("--min-snr", type=float, default=5.0)
    ap.add_argument("--tol", type=float, default=1.5, help="arcsec")
    ap.add_argument("--max-drift", type=float, default=30.0, help="offset drift limit, arcsec/hour")
    ap.add_argument("--dmag", type=float, default=1.0)
    ap.add_argument("--mag-range", type=float, nargs=2, default=(16.0, 19.8))
    ap.add_argument("--k-sigma", type=float, default=5.0)
    a = ap.parse_args()

    cand, seen = [], set()
    for f in a.cands:
        for r in csv.DictReader(open(f)):
            key = (r["obsid"], round(float(r["ra"]), 6), round(float(r["dec"]), 6))
            if key in seen or float(r["snr"]) < a.min_snr:
                continue
            seen.add(key)
            cand.append(r)
    groups = {}
    for r in cand:
        night = math.floor(float(r["mjd_mid"]) + LON.get(r["code"], 0) / 360 - 0.5)
        groups.setdefault((r["code"], night), []).append(r)

    accepted, report = [], []
    for (code, night), g in sorted(groups.items(), key=lambda kv: (kv[0][1], kv[0][0])):
        g.sort(key=lambda r: float(r["mjd_mid"]))
        nfr = len({r["obsid"] for r in g})
        idx = best_track(g, a.tol, a.max_drift) if nfr > 1 else []
        mags = np.array([float(g[k]["mag"]) for k in idx]) if idx else np.array([])
        offs = [math.hypot(float(g[k]["off_ra"]), float(g[k]["off_dec"])) for k in idx]
        sig = [float(g[k]["sigma_arcsec"]) for k in idx]
        status, why = "rejected", ""
        if len(idx) >= 3:
            status = "tracklet"
            if np.ptp(mags) > a.dmag + 0.3 * (len(idx) > 4):
                status, why = "rejected", f"mag spread {np.ptp(mags):.1f}"
        elif len(idx) == 2:
            ok = (all(float(g[k]["snr"]) >= 6 for k in idx) and abs(mags[0] - mags[1]) <= 0.6
                  and all(o < 3 * s_ + 2 for o, s_ in zip(offs, sig)))
            status, why = ("pair", "") if ok else ("rejected", "pair test")
        elif nfr >= 1:
            why = "no consistent pair"
        if status != "rejected":
            mm = float(np.median(mags))
            if not (a.mag_range[0] <= mm <= a.mag_range[1]):
                status, why = "rejected", f"mag {mm:.1f} out of range"
            elif any(o > a.k_sigma * s_ + 5 for o, s_ in zip(offs, sig)):
                status, why = "rejected", "offset > k sigma"
        date = Time(night + 1 - LON.get(code, 0) / 360, format="mjd").iso[:10]  # ~local midnight, UTC date
        for k, r in enumerate(g):
            r["tracklet"] = status if k in idx else "-"
            r["night_utc"] = date
            report.append(r)
        if status != "rejected":
            accepted += [g[k] for k in idx]
        if idx or nfr > 1:
            print(f"{date} {code}  {nfr} frames/{len(g)} cand -> {status:8s} {len(idx)} frames "
                  f"off {np.mean([float(g[k]['off_ra']) for k in idx]) if idx else np.nan:+8.1f} "
                  f"{np.mean([float(g[k]['off_dec']) for k in idx]) if idx else np.nan:+8.1f}\"  "
                  f"sig {np.median([float(r['sigma_arcsec']) for r in g]):7.1f}\"  "
                  f"mag {np.median(mags) if len(mags) else np.nan:5.2f}  {why}")

    out = Path(a.out)
    keys = list(dict.fromkeys(k for r in report for k in r))
    with open(out / f"{a.label}_tracklets.csv", "w", newline="") as f:
        w = csv.DictWriter(f, keys); w.writeheader(); w.writerows(report)
    with open(out / f"{a.label}.obs", "w") as f:
        for r in sorted(accepted, key=lambda r: float(r["mjd_mid"])):
            f.write(mpc_line(a.desig, float(r["mjd_mid"]), float(r["ra"]), float(r["dec"]), float(r["mag"]),
                             r.get("filter") or "o", r["code"]) + "\n")
    print(f"{len(accepted)} accepted obs on {len({(r['code'], r['night_utc']) for r in accepted})} site-nights "
          f"({len(cand)} candidates) -> {out}/{a.label}.obs")


if __name__ == "__main__":
    main()
