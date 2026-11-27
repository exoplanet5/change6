#!/usr/bin/env python
"""Compare measured ATLAS positions (measure_atlas *_meas.csv) with reported
80-col astrometry of the same exposures (same site, |dt| < 30 s). The
reported point is moved to our mid-time with the local tracklet rate.

    compare_reported.py meas1.csv[,meas2.csv] obsfile_glob [...]
"""
import csv, sys, glob
import numpy as np
sys.path.insert(0, "/Users/mickey/solarsystem/ATALS-data")
from catch_atlas.ephem import read_obs

meas = [r for f in sys.argv[1].split(",") for r in csv.DictReader(open(f)) if r.get("ra")]
obs = read_obs([p for g in sys.argv[2:] for p in glob.glob(g)])
rows = []
for r in meas:
    jd = float(r["mjd_mid"]) + 2400000.5
    same = sorted([o for o in obs if o["code"] == r["code"]], key=lambda o: o["jd"])
    if not same:
        continue
    k = int(np.argmin([abs(o["jd"] - jd) for o in same]))
    o = same[k]
    dt = (jd - o["jd"]) * 86400
    if abs(dt) > 30:
        continue
    # rate from neighbouring reported obs of the same site-night
    nb = [p for p in same if p is not o and abs(p["jd"] - o["jd"]) < 0.1]
    if nb:
        p = min(nb, key=lambda p: abs(p["jd"] - o["jd"]))
        s = (p["jd"] - o["jd"]) * 86400
        rra = (p["ra"] - o["ra"]) / s; rde = (p["dec"] - o["dec"]) / s
    else:
        rra = rde = 0.0
    ra_r = o["ra"] + rra * dt; de_r = o["dec"] + rde * dt
    d_ra = (float(r["ra"]) - ra_r) * np.cos(np.radians(de_r)) * 3600
    d_de = (float(r["dec"]) - de_r) * 3600
    rate = np.hypot(rra * np.cos(np.radians(de_r)), rde) * 3600
    rows.append((r["code"], r["obsid"], o["desig"], dt, d_ra, d_de, float(r["mag"]), o["mag"], rate,
                 float(r["snr"]), r["flag"]))
print(f"{'code':4} {'obsid':15} {'desig':8} {'dt_s':>6} {'dRA\"':>6} {'dDec\"':>6} {'mag':>6} {'rep':>6} {'\"/s':>5} {'snr':>5} flag")
for x in rows:
    print(f"{x[0]:4} {x[1]:15} {x[2]:8} {x[3]:6.2f} {x[4]:6.2f} {x[5]:6.2f} {x[6]:6.2f} {x[7] or float('nan'):6.2f} {x[8]:5.2f} {x[9]:5.1f} {x[10]}")
if rows:
    a = np.array([[x[4], x[5]] for x in rows])
    print(f"n={len(rows)} mean dRA {a[:,0].mean():+.2f}\" dDec {a[:,1].mean():+.2f}\" rms {np.sqrt((a**2).sum(1).mean()):.2f}\"")
