#!/usr/bin/env python
"""For frames ATLAS reported: our offset from the fo prediction vs ATLAS's offset
from the same prediction (arcsec, RA*cosDec / Dec), so either can be judged
against the smooth orbit fitted to all stations."""
import csv, glob, json, sys
import numpy as np
sys.path.insert(0, "/Users/mickey/solarsystem/ATALS-data")
from catch_atlas.ephem import read_obs
obs = read_obs(glob.glob("obs/apparition_*.txt"))
ours, theirs = [], []
print(f"{'obsid':15} {'rep':8} {'ours dRA':>8} {'dDec':>6} {'ATLAS dRA':>9} {'dDec':>6}  snr  flag")
for run in sys.argv[1:]:
    ms = {m["obsid"]: m for m in json.load(open(f"catch/{run}/matches.json"))}
    for r in csv.DictReader(open(f"meas/{run}_meas.csv")):
        m = ms[r["obsid"]]
        if not m.get("reported") or not r.get("ra"):
            continue
        jd = float(r["mjd_mid"]) + 2400000.5
        o = min([o for o in obs if o["code"] == m["code"]], key=lambda o: abs(o["jd"] - jd))
        # prediction at our mid time = catch mid prediction + rate * dt
        dt = float(r["dt_catch_s"]); span = (m["mjd_stop"] - m["mjd_start"]) * 86400
        pra = m["ra"] + (m["ra_stop"] - m["ra_start"]) / span * dt
        pde = m["dec"] + (m["dec_stop"] - m["dec_start"]) / span * dt
        # ATLAS point moved to our mid time with the predicted rate
        dto = (jd - o["jd"]) * 86400
        ora = o["ra"] + (m["ra_stop"] - m["ra_start"]) / span * dto
        ode = o["dec"] + (m["dec_stop"] - m["dec_start"]) / span * dto
        c = np.cos(np.radians(pde))
        a = ((float(r["ra"]) - pra) * c * 3600, (float(r["dec"]) - pde) * 3600)
        b = ((ora - pra) * c * 3600, (ode - pde) * 3600)
        print(f"{r['obsid']:15} {m['reported']:8} {a[0]:8.2f} {a[1]:6.2f} {b[0]:9.2f} {b[1]:6.2f}  {float(r['snr']):4.1f} {r['flag']}")
        if not any(k in r["flag"] for k in ("shape", "on_star", "low_snr")):
            ours.append(a); theirs.append(b)
ours, theirs = np.array(ours), np.array(theirs)
print(f"clean n={len(ours)}: rms about the fo orbit  ours {np.sqrt((ours**2).sum(1).mean()):.2f}\"  ATLAS {np.sqrt((theirs**2).sum(1).mean()):.2f}\"")
