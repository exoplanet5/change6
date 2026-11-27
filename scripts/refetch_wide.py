#!/usr/bin/env python
"""Re-fetch wider SBN cutouts (default 20') for accepted tracklet frames, so the
Gaia plate check has enough stars, and write run-like dirs that
measure_atlas.py can read:  <out>/<run>/matches.json + cutouts/.

    refetch_wide.py meas/CE6_tracklets.csv --runs catch --out meas/wide [--size 20]
"""
import argparse, csv, json, sys
from pathlib import Path

sys.path.insert(0, "/Users/mickey/solarsystem/ATALS-data")
from catch_atlas.fetch import download  # noqa: E402  (rate-limited, flock-shared SBN client)

ap = argparse.ArgumentParser()
ap.add_argument("tracklets")
ap.add_argument("--runs", default="catch")
ap.add_argument("--out", required=True)
ap.add_argument("--size", type=float, default=20.0, help="arcmin")
ap.add_argument("--all-clean", action="store_true", help="also frames rejected by the tracklet test")
a = ap.parse_args()

want = {}
for r in csv.DictReader(open(a.tracklets)):
    if r.get("tracklet") in ("tracklet", "pair", "single") or a.all_clean:
        want.setdefault(r["run"], {})[r["obsid"]] = r
for run, ids in want.items():
    ms = json.loads((Path(a.runs) / run / "matches.json").read_text())
    sel = []
    for m in ms:
        if m["obsid"] not in ids:
            continue
        r = ids[m["obsid"]]
        m = dict(m)
        m["cutout_fits_url"] = (f"{m['archive_url']}?ra={float(r['ra']):.6f}&dec={float(r['dec']):.6f}"
                                f"&size={a.size:.2f}arcmin&format=fits")
        m["in_frame"] = True
        sel.append(m)
    od = Path(a.out) / run
    od.mkdir(parents=True, exist_ok=True)
    done = download(sel, od, fmt="fits")
    (od / "matches.json").write_text(json.dumps(done, indent=1))
    print(f"{run}: {len(done)} wide cutouts -> {od}")
