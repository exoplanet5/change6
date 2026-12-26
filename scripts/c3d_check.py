"""Check the cislunar 3D page's own arithmetic against HPOP and astropy.

The page interpolates the exported track (cubic Hermite) and does its own Earth orientation (IAU 1976
precession, mean sidereal time, UT1 = UTC) and topocentric geometry in page/src/c3d/js.  This script runs
those modules in node and compares, at random times and several sites:
  1. the orbiter's geocentric position with the re-propagated trajectory of c3d_export.py (HPOP);
  2. the Moon and the Sun with DE440s;
  3. altitude / azimuth and the J2000 topocentric RA / Dec with astropy (IERS Earth orientation, no refraction).

  ~/.venvs/astro313/bin/python scripts/c3d_check.py        (needs node 18+; set $NODE to choose one)
"""
import json, os, shutil, subprocess, sys
from pathlib import Path

import numpy as np
import astropy.units as u
from astropy.coordinates import AltAz, CartesianRepresentation, EarthLocation, GCRS, SkyCoord
from astropy.time import Time

sys.path.insert(0, str(Path(__file__).resolve().parent))
import vis_common as V  # noqa: E402
import c3d_export as X  # noqa: E402

SRC = V.ROOT / "page/src/c3d"
SITES = [("Xinglong", 40.396, 117.577), ("Rio Hurtado", -30.471, -70.765), ("Haleakala", 20.707, -156.257), ("Sutherland", -32.380, 20.811)]
JS = r"""
import { readFileSync } from 'node:fs';
import { Ephem } from '%(src)s/js/ephem.js';
import * as A from '%(src)s/js/astro.js';
const eph = new Ephem(JSON.parse(readFileSync('%(src)s/data/ce6_ephem.json', 'utf8')));
const q = JSON.parse(readFileSync(0, 'utf8')), out = [];
for (const [t, lat, lon] of q) {
  const site = A.makeSite(lat, lon, 0), Q = A.earthRotation(t), c0 = eph.ce6(t), tau = A.look(site, Q, c0).range / A.C_KMS;
  const pick = l => [l.alt, l.az, l.ra, l.dec, l.range];
  out.push({ ce6: Array.from(c0), moon: Array.from(eph.moon(t)), sun: Array.from(eph.sun(t)), tau,
    lce6: pick(A.look(site, Q, eph.ce6(t - tau * 1000), {})), lmoon: pick(A.look(site, Q, eph.moon(t), {})), lsun: pick(A.look(site, Q, eph.sun(t), {})) });
}
console.log(JSON.stringify(out));
"""


def node():
    """A node that runs and is 18 or newer.  Existing is not enough: on 2026-12-26 Homebrew's node@22 was there but could
    not load its libsimdjson after a simdjson upgrade, and the default node (v26) was the one that worked."""
    for c in (os.environ.get("NODE"), shutil.which("node"), "/opt/homebrew/opt/node@22/bin/node"):
        if not c or not Path(c).exists():
            continue
        r = subprocess.run([c, "--version"], capture_output=True, text=True)
        if r.returncode == 0 and int(r.stdout.strip().lstrip("v").split(".")[0]) >= 18:
            return c
    raise SystemExit("no working node >= 18 found (set $NODE)")


def main():
    rng = np.random.default_rng(6)
    D = json.load(open(SRC / "data/ce6_ephem.json"))
    t0, t1 = D["meta"]["t0_ms"], D["meta"]["t1_ms"]
    fb = D["flyby"]["t_ms"]
    ts = np.concatenate([rng.uniform(t0 + 3.6e6, t1 - 3.6e6, 300), fb + rng.uniform(-6, 6, 60) * 3.6e6, [fb]])
    ts = np.round(ts)
    q = [[float(t), *SITES[i % len(SITES)][1:]] for i, t in enumerate(ts)]
    js = SRC / "_check.mjs"
    js.write_text(JS % dict(src=str(SRC)))
    try:
        r = subprocess.run([node(), str(js)], input=json.dumps(q), capture_output=True, text=True, check=True)
    finally:
        js.unlink()
    R = json.loads(r.stdout)
    tm = Time(ts / 1000.0, format="unix", scale="utc"); jd = tm.tt.jd

    # 1, 2: positions
    pin, I, Y = X.pieces_insertion(X.grid(X.UTC0, X.UTC1, X.STEP)[1][0])
    pieces = pin + X.pieces_year(Y, jd.max() + 0.05)
    y = X.sample(pieces, jd); ym = V.moon_state(jd); ys = X.sun_state(jd)
    dce = np.linalg.norm(np.array([r["ce6"][:3] for r in R]) - y[:, :3], axis=1)
    dv = np.linalg.norm(np.array([r["ce6"][3:] for r in R]) - y[:, 3:], axis=1) * 1e3
    dmo = np.linalg.norm(np.array([r["moon"][:3] for r in R]) - ym[:, :3], axis=1)
    dsu = np.linalg.norm(np.array([r["sun"][:3] for r in R]) - ys[:, :3], axis=1)
    near = np.abs(ts - fb) < 7 * 3.6e6
    burn = np.array([np.min(np.abs(t - np.array([b["t_ms"] for b in D["burns"]]))) < 3.6e6 for t in ts])
    print(f"orbiter position, page vs HPOP: median {np.median(dce):.3f} km, max {dce[~burn].max():.3f} km away from burns "
          f"({dce[near].max():.3f} km within 6 h of the flyby; {dce[burn].max() if burn.any() else 0:.3f} km in an hour holding a burn)")
    print(f"orbiter velocity: median {np.median(dv):.4f} m/s, max {dv[~burn].max():.3f} m/s away from burns")
    print(f"Moon: max {dmo.max():.3f} km;  Sun: max {dsu.max():.1f} km")

    # 3: topocentric, against astropy
    worst = dict(alt=0.0, az=0.0, radec=0.0)
    for name, key, src in (("orbiter", "lce6", None), ("Moon", "lmoon", ym), ("Sun", "lsun", ys)):
        dalt, daz, dsky = [], [], []
        for i, (t, lat, lon) in enumerate(q):
            loc = EarthLocation.from_geodetic(lon * u.deg, lat * u.deg, 0 * u.m)
            tt_ = tm[i]
            if src is None:
                r_ = X.sample(pieces, np.array([(tt_ - R[i]["tau"] * u.s).tt.jd]))[0, :3]
            else:
                r_ = src[i, :3]
            g = SkyCoord(GCRS(CartesianRepresentation(r_ * u.km), obstime=tt_))
            aa = g.transform_to(AltAz(obstime=tt_, location=loc, pressure=0 * u.hPa))
            alt, az, ra, dec, rng_ = R[i][key]
            dalt.append((alt - aa.alt.deg) * 3600); daz.append(((az - aa.az.deg + 180) % 360 - 180) * np.cos(np.radians(alt)) * 3600)
            ps, _ = loc.get_gcrs_posvel(tt_)
            d = r_ - ps.xyz.to_value(u.km)
            ra0 = np.degrees(np.arctan2(d[1], d[0])) % 360; dec0 = np.degrees(np.arctan2(d[2], np.hypot(d[0], d[1])))
            dsky.append(np.hypot(((ra - ra0 + 180) % 360 - 180) * np.cos(np.radians(dec0)), dec - dec0) * 3600)
        dalt, daz, dsky = map(np.abs, map(np.array, (dalt, daz, dsky)))
        print(f"{name:8s} alt {np.median(dalt):5.1f}\" median, {dalt.max():5.1f}\" max;  az·cos(alt) {np.median(daz):5.1f}\", {daz.max():5.1f}\";  "
              f"J2000 RA/Dec {np.median(dsky):6.3f}\", {dsky.max():6.3f}\"")
        worst = dict(alt=max(worst["alt"], dalt.max()), az=max(worst["az"], daz.max()), radec=max(worst["radec"], dsky.max() if name != "Sun" else 0))
    ok = dce[~burn].max() < 2.0 and dmo.max() < 1.0 and worst["alt"] < 60 and worst["az"] < 60 and worst["radec"] < 3
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
