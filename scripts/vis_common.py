"""Shared pieces for the CE6 orbit-visual plots: window orbits, HPOP propagation,
Earth-Moon rotating frame, lunar passes, plot style and saving.

The plot style is the one of ~/ciscluar/Change3 (SatObserver-MX dark palette, Menlo,
halo labels, 3960 px long side); `style`, `header`, `credit`, `save_fig` are taken from
its src/common.py so both projects render alike.
"""
import json, os, sys
from pathlib import Path

import numpy as np

sys.path.append(os.path.expanduser("~/ciscluar/hpop"))
import hpop_api as hpop  # noqa: E402
from astropy.time import Time  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
PLOTS = ROOT / "plots"
DATA = PLOTS / "data"
AU = 149597870.7
GM_E, GM_M = 398600.4418, 4902.800066
MU_EM = GM_M / (GM_E + GM_M)
R_HILL = 0.159                      # lunar Hill radius, Earth-Moon distance units
# V.rotating() is geocentric: Earth at 0, Moon at x = 1.  Libration points therefore sit at their
# barycentric values plus mu (L1 0.8369, L2 1.1557, L3 -1.0051 barycentric).
X_MOON = 1.0
LPTS = {"L1": 0.8369 + MU_EM, "L2": 1.1557 + MU_EM, "L3": -1.0051 + MU_EM}

# One entry per observing window that has a full orbit (README, "Orbits by time").
# anchor: multi-day arc, the fitted orbit is used as it is over the observed arc.  The other
# windows are 9-32 h arcs: their fitted states are too weak to pin a trajectory through the
# next lunar pass, so only their astrometry is used (vis_build.py).
# amr: fitted SRP area/mass, m^2/kg (Cr = 1).
WINDOWS = [
    dict(key="jan", label="Dec 29 – Jan 6", fit="catch/A2_jan/fit/fo_out", anchor=True, amr=0.0),
    dict(key="feb", label="Jan 30 – Feb 6", fit="orbits/2026-01-30_to_02-06/best", anchor=True, amr=0.018),
    dict(key="mar", label="Feb 26 – Mar 6", fit="orbits/2026-02-26_to_03-06/best", anchor=True, amr=0.15),
    dict(key="may", label="May 2 – 4", fit="catch/A7_may/fit/fo_out", anchor=False, amr=0.0,
         obs="catch/A7_may/fit/obs_combined.txt"),
    dict(key="jul", label="Jul 5 – 6", fit="catch/A8_jul/fit/fo_out", anchor=False, amr=0.0,
         obs="catch/A8_jul/fit/obs_combined.txt"),
    dict(key="aug", label="Aug 1", fit="catch/A9_aug/fit/fo_out", anchor=False, amr=0.0,
         obs="catch/A9_aug/fit/obs_combined.txt"),
    dict(key="nov", label="Nov 22 – 30", fit="orbits/2026-11-22_to_11-30/best", anchor=True, amr=0.0),
]
# Windows fitted by scripts/custody.py (2026 Dec on) carry a manifest orbits/<window>/window.json and follow the
# hand-kept list in time order; a window replaced by a longer arc is marked superseded_by and skipped.
for _f in sorted((ROOT / "orbits").glob("*/window.json")):
    _m = json.load(open(_f))
    if not _m.get("superseded_by"):
        WINDOWS.append(dict(key=_m["key"], label=_m["label"], fit=_m["fit"], anchor=_m["anchor"], amr=_m["amr"]))
# Single-tracklet windows: plane only, no orbit; astrometry used in the same way.
TRACKLETS = [dict(key="apr", label="Apr 23", fit="catch/A6_apr/fit", obs="catch/A6_apr/fit/obs_combined.txt"),
             dict(key="oct", label="Oct 1", fit="catch/A10_oct/fit", obs="catch/A10_oct/fit/obs_combined.txt")]


def jd_tt(t):
    return Time(t, scale="utc").tt.jd if isinstance(t, str) else float(t)


def tt(jd):
    return Time(jd, format="jd", scale="tt")


def utc_str(jd, fmt="%Y-%m-%d %H:%M"):
    return tt(jd).utc.datetime.strftime(fmt)


def load_window(w):
    """Elements (full precision) + observation span of one window fit -> dict with the
    geocentric ICRF state (km, km/s) at the fit epoch (JD TT)."""
    o = next(iter(json.load(open(ROOT / w["fit"] / "elements.json"))["objects"].values()))
    el, ob = o["elements"], o["observations"]
    assert el["central body"] == "Earth" and el["frame"] == "J2000 equator"
    x = hpop.from_keplerian(el["a"] * AU, el["e"], el["i"], el["asc_node"], el["arg_per"], el["M"],
                            anomaly_type="mean")
    # fo gives obs times in UTC JD; keep everything else in TT
    to_tt = lambda j: Time(j, format="jd", scale="utc").tt.jd  # noqa: E731
    return dict(w, epoch=float(el["epoch"]), state=np.asarray(x, float), el=el,
                obs0=to_tt(ob["earliest_used"]), obs1=to_tt(ob["latest_used"]), nobs=ob["used"])


def force(amr=0.0):
    return dict(srp=amr > 0, amr=amr if amr > 0 else 0.02, cr=1.0)


def propagate(state, epoch, t0, t1, amr=0.0):
    """HPOP trajectory through `state` at `epoch` (JD TT), covering [t0, t1] (JD TT)."""
    return hpop.propagate(state, epoch, scale="tt", start=float(t0 - epoch), end=float(t1 - epoch), **force(amr))


def sample(traj, jd):
    """Geocentric ICRF state (N,6) and the Moon's geocentric state (N,6) at JD TT `jd`."""
    jd = np.atleast_1d(jd).astype(float)
    return traj.states(tt(jd)), moon_state(jd)


def moon_state(jd):
    """Moon geocentric ICRF state (N,6) at JD TT, from HPOP's kernel (de440s)."""
    jd = np.atleast_1d(jd).astype(float)
    return np.asarray(hpop.from_moon_icrf(np.zeros((jd.size, 6)), tt(jd)))


def rotating(r, ym, v=None):
    """Earth-Moon synodic frame: x to the Moon, z along the lunar orbit normal, in units of
    the instantaneous Earth-Moon distance (pulsating).  r (N,3) geocentric, ym (N,6) Moon."""
    rm, vm = ym[:, :3], ym[:, 3:]
    dm = np.linalg.norm(rm, axis=1)
    xh = rm / dm[:, None]
    zh = np.cross(rm, vm); zh /= np.linalg.norm(zh, axis=1)[:, None]
    yh = np.cross(zh, xh)
    R = np.stack([xh, yh, zh], 1)
    return np.einsum("nij,nj->ni", R, r) / dm[:, None]


def lunar_passes(jd, y, ym, dmax=80e3):
    """Local minima of the Moon distance below dmax -> list of (jd, d_km, index)."""
    d = np.linalg.norm(y[:, :3] - ym[:, :3], axis=1)
    k = np.where((d[1:-1] < d[:-2]) & (d[1:-1] <= d[2:]) & (d[1:-1] < dmax))[0] + 1
    out = []
    for i in k:                              # parabola through the three samples
        a, b, c = d[i - 1], d[i], d[i + 1]
        den = a - 2 * b + c
        s = 0.5 * (a - c) / den if den else 0.0
        out.append((jd[i] + s * (jd[i + 1] - jd[i]), b - 0.25 * (a - c) * s, i))
    return out


def elements(y):
    r, v = y[:, :3], y[:, 3:]
    rn = np.linalg.norm(r, axis=1); v2 = (v * v).sum(1)
    a = 1 / (2 / rn - v2 / GM_E)
    h = np.cross(r, v)
    ev = np.cross(v, h) / GM_E - r / rn[:, None]
    e = np.linalg.norm(ev, axis=1)
    inc = np.degrees(np.arccos(h[:, 2] / np.linalg.norm(h, axis=1)))
    node = np.degrees(np.arctan2(h[:, 0], -h[:, 1])) % 360
    return dict(a=a, e=e, i=inc, node=node, q=a * (1 - e), Q=a * (1 + e))


# ---------------------------------------------------------------- style (Change3 look)
sys.path.insert(0, str(Path.home() / "ciscluar/Change3/src"))
import common as C3  # noqa: E402  (Change3/src/common.py: style, header, credit, save_fig)

style, header, save_fig = C3.style, C3.header, C3.save_fig
DATA_CREDIT = "MPC NEOCP, ATLAS (CATCH/SBN) astrometry · orbits Find_Orb + HPOP, JPL DE440"


def credit(fig, extra=""):
    C3.credit(fig, extra=extra, data=DATA_CREDIT)
