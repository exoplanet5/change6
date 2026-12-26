"""Ephemeris and event data for the cislunar 3D page (index.html at the repository root).

One geocentric ICRF track of the Chang'e 6 orbiter from 2025 Nov 9 to the end of the year solution's prediction
(UTC1 below: dv_solve.pred_end, a month past the last observation; 2027 Feb 1 since the 2026-12-26 update), on a uniform
1-hour grid plus a 2-minute grid round the 2025 Dec 12 lunar flyby, with the Moon and the Sun on the
same grid (DE440s through HPOP).  Nothing is fitted here: the saved solutions are re-propagated.

  2025 Nov 9  - Nov 28   insertion fit (dyn_insertion.py) carried backward from its Nov 28.0 state.
                         Back-propagation, no data; Nov 8 is the maneuver date on Bill Gray's page.
  2025 Nov 28 - Dec 29   insertion fit: three burns and the ballistic flyby (insertion.npz).
  2025 Dec 29 - last observation   year solution (dv_solve.py): node states X and burns (year_traj_dv0.1.npz).
  last observation - UTC1          the last piece of the year solution carried on with no burn (prediction).

If scripts/custody.py has written orbits/custody/check.json and forecast.json, a short summary of the last
recovery and of the prediction's spread goes into the data as `custody` (the page's ? panel prints it).

Each piece is re-integrated from a saved state with the force model of the script that made it and
checked against the saved hourly samples.  Output: page/src/c3d/data/ce6_ephem.json.

  ~/.venvs/astro313/bin/python scripts/c3d_export.py
"""
import base64, json, sys
from pathlib import Path

import numpy as np
import astropy.units as u
from astropy.time import Time

sys.path.insert(0, str(Path(__file__).resolve().parent))
import vis_common as V  # noqa: E402
from vis_common import hpop  # noqa: E402
import dv_solve  # noqa: E402

OUT = V.ROOT / "page/src/c3d/data/ce6_ephem.json"
def _year_end_utc():
    """End of the saved year solution (its prediction), to the second."""
    return (V.tt(float(np.load(V.DATA / "year_traj_dv0.1.npz")["jd"][-1])).utc + 0.5 * u.s).isot[:19]


UTC0, UTC1, STEP = "2025-11-09T00:00:00", _year_end_utc(), 3600.0
PATTERN_KM = 45e3                        # a predicted pass keeps the pattern if it is behind the Moon and closer than this
DENSE0, DENSE1, DSTEP = "2025-12-11T08:00:00", "2025-12-14T08:00:00", 120.0
RM = 1737.4
AMR_INSERTION = 0.01444238219665838      # m^2/kg: the year solution's SRP area/mass when the insertion fit was made and last
                                         # re-integrated (2026-12-09 solution); kept fixed so that later year solutions do not move it


def b64(a, dtype="<f4"):
    return base64.b64encode(np.ascontiguousarray(a, dtype=dtype).tobytes()).decode()


def ms(jd_tt):
    return float(np.round(V.tt(jd_tt).utc.unix * 1000.0))


def grid(utc0, utc1, step):
    n = int(round((Time(utc1, scale="utc") - Time(utc0, scale="utc")).to_value(u.s) / step)) + 1
    t = Time(utc0, scale="utc") + np.arange(n) * step * u.s
    return t, t.tt.jd


def pieces_insertion(t_first):
    """[(traj, ta, tb)] of the insertion fit from t_first to the start of the year solution."""
    I = np.load(V.DATA / "insertion.npz")
    Y = np.load(V.DATA / "year_traj_dv0.1.npz")
    # the insertion fit (dyn_insertion.py, 2026-11-27) was made before HPOP had Earth harmonics and planets (3a16d07):
    # both are switched off here so that its saved states reproduce its saved samples through the flyby
    force = dict(harmonics=True, earth_harmonics=False, planets=False, srp=True, amr=AMR_INSERTION, cr=1.0, rtol=1e-11, atol=1e-12)
    jd, y = I["jd"], I["y_joint"]
    edges = [t_first - 0.02, *map(float, I["burn_tt"]), float(Y["jd"][0])]
    # anchors: saved hourly samples inside each piece; the flyby piece starts two days before perilune
    want = [V.jd_tt("2025-11-28T00:00:00") - 69.184 / 86400, float(I["t_perilune"]) - 2.0,
            0.5 * (edges[2] + edges[3]), 0.5 * (edges[3] + edges[4])]
    out = []
    for a, b, w in zip(edges[:-1], edges[1:], want):
        k = int(np.argmin(np.abs(jd - w)))
        assert a < jd[k] < b
        tr = hpop.propagate(y[k], float(jd[k]), scale="tt", start=float(a - jd[k]) - 1e-3, end=float(b - jd[k]) + 1e-3, **force)
        m = (jd > a + 1e-6) & (jd < b - 1e-6)
        d = np.linalg.norm(tr.states(V.tt(jd[m]))[:, :3] - y[m, :3], axis=1)
        print(f"  insertion piece {V.utc_str(a)} - {V.utc_str(b)}: max |dr| vs saved samples {d.max():.4f} km", file=sys.stderr)
        out.append((tr, a, b))
    return out, I, Y


def pieces_year(Y, t_end):
    t, X, amr = Y["nodes"], Y["X"], float(Y["amr"])
    out = []
    worst = 0.0
    for j in range(len(t) - 1):
        end = float(t[j + 1]) if j + 2 < len(t) else t_end
        tr = hpop.propagate(X[j], float(t[j]), scale="tt", end=float(end - t[j]) + 1e-3, amr=max(amr, 1e-6), **dv_solve.FORCE)
        m = (Y["piece"] == j) & (Y["jd"] <= end)            # a caller may stop before the saved prediction ends
        worst = max(worst, np.linalg.norm(tr.states(V.tt(Y["jd"][m]))[:, :3] - Y["y"][m, :3], axis=1).max())
        out.append((tr, float(t[j]), end))
    print(f"  year pieces: max |dr| vs saved samples {worst:.5f} km", file=sys.stderr)
    return out


def sample(pieces, jd):
    y = np.full((jd.size, 6), np.nan)
    for tr, a, b in pieces:                      # later pieces win at a shared edge (state after the burn)
        m = (jd >= a - 1e-9) & (jd <= b + 1e-9)
        if m.any():
            y[m] = tr.states(V.tt(jd[m]))
    assert np.isfinite(y).all()
    return y


def sun_state(jd):
    t = V.tt(jd)
    ps, vs = hpop._posvel("sun", t); pe, ve = hpop._posvel("earth", t)
    return np.hstack([ps - pe, vs - ve])


def custody(burns):
    """Summary of the last scripts/custody.py run for the page, or None."""
    C = V.ROOT / "orbits/custody"
    if not (C / "check.json").exists():
        return None
    chk = json.load(open(C / "check.json"))
    late = [n for n in chk["nights"] if n["days_after_last_fit"] > 0]
    if not late:
        return None
    unix = lambda iso: float(np.round(Time(iso, scale="utc").unix * 1000))  # noqa: E731
    out = dict(prev_last_fit_ms=unix(chk["solution_last_fitted_utc"]), verdict=chk["verdict"],
               first_ms=unix(late[0]["date"]), last_ms=unix(late[-1]["date"]), n=int(sum(n["n"] for n in late)),
               offset_arcsec=[min(n["offset"] for n in late), max(n["offset"] for n in late)],
               offset_km=[min(n["offset_km"] for n in late), max(n["offset_km"] for n in late)],
               days=[late[0]["days_after_last_fit"], late[-1]["days_after_last_fit"]])
    if (C / "previous/year_summary_dv0.1.json").exists():
        old = [ms(i["jd"]) for i in json.load(open(C / "previous/year_summary_dv0.1.json"))["bridges"][0]["impulses"]]
        out["new_burns"] = [dict(t_ms=b["t_ms"], dv_ms=b["dv_ms"]) for b in burns
                            if b["fit"] == "year" and all(abs(b["t_ms"] - o) > 60e3 for o in old)]
    if (C / "forecast.json").exists():
        fc = json.load(open(C / "forecast.json"))
        out["horizon_ms"] = {k: (unix(v) if v else None) for k, v in fc["horizon_utc"].items()}
        out["clones"] = dict(n=fc["n_clones"], cov_scale=fc["cov_scale"])
    return out


def nights(tt_list, gap=0.6):
    tt_list = np.sort(np.asarray(tt_list)); out = []; a = 0
    for i in range(1, tt_list.size + 1):
        if i == tt_list.size or tt_list[i] - tt_list[i - 1] > gap:
            out.append(dict(t0_ms=ms(tt_list[a]), t1_ms=ms(tt_list[i - 1]), n=int(i - a))); a = i
    return out


def main():
    tg, jd = grid(UTC0, UTC1, STEP)
    td, jdd = grid(DENSE0, DENSE1, DSTEP)
    print(f"grid {UTC0} .. {UTC1} UTC, {jd.size} samples; flyby grid {jdd.size} samples", file=sys.stderr)
    pin, I, Y = pieces_insertion(jd[0])
    pyr = pieces_year(Y, jd[-1] + 0.02)
    pieces = pin + pyr
    seam = sample(pin, np.array([pyr[0][1]]))[0] - Y["X"][0]
    print(f"  seam at {V.utc_str(pyr[0][1])}: {np.linalg.norm(seam[:3]):.3f} km, {np.linalg.norm(seam[3:]) * 1e3:.3f} m/s", file=sys.stderr)
    y, yd = sample(pieces, jd), sample(pieces, jdd)
    ym, ys = V.moon_state(jd), sun_state(jd)

    # ---- events
    obs_year = dv_solve.load_obs()
    obs_tt = np.unique(np.concatenate([I["obs_tt"], [o["tt"] for o in obs_year]]))
    t_obs0, t_obs1 = float(obs_tt[0]), float(obs_tt[-1])
    burns = [dict(t_ms=ms(tb), dv_ms=float(np.linalg.norm(dv) * 1e3), fit="insertion") for tb, dv in zip(I["burn_tt"], I["burn_dv"])]
    burns += [dict(t_ms=ms(Y["nodes"][k]), dv_ms=float(np.linalg.norm(Y["dv"][k])), fit="year")
              for k in range(len(Y["nodes"])) if Y["active"][k]]
    # lunar passes on a 10-minute grid (the flyby from the dense grid)
    jf = np.arange(jd[0], jd[-1], 600.0 / 86400.0)
    yf = sample(pieces, jf); ymf = V.moon_state(jf)
    passes = []
    for tp, d, i in V.lunar_passes(jf, yf, ymf, 80e3):
        rot = V.rotating(yf[i:i + 1, :3], ymf[i:i + 1])[0]
        passes.append(dict(t_ms=ms(tp), d_km=float(d), behind=bool(rot[0] > 1), predicted=bool(tp > t_obs1)))
    ymd = V.moon_state(jdd)
    dd = np.linalg.norm(yd[:, :3] - ymd[:, :3], axis=1); k = int(np.argmin(dd))
    p = np.polyfit((jdd[k - 2:k + 3] - jdd[k]) * 86400.0, dd[k - 2:k + 3], 2)
    tp = jdd[k] - p[1] / (2 * p[0]) / 86400.0; dp = float(np.polyval(p, -p[1] / (2 * p[0])))
    vrel = float(np.linalg.norm(yd[k, 3:] - ymd[k, 3:]))
    flyby = dict(t_ms=ms(tp), d_km=dp, alt_km=dp - RM, v_kms=vrel)
    for q in passes:
        q["flyby"] = bool(abs(q["t_ms"] - flyby["t_ms"]) < 3.6e6)
        if q["flyby"]:
            q.update(t_ms=flyby["t_ms"], d_km=dp)
    print("  flyby", V.utc_str(tp, "%Y-%m-%d %H:%M:%S"), f"{dp:.0f} km, {vrel:.3f} km/s", file=sys.stderr)
    print("  passes:", " ".join(f"{V.utc_str(V.jd_tt(Time(q['t_ms'] / 1000, format='unix').isot), '%m-%d')}:{q['d_km'] / 1e3:.1f}"
                                  for q in passes), file=sys.stderr)

    year0 = float(Y["jd"][0])
    yb = [b["dv_ms"] for b in burns if b["fit"] == "year"]
    npat = 0                                      # predicted passes that still follow the pattern, counted from the first
    for q in [q for q in passes if q["predicted"]]:
        if not (q["behind"] and q["d_km"] < PATTERN_KM):
            break
        npat += 1
    quality = [dict(key="back", label="back-propagated, no data", t0_ms=ms(jd[0]), t1_ms=ms(t_obs0)),
               dict(key="fit", label="reconstruction (fit to astrometry)", t0_ms=ms(t_obs0), t1_ms=ms(t_obs1)),
               dict(key="pred", label="prediction, no burn", t0_ms=ms(t_obs1), t1_ms=ms(jd[-1]))]
    phases = [dict(key="return", label="Return leg", note="inbound from the 1.34 Mkm apogee after the Sun–Earth L2 phase",
                   t0_ms=ms(jd[0]), t1_ms=flyby["t_ms"]),
              dict(key="insert", label="Flyby insertion", note="ballistic lunar flyby, then 5.3 m/s and a trim",
                   t0_ms=flyby["t_ms"], t1_ms=ms(year0)),
              dict(key="vlo", label="L2 vertical Lyapunov orbit",
                   note=f"26.82-day member, held by {len(yb)} burns of {min(yb):.1f}–{max(yb):.1f} m/s",
                   t0_ms=ms(year0), t1_ms=ms(t_obs1)),
              dict(key="pred", label="Prediction", note="carried on with no burn after the last observation",
                   t0_ms=ms(t_obs1), t1_ms=ms(jd[-1]))]

    # CR3BP family member with CE6's period, geocentric synodic (Earth 0, Moon 1), Earth-Moon distance units
    Dn = np.load(V.DATA / "dyn_ce6.npz")
    mem = Dn["mem_traj"][:, :3].copy(); mem[:, 0] += V.MU_EM
    tu = 27.321661 / (2 * np.pi)

    data = dict(
        meta=dict(built_utc=Time.now().utc.isot[:19] + "Z", t0_ms=float(np.round(tg[0].unix * 1000)), t1_ms=float(np.round(tg[-1].unix * 1000)),
                  step_s=STEP, n=int(jd.size), frame="geocentric ICRF, km and km/s", ephemeris=str(hpop.EPHEMERIS_NAME),
                  amr_m2kg=float(Y["amr"]), n_obs=int(obs_tt.size), obs_first_ms=ms(t_obs0), obs_last_ms=ms(t_obs1),
                  mu_em=float(V.MU_EM), member_period_d=float(Dn["mem_t"][-1] * tu), pred_pattern_passes=npat),
        custody=custody(burns),
        grid=dict(ce6=b64(y), moon=b64(ym), sun=b64(ys)),
        dense=dict(t0_ms=float(np.round(td[0].unix * 1000)), step_s=DSTEP, n=int(jdd.size), ce6=b64(yd)),
        phases=phases, quality=quality, burns=burns, passes=passes, flyby=flyby,
        obs=nights(obs_tt), member=dict(n=int(mem.shape[0]), xyz=b64(mem)),
    )
    OUT.parent.mkdir(parents=True, exist_ok=True)
    json.dump(data, open(OUT, "w"))
    print(f"wrote {OUT.relative_to(V.ROOT)}: {OUT.stat().st_size / 1e6:.2f} MB, {len(burns)} burns, {len(passes)} passes, "
          f"{len(data['obs'])} observing nights ({obs_tt.size} positions)", file=sys.stderr)
    r = np.linalg.norm(y[:, :3], axis=1)
    print(f"  range {r.min():.0f} .. {r.max():.0f} km; last state {V.utc_str(jd[-1])}: r {r[-1]:.0f} km, "
          f"Moon {np.linalg.norm(y[-1, :3] - ym[-1, :3]):.0f} km", file=sys.stderr)


if __name__ == "__main__":
    main()
