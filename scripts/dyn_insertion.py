#!/usr/bin/env python
"""The insertion: from the 2025 Nov orbit, through the 2025 Dec 12 lunar flyby, into the vertical orbit.

    python scripts/dyn_insertion.py      # -> plots/data/insertion.npz, insertion.json  (about 5 min, 8 processes)

Data: 8D9R001, 2025 Nov 28 - Dec 15 (obs/apparition_1.txt: 36 positions before the flyby, 6 after) and
2025 Dec 29 - 2026 Jan 6 (obs/apparition_2.txt, 33, mostly P13).  Model: HPOP with the lunar gravity
field (the flyby is ~1,400 km above the surface), Earth, Sun, radiation pressure at the area/mass of the
2026 reconstruction (0.0143 m^2/kg).  Fitter: Levenberg-Marquardt with forward differences of 1 km and
1 mm/s (scipy's least_squares stalled on this problem), Jacobian columns in parallel.

Steps
  1  pre-flyby arc (Nov 28 - Dec 10) alone: ballistic, then one burn on a 6-hour grid Dec 3.25 - 5.25
  2  the same trajectory carried through the flyby and fitted to Dec 13 - 15 as well (state + that burn):
     if this fits, the flyby itself was ballistic
  3  Dec 29 - Jan 6 alone (ballistic, state at the first node of the 2026 reconstruction)
  4  where trajectories 2 and 3 come closest between Dec 15.7 and Dec 29 -> the second burn's epoch and
     size (velocity difference), with clones of fit 3
  5  one trajectory through all 75 positions with both burns.  It does not close (5.3" rms): the two arcs
     miss each other by >= 56 km, so a third, small burn is scanned over Dec 19.5 - 26 (all fit at 0.43",
     its epoch is not resolved; Dec 23.5 is adopted).  Flyby geometry with clones of the final fit.
"""
import json, sys, time
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parent))
import vis_common as V  # noqa: E402
from vis_common import hpop  # noqa: E402
from vis_build import read_obs  # noqa: E402
from dyn_eph import Eph  # noqa: E402

AU = 149597870.7
D = np.load(V.DATA / "year_traj_dv0.1.npz")
AMR = float(D["amr"])
FORCE = dict(harmonics=True, srp=True, amr=AMR, cr=1.0, rtol=1e-11, atol=1e-12)
T_FB = V.jd_tt("2025-12-12T19:15:00")
E0 = V.jd_tt("2025-11-28T00:00:00")                    # epoch of the fitted state, before every burn
SIG = 0.5
FO_PRE = V.ROOT / "orbits/2025-11-28_to_12-15/preflyby_fo/elements.json"
_EPH = Eph(V.jd_tt("2025-11-20T00:00:00"), V.jd_tt("2026-01-12T00:00:00"), amr=AMR)
NEVAL = [0]


def load():
    obs = []
    for f in ("obs/apparition_1.txt", "obs/apparition_2.txt"):
        for jd, ra, dec, code in read_obs(f):
            obs.append(dict(jd=jd, tt=V.Time(jd, format="jd", scale="utc").tt.jd, ra=ra, dec=dec, code=code.strip()))
    obs.sort(key=lambda o: o["jd"])
    return obs


def fo_state():
    o = next(iter(json.load(open(FO_PRE))["objects"].values()))
    el = o["elements"]
    x = hpop.from_keplerian(el["a"] * AU, el["e"], el["i"], el["asc_node"], el["arg_per"], el["M"], anomaly_type="mean")
    return np.asarray(x, float), float(el["epoch"])


def hits_moon(x, t0, t1):
    """Fast point-mass check: does the arc pass within 200 km of the lunar surface?"""
    def ev(t, y):
        return np.linalg.norm(y[:3] - _EPH.moon(_EPH._t0 + t)) - 1937.4
    ev.terminal = True
    sol = _EPH.flow(np.asarray(x), t0, t1, events=(ev,), rtol=1e-9, atol=1e-7)
    return len(sol.t_events[0]) > 0


def chain(x0, burns, t1):
    """Trajectory pieces from E0: [(traj, t_start, t_end)], burns = [(t_b, dv km/s)] sorted."""
    pieces, x, t = [], np.asarray(x0, float), E0
    for tb, dv in list(burns) + [(t1, None)]:
        if hits_moon(x, t, tb):
            return None
        tr = hpop.propagate(x, float(t), scale="tt", start=0.0, end=float(tb - t) + 1e-3, **FORCE)
        pieces.append((tr, t, tb))
        if dv is not None:
            x = tr.states(V.tt(np.array([tb])))[0].copy(); x[3:] += dv; t = tb
    return pieces


def oc(pieces, obs):
    out = np.zeros((len(obs), 2))
    for tr, ta, tb in pieces:
        sel = [i for i, o in enumerate(obs) if ta <= o["tt"] < tb + 1e-9]
        for code in sorted({obs[i]["code"] for i in sel}):
            idx = [i for i in sel if obs[i]["code"] == code]
            e = tr.radec(V.Time([obs[i]["jd"] for i in idx], format="jd", scale="utc"), code)
            for i, ra, dec in zip(idx, np.atleast_1d(e["ra_deg"]), np.atleast_1d(e["dec_deg"])):
                o = obs[i]
                out[i] = [((o["ra"] - ra + 180) % 360 - 180) * np.cos(np.radians(o["dec"])) * 3600, (o["dec"] - dec) * 3600]
    return out


SCALE = np.array([10.0, 10.0, 10.0, 1e-4, 1e-4, 1e-4])


_POOL = None
_JOB = {}


def _res_job(z):
    """Normalised residuals for the current job (set before the pool forks)."""
    x0, obs, tburns, t1 = _JOB["x0"], _JOB["obs"], _JOB["tburns"], _JOB["t1"]
    x = x0 + z[:6] * SCALE
    b = [(tb, z[6 + 3 * k: 9 + 3 * k] * 1e-5) for k, tb in enumerate(tburns)]
    p = chain(x, b, t1)
    if p is None:
        return np.full(2 * len(obs), 1e4 / SIG)
    return oc(p, obs).ravel() / SIG


def fit(x0, obs, tburns=(), z0=None, max_nfev=40, label="", iters=25):
    """Levenberg-Marquardt with forward differences of physical size (1 km, 1 mm/s), columns in parallel.
    z: state offsets in units of SCALE (10 km, 0.1 km/s... see SCALE), burns in cm/s."""
    from concurrent.futures import ProcessPoolExecutor
    t1 = max(o["tt"] for o in obs) + 0.01
    nb = len(tburns)
    _JOB.update(x0=np.asarray(x0, float), obs=obs, tburns=tuple(tburns), t1=t1)
    n = 6 + 3 * nb
    h = np.array([0.1] * 3 + [0.01] * 3 + [0.1] * (3 * nb))
    z = np.zeros(n) if z0 is None else np.asarray(z0, float).copy()
    t = time.time()
    import multiprocessing as mp
    with ProcessPoolExecutor(8, mp_context=mp.get_context("fork")) as pool:
        r = _res_job(z); c2 = float(r @ r); lam = 1e-3
        for it in range(iters):
            zs = [z + h[k] * np.eye(n)[k] for k in range(n)]
            cols = list(pool.map(_res_job, zs))
            J = np.column_stack([(c - r) / h[k] for k, c in enumerate(cols)])
            A = J.T @ J; g = J.T @ r
            improved = False
            for _ in range(8):
                dz = np.linalg.solve(A + lam * np.diag(np.diag(A)), -g)
                rn = _res_job(z + dz); c2n = float(rn @ rn)
                if c2n < c2:
                    z, r, rel, c2 = z + dz, rn, (c2 - c2n) / c2, c2n
                    lam = max(lam / 5, 1e-7); improved = True
                    break
                lam *= 8
            NEVAL[0] += n + 1
            if not improved or rel < 1e-6:
                break
    x = np.asarray(x0, float) + z[:6] * SCALE
    b = [(tb, z[6 + 3 * k: 9 + 3 * k] * 1e-5) for k, tb in enumerate(tburns)]
    rr = r.reshape(-1, 2) * SIG
    try:
        cov = np.linalg.inv(J.T @ J)
    except np.linalg.LinAlgError:
        cov = np.full((n, n), np.nan)
    out = dict(x=x, burns=b, z=z, rms=float(np.sqrt((rr ** 2).sum(1).mean())), chi2=c2, n=len(obs), resid=rr, cov=cov,
               dv_sig=[np.sqrt(np.diag(cov)[6 + 3 * k: 9 + 3 * k]) * 1e-5 for k in range(nb)])
    print(f"  {label:28s} rms {out['rms']:7.3f}\"  chi2 {out['chi2']:9.1f}  "
          + " ".join(f"{V.utc_str(tb, '%m-%d %H:%M')} {np.linalg.norm(dv) * 1e3:6.3f} m/s" for tb, dv in b)
          + f"   ({time.time() - t:.0f} s, {it + 1} it)", file=sys.stderr, flush=True)
    return out


def flyby(pieces, t0, t1):
    t = np.arange(t0, t1, 1 / 1440.0)
    y = np.full((t.size, 6), np.nan)
    for tr, ta, tb in pieces:
        m = (t >= ta) & (t <= tb)
        if m.any():
            y[m] = tr.states(V.tt(t[m]))
    ym = V.moon_state(t)
    d = np.linalg.norm(y[:, :3] - ym[:, :3], axis=1)
    k = int(np.nanargmin(d))
    return dict(jd=float(t[k]), utc=V.utc_str(t[k], "%Y-%m-%d %H:%M"), d_km=float(d[k]), alt_km=float(d[k] - 1737.4),
                vrel_kms=float(np.linalg.norm(y[k, 3:] - ym[k, 3:])))


def sample(pieces, jd):
    y = np.full((jd.size, 6), np.nan)
    for tr, ta, tb in pieces:
        m = (jd >= ta - 1e-9) & (jd <= tb + 1e-9)
        if m.any():
            y[m] = tr.states(V.tt(jd[m]))
    return y


def per_window(r, obs):
    out = {}
    edges = (("Nov 28 - Dec 10", 0, T_FB), ("Dec 13 - 15", T_FB, V.jd_tt("2025-12-20T00:00:00")),
             ("Dec 29 - Jan 6", V.jd_tt("2025-12-20T00:00:00"), 1e9))
    for lab, lo, hi in edges:
        m = np.array([lo <= o["tt"] < hi for o in obs])
        if m.any():
            out[lab] = dict(n=int(m.sum()), rms=float(np.sqrt((r[m] ** 2).sum(1).mean())),
                            mean_ra=float(r[m, 0].mean()), mean_dec=float(r[m, 1].mean()), max=float(np.abs(r[m]).max()))
    return out


def clones(f, epoch_x, n, rng, tburns=()):
    """States (and burns) drawn from a fit's covariance (in the fit's scaled units)."""
    z = rng.multivariate_normal(f["z"], f["cov"], n)
    out = []
    for zz in z:
        x = f["x0"] + zz[:6] * SCALE
        b = [(tb, zz[6 + 3 * k: 9 + 3 * k] * 1e-5) for k, tb in enumerate(tburns)]
        out.append((x, b))
    return out


def perilune(x, burns, t0, tq0, tq1, back=False):
    """Closest approach to the Moon between tq0 and tq1 of the trajectory from (x, t0)."""
    if back:
        if hits_moon(x, t0, tq0):
            return None
        tr = hpop.propagate(np.asarray(x), float(t0), scale="tt", start=float(tq0 - t0) - 0.01, end=0.0, **FORCE)
        P = [(tr, tq0 - 0.01, t0)]
    else:
        P = chain(x, burns, tq1 + 0.01)
        if P is None:
            return None
    return flyby(P, tq0, tq1), P


def main():
    global E0
    rng = np.random.default_rng(12)
    obs = load()
    pre = [o for o in obs if o["tt"] < T_FB]; post = [o for o in obs if o["tt"] >= T_FB]
    mid = [o for o in post if o["tt"] < V.jd_tt("2025-12-20T00:00:00")]; late = [o for o in post if o not in mid]
    print(f"{len(obs)} obs: {len(pre)} before the flyby, {len(mid)} on Dec 13-15, {len(late)} on Dec 29 - Jan 6", file=sys.stderr)
    xf, ef = fo_state()
    x0 = hpop.propagate(xf, ef, scale="tt", start=float(E0 - ef) - 0.01, end=0.0, **FORCE).states(V.tt(np.array([E0])))[0]
    R = {}
    # 1
    f0 = fit(x0, pre, label="1 pre, ballistic")
    scan = []
    for tb in np.arange(V.jd_tt("2025-12-03T06:00:00"), V.jd_tt("2025-12-05T12:00:00"), 0.25):
        scan.append((tb, fit(f0["x"], pre, (tb,), label=f"1 pre, burn {V.utc_str(tb, '%m-%d %H')}")))
    tb1, f1 = min(scan, key=lambda q: q[1]["chi2"])
    good = [t for t, f in scan if f["chi2"] < f1["chi2"] + 4]
    R["pre_ballistic"] = dict(n=f0["n"], rms=f0["rms"], chi2=f0["chi2"])
    R["tcm_scan"] = [dict(utc=V.utc_str(t, "%Y-%m-%d %H:%M"), chi2=f["chi2"], rms=f["rms"],
                          dv_ms=float(np.linalg.norm(f["burns"][0][1]) * 1e3)) for t, f in scan]
    R["tcm_pre_only"] = dict(utc=V.utc_str(tb1, "%Y-%m-%d %H:%M"), rms=f1["rms"], chi2=f1["chi2"],
                             dv_ms=float(np.linalg.norm(f1["burns"][0][1]) * 1e3), dchi2=float(f0["chi2"] - f1["chi2"]),
                             epoch_range_dchi2_4=[V.utc_str(min(good), "%Y-%m-%d %H:%M"), V.utc_str(max(good), "%Y-%m-%d %H:%M")],
                             dv_range_ms=[float(min(np.linalg.norm(f["burns"][0][1]) for t, f in scan if t in good) * 1e3),
                                          float(max(np.linalg.norm(f["burns"][0][1]) for t, f in scan if t in good) * 1e3)])
    # 2
    f2 = fit(f0["x"], pre + mid, (tb1,), z0=f1["z"], label="2 pre + Dec 13-15, one burn")
    R["through_flyby"] = dict(n=f2["n"], rms=f2["rms"], chi2=f2["chi2"], windows=per_window(f2["resid"], pre + mid),
                              dv_ms=float(np.linalg.norm(f2["burns"][0][1]) * 1e3))
    PA = chain(f2["x"], f2["burns"], V.jd_tt("2026-01-01T00:00:00"))
    # 3
    x29, t29 = D["X"][0], D["nodes"][0]
    e_save = E0; E0 = t29
    fB = fit(x29, late, label="3 Dec 29 - Jan 6 alone")
    E0 = e_save
    trB = hpop.propagate(fB["x"], t29, scale="tt", start=float(V.jd_tt("2025-12-15T12:00:00") - t29), end=0.0, **FORCE)
    R["late_arc"] = dict(n=fB["n"], rms=fB["rms"])
    # 4
    t = np.arange(V.jd_tt("2025-12-15T18:00:00"), t29, 0.01)
    yA = sample(PA, t); yB = trB.states(V.tt(t))
    d = np.linalg.norm(yA[:, :3] - yB[:, :3], axis=1); k = int(np.argmin(d))
    tb2 = float(t[k]); dv2 = yB[k, 3:] - yA[k, 3:]
    cl = []
    for zz in rng.multivariate_normal(fB["z"], fB["cov"], 60):
        tr = hpop.propagate(x29 + zz[:6] * SCALE, t29, scale="tt", start=float(V.jd_tt("2025-12-15T12:00:00") - t29), end=0.0, **FORCE)
        yb = tr.states(V.tt(t)); dd = np.linalg.norm(yA[:, :3] - yb[:, :3], axis=1); j = int(np.argmin(dd))
        cl.append((t[j], dd[j], np.linalg.norm(yb[j, 3:] - yA[j, 3:]) * 1e3))
    cl = np.array(cl)
    ymk = V.moon_state(np.array([tb2]))[0]
    R["join"] = dict(utc=V.utc_str(tb2, "%Y-%m-%d %H:%M"), dr_km=float(d[k]), dv_ms=float(np.linalg.norm(dv2) * 1e3),
                     clones_t_std_h=float(cl[:, 0].std() * 24), clones_dr_km=[float(np.percentile(cl[:, 1], 5)), float(np.percentile(cl[:, 1], 95))],
                     clones_dv_ms=[float(np.percentile(cl[:, 2], 5)), float(np.percentile(cl[:, 2], 95))],
                     earth_km=float(np.linalg.norm(yA[k, :3])), moon_km=float(np.linalg.norm(yA[k, :3] - ymk[:3])))
    # 5
    z0 = np.concatenate([f2["z"], dv2 / 1e-5])
    f4 = fit(f0["x"], obs, (tb1, tb2), z0=z0, iters=60, label="5 all, two burns")
    R["two_burns"] = dict(rms=f4["rms"], chi2=f4["chi2"], windows=per_window(f4["resid"], obs))
    scan3 = []
    for tb3 in V.jd_tt("2025-12-19T12:00:00") + np.arange(0.0, 7.0, 1.5):
        scan3.append((tb3, fit(f0["x"], obs, (tb1, tb2, tb3), z0=np.concatenate([z0, np.zeros(3)]), iters=60,
                               label=f"5 all, third burn {V.utc_str(tb3, '%m-%d %H')}")))
    R["trim_scan"] = [dict(utc=V.utc_str(t, "%Y-%m-%d %H:%M"), rms=f["rms"], chi2=f["chi2"],
                           dv_ms=float(np.linalg.norm(f["burns"][2][1]) * 1e3)) for t, f in scan3]
    tb3 = V.jd_tt("2025-12-23T12:00:00")
    f5 = fit(f0["x"], obs, (tb1, tb2, tb3), z0=np.concatenate([z0, np.zeros(3)]), iters=60, label="5 all, three burns (adopted)")
    P = chain(f5["x"], f5["burns"], V.jd_tt("2026-01-08T00:00:00"))
    fb = flyby(P, T_FB - 0.6, T_FB + 0.6)
    clf = []
    for zz in rng.multivariate_normal(f5["z"], f5["cov"], 60):
        Pc = chain(f0["x"] + zz[:6] * SCALE, [(tb1, zz[6:9] * 1e-5)], T_FB + 0.6)
        if Pc is not None:
            clf.append(flyby(Pc, T_FB - 0.6, T_FB + 0.6))
    R["final"] = dict(n=f5["n"], rms=f5["rms"], chi2=f5["chi2"], windows=per_window(f5["resid"], obs),
                      burns=[dict(utc=V.utc_str(tb, "%Y-%m-%d %H:%M"), dv_ms=float(np.linalg.norm(dv) * 1e3),
                                  dv_sig_ms=float(np.linalg.norm(sg) * 1e3)) for (tb, dv), sg in zip(f5["burns"], f5["dv_sig"])],
                      flyby=fb, flyby_d_km_std=float(np.std([q["d_km"] for q in clf])),
                      flyby_t_std_min=float(np.std([q["jd"] for q in clf]) * 1440))
    y29 = sample(P, np.array([t29]))[0]
    R["final"]["vs_2026_start"] = dict(dr_km=float(np.linalg.norm(y29[:3] - x29[:3])), dv_ms=float(np.linalg.norm(y29[3:] - x29[3:]) * 1e3))
    el = lambda tt: {kk: float(v[0]) for kk, v in V.elements(sample(P, np.array([tt]))).items()}  # noqa: E731
    R["el_dec4"] = el(V.jd_tt("2025-12-03T00:00:00")); R["el_dec10"] = el(V.jd_tt("2025-12-10T00:00:00"))
    R["el_dec15"] = el(V.jd_tt("2025-12-15T00:00:00")); R["el_dec20"] = el(V.jd_tt("2025-12-20T00:00:00"))
    R["pre"] = dict(el_dec4=R["el_dec4"])
    R["joint"] = dict(n=f5["n"], rms=f5["rms"], flyby=fb)
    jd = np.arange(V.jd_tt("2025-11-01T00:00:00"), V.jd_tt("2026-01-08T00:00:00"), 1 / 24.0)
    y = np.full((jd.size, 6), np.nan)
    back = hpop.propagate(f5["x"], E0, scale="tt", start=float(jd[0] - E0) - 0.01, end=0.0, **FORCE)
    m = jd < E0; y[m] = back.states(V.tt(jd[m]))
    m = jd >= E0; y[m] = sample(P, jd[m])
    ym = V.moon_state(jd)
    np.savez(V.DATA / "insertion.npz", jd=jd, y_joint=y, ym=ym, rot_joint=V.rotating(y[:, :3], ym),
             obs_tt=np.array([o["tt"] for o in obs]), resid=f5["resid"], burn_tt=np.array([tb1, tb2, tb3]),
             burn_dv=np.array([b[1] for b in f5["burns"]]), t_perilune=fb["jd"])
    json.dump(R, open(V.DATA / "insertion.json", "w"), indent=1, default=float)
    print(json.dumps({kk: v for kk, v in R.items() if kk not in ("tcm_scan", "trim_scan")}, indent=1, default=float))


def chain_from(x0, t0, burns, t1):
    global E0
    e = E0; E0 = t0
    try:
        return chain(x0, burns, t1)
    finally:
        E0 = e


if __name__ == "__main__":
    main()
