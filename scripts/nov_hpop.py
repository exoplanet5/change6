#!/usr/bin/env python
"""Independent check and refit of the November orbit with HPOP.

1. Reads the adopted fo solution (orbits/2026-11-22_to_11-30/best/elements.txt, geocentric state at
   2026 Nov 24.0 TT) and the same obs and weights as scripts/novfit.py (60 since 2026-12-26, 55 before).
2. Residuals of that state propagated by HPOP (Earth + Moon + Sun, DE440s, astrometric
   topocentric RA/Dec). Compare with fo's own residuals.
3. 6-parameter least-squares refit with HPOP (gravity only, same outlier as fo removed),
   covariance from (J^T W J)^-1, formal and scaled by the reduced chi^2.
4. Blind tests: the NEOCP-only fo state predicts the P13 nights; the Nov 22-25 state predicts the
   Nov 30 Z84 obs across the Nov 26 lunar pass.
5. Lunar geometry: Moon distance along the adopted orbit, Oct 20 - Dec 31, and the
   lunar close approaches that bound the window this orbit is valid for.

Writes checks/hpop_check.json and CE6_state_epoch2026-11-24.0TT.json (adopted state +
covariance) in orbits/2026-11-22_to_11-30/. Paths: scripts/nov_paths.py.
"""
import json, math, os, re, sys
from pathlib import Path

import numpy as np


sys.path.append(os.path.expanduser("~/ciscluar/hpop"))
import hpop_api as hpop  # noqa: E402
from astropy.time import Time  # noqa: E402

from nov_paths import ROOT, OBS, BEST, CHECKS, STATE, fit_dir  # noqa: E402
AU = 149597870.7
EPOCH_JDT = 2461368.5
FORCE = dict(srp=False)          # SRP not determinable on 3.2 d (fo 7fe: AMR +0.008 +- 0.026)
NEOCP_TSIG, P13_TSIG = 1.0, 0.3  # s; fo default (sigma.txt) and novfit.P13_TIME_SIGMA
OVEROBS = "--no-overobs" not in sys.argv   # fo weighting: on


def read_obs():
    """Same obs and weights as novfit.py's obs_all_w.txt."""
    obs = []
    for ln in open(OBS / "obs_neocp.txt"):
        ln = ln.rstrip("\n")
        if len(ln) < 80:
            continue
        y, m, d = int(ln[15:19]), int(ln[20:22]), float(ln[23:32])
        t = Time(f"{y:04d}-{m:02d}-01T00:00:00", scale="utc") + (d - 1)
        rh, rm, rs = float(ln[32:34]), float(ln[35:37]), float(ln[38:44])
        sg = -1 if ln[44] == "-" else 1
        dd, dm, ds = float(ln[45:47]), float(ln[48:50]), float(ln[51:56])
        obs.append(dict(t=t, ra=15 * (rh + rm / 60 + rs / 3600), dec=sg * (dd + dm / 60 + ds / 3600),
                        stn=ln[77:80], sig=0.5, tsig=NEOCP_TSIG, src="NEOCP"))
    lines = [ln for ln in open(OBS / "obs_p13_w.psv") if ln.strip()]
    hdr = [h.strip() for h in lines[0].split("|")]
    for ln in lines[1:]:
        r = dict(zip(hdr, [c.strip() for c in ln.split("|")]))
        obs.append(dict(t=Time(r["obsTime"].rstrip("Z"), scale="utc"), ra=float(r["ra"]), dec=float(r["dec"]),
                        stn=r["stn"], sig=float(r["rmsRA"]), tsig=float(r.get("rmsTime") or P13_TSIG), src="P13"))
    obs.sort(key=lambda o: o["t"].jd)
    return obs


def fo_state(elements_txt):
    t = Path(elements_txt).read_text()
    i = t.index("State vector relative to central body")
    nums = [float(x) for x in re.findall(r"[-+]?\d+\.\d+", t[i:i + 300])[:6]]
    r = np.array(nums[:3]) * AU
    v = np.array(nums[3:]) * 1e-3 * AU / 86400.0
    ep = float(re.search(r"JDT (\d+\.\d+)", t).group(1))
    return np.concatenate([r, v]), ep


class Model:
    def __init__(self, obs, epoch_jdt):
        self.obs, self.ep = obs, epoch_jdt
        self.stns = sorted({o["stn"] for o in obs})
        self.idx = {s: [k for k, o in enumerate(obs) if o["stn"] == s] for s in self.stns}
        self.times = {s: Time([obs[k]["t"].jd for k in self.idx[s]], format="jd", scale="utc") for s in self.stns}
        self.ra = np.array([o["ra"] for o in obs]); self.dec = np.array([o["dec"] for o in obs])
        self.sig = np.array([o["sig"] for o in obs]); self.tsig = np.array([o["tsig"] for o in obs])
        t0 = min(o["t"].jd for o in obs) - 0.2; t1 = max(o["t"].jd for o in obs) + 0.2
        self.span = (t0 - epoch_jdt, t1 - epoch_jdt)

    def resid(self, x, **force):
        traj = hpop.propagate(x, self.ep, scale="tt", start=self.span[0], end=self.span[1], **{**FORCE, **force})
        ra = np.empty(len(self.obs)); de = np.empty(len(self.obs))
        pa = np.empty(len(self.obs)); rate = np.empty(len(self.obs))
        for s in self.stns:
            e = traj.radec(self.times[s], s)
            ra[self.idx[s]] = e["ra_deg"]; de[self.idx[s]] = e["dec_deg"]
            pa[self.idx[s]] = e["pa"]; rate[self.idx[s]] = e["total_rate"] / 60.0   # "/s
        dra = ((self.ra - ra + 180) % 360 - 180) * np.cos(np.radians(self.dec)) * 3600
        dde = (self.dec - de) * 3600
        self.pa, self.rate = pa, rate
        return dra, dde

    def overobs(self, use, span=1.0, ceiling=5):
        """find_orb's over-observing reweight (FILTERING=2.0 1.0 5 1 in environ.dat):
        sqrt(N/(n_nearby+N-1)), n_nearby = 1 + sum exp(-(dt/span)^2/2) over the same site."""
        jd = np.array([o["t"].jd for o in self.obs]); st = [o["stn"] for o in self.obs]
        w = np.ones(len(jd))
        for k in range(len(jd)):
            n = 1.0 + sum(np.exp(-((jd[i] - jd[k]) / span) ** 2 / 2) for i in range(len(jd))
                          if i != k and use[i] and st[i] == st[k] and abs(jd[i] - jd[k]) < 4 * span)
            w[k] = math.sqrt(ceiling / (n + ceiling - 1.0))
        return w

    def weighted(self, dra, dde, use, rew=None):
        """fo-style weights: error ellipse stretched along the motion by time_sigma * rate,
        times the over-observing factor rew."""
        u = np.radians(self.pa)
        along = dra * np.sin(u) + dde * np.cos(u)
        cross = -dra * np.cos(u) + dde * np.sin(u)
        s_al = np.hypot(self.sig, self.tsig * self.rate)
        w = use.astype(float) * (1.0 if rew is None else rew)
        return np.concatenate([along / s_al * w, cross / self.sig * w])


def per_site(obs, dra, dde, use):
    out = {}
    for k, o in enumerate(obs):
        key = f"{o['t'].utc.iso[:10]} {o['stn']}"
        out.setdefault(key, []).append((dra[k], dde[k], use[k]))
    rows = []
    for key, v in out.items():
        a = np.array([(x, y) for x, y, u in v if u])
        rows.append((key, len(v), len(a), a[:, 0].mean(), a[:, 1].mean(), math.sqrt((a ** 2).mean())))
    return rows


def main():
    obs = read_obs()
    M = Model(obs, EPOCH_JDT)
    # outliers = whatever fo rejected in the adopted fit
    fo_res = next(iter(json.load(open(BEST / "total.json"))["objects"].values()))["observations"]["residuals"]
    fo_by_t = {round(Time(r["JD"], format="jd", scale="utc").jd, 6): r for r in fo_res}
    use = np.array([fo_by_t[round(o["t"].jd, 6)]["incl"] == 1 if round(o["t"].jd, 6) in fo_by_t else True for o in obs])
    fo_dra = np.array([fo_by_t.get(round(o["t"].jd, 6), {}).get("dRA", np.nan) for o in obs])
    fo_dde = np.array([fo_by_t.get(round(o["t"].jd, 6), {}).get("dDec", np.nan) for o in obs])
    print(f"{len(obs)} obs, {use.sum()} used, stations {M.stns}")
    print(f"HPOP {hpop.EPHEMERIS_NAME}, commit {os.popen('git -C ~/ciscluar/hpop rev-parse --short HEAD').read().strip()}")

    # --- 2. fo state through HPOP
    x_fo, ep = fo_state(BEST / "elements.txt")
    assert abs(ep - EPOCH_JDT) < 1e-9
    dra, dde = M.resid(x_fo)
    d_ra, d_de = dra - fo_dra, dde - fo_dde
    print(f"\nfo state through HPOP: rms {math.sqrt(((dra[use]**2 + dde[use]**2)/2).mean()):.3f}\"/coord; "
          f"HPOP - fo residual: RA {np.nanmean(d_ra):+.3f}±{np.nanstd(d_ra):.3f}\", Dec {np.nanmean(d_de):+.3f}±{np.nanstd(d_de):.3f}\", "
          f"max {np.nanmax(np.hypot(d_ra, d_de)):.3f}\"")

    # --- 3. HPOP refit
    rew = M.overobs(use) if OVEROBS else None
    if OVEROBS:
        print("  over-observing factors: P13 %.2f-%.2f, NEOCP %.2f-%.2f" % (
            rew[[o["stn"] == "P13" for o in obs]].min(), rew[[o["stn"] == "P13" for o in obs]].max(),
            rew[[o["stn"] != "P13" for o in obs]].min(), rew[[o["stn"] != "P13" for o in obs]].max()))
    def f(p):
        a, b = M.resid(x_fo + p * SCALE)
        return M.weighted(a, b, use, rew)
    SCALE = np.array([1, 1, 1, 1e-5, 1e-5, 1e-5])          # 1 km, 1 cm/s steps
    def jac(p):                                               # central differences, linear regime
        cols = []
        for j in range(6):
            e = np.zeros(6); e[j] = 1.0
            cols.append((f(p + e) - f(p - e)) / 2.0)
        return np.array(cols).T
    p = np.zeros(6)
    for it in range(4):                                       # Gauss-Newton
        r0 = f(p); Jp = jac(p)
        dp = -np.linalg.lstsq(Jp, r0, rcond=None)[0]
        p = p + dp
        if np.all(np.abs(dp) < 1e-3):
            break
    fun = f(p)
    class sol:                                                # same fields as before
        x, nfev = p, (it + 1) * 13
    x_hp = x_fo + p * SCALE
    J = jac(p) / SCALE                                        # d(weighted resid)/d(state)
    cov = np.linalg.inv(J.T @ J)
    nres = 2 * use.sum(); chi2 = float((fun ** 2).sum()); red = chi2 / (nres - 6)
    dra_h, dde_h = M.resid(x_hp)
    rms_h = math.sqrt(((dra_h[use] ** 2 + dde_h[use] ** 2) / 2).mean())
    sig = np.sqrt(np.diag(cov))
    print(f"\nHPOP refit: rms {rms_h:.3f}\"/coord, chi2/dof {red:.2f} ({nres}-6), nfev {sol.nfev}")
    print("  state - fo state: dr", np.round(sol.x[:3] * SCALE[:3], 3), "km  dv", np.round(sol.x[3:] * SCALE[3:] * 1e3, 4), "m/s")
    print("  formal sigma: r", np.round(sig[:3], 2), "km  v", np.round(sig[3:] * 1e3, 3), "m/s")
    for row in per_site(obs, dra_h, dde_h, use):
        print(f"  {row[0]}  {row[2]:2d}/{row[1]:2d}  mean ({row[3]:+.2f},{row[4]:+.2f})  rms {row[5]:.2f}")
    kep_fo = hpop.to_keplerian(x_fo); kep_hp = hpop.to_keplerian(x_hp)

    # sample-based element sigmas (osculating, geocentric ICRF, at Nov 24.0 TT)
    rng = np.random.default_rng(1)
    S = rng.multivariate_normal(x_hp, cov * max(red, 1.0), 4000)
    K = [hpop.to_keplerian(s) for s in S]
    ksig = {k: float(np.std([kk[k] for kk in K])) for k in K[0]}

    # --- 4. blind test: NEOCP-only fit predicts P13
    x_ne, _ = fo_state(fit_dir("neocp") / "elements.txt")
    dra_n, dde_n = M.resid(x_ne)
    blind = []
    for day in ("2026-11-23", "2026-11-24", "2026-11-25"):
        k = [i for i, o in enumerate(obs) if o["stn"] == "P13" and o["t"].utc.iso.startswith(day) and use[i]]
        blind.append((day, float(dra_n[k].mean()), float(dde_n[k].mean()), float(np.hypot(dra_n[k], dde_n[k]).max())))
    print("\nNEOCP-only orbit predicting P13 (mean dRA, dDec, max):")
    for b in blind:
        print(f"  {b[0]}  ({b[1]:+.1f}, {b[2]:+.1f})\"  max {b[3]:.1f}\"")

    # --- 4b. blind test across the Nov 26 lunar pass: the Nov 22-25 orbit (51 obs) predicts the Nov 30 Z84 obs
    x_pre, _ = fo_state(fit_dir("pre30") / "elements.txt")
    dra_p, dde_p = M.resid(x_pre)
    k30 = [i for i, o in enumerate(obs) if o["stn"] == "Z84"]
    blind30 = dict(mean_dra=float(dra_p[k30].mean()), mean_ddec=float(dde_p[k30].mean()),
                   offset=float(np.hypot(dra_p[k30].mean(), dde_p[k30].mean())),
                   pa_deg=float(np.degrees(np.arctan2(dra_p[k30].mean(), dde_p[k30].mean())) % 360),
                   scatter=float(np.hypot(dra_p[k30] - dra_p[k30].mean(), dde_p[k30] - dde_p[k30].mean()).max()))
    print(f"\nNov 22-25 orbit predicting Z84 Nov 30 (O-C): ({blind30['mean_dra']:+.1f}, {blind30['mean_ddec']:+.1f})\"  "
          f"= {blind30['offset']:.1f}\" at PA {blind30['pa_deg']:.0f}, scatter {blind30['scatter']:.2f}\"")

    # --- 5. lunar geometry along the adopted orbit
    traj = hpop.propagate(x_hp, EPOCH_JDT, scale="tt", start="2026-10-01", end="2027-01-15", **FORCE)
    tt, st = traj.sample(1800.0)
    rm = traj.states(tt, "moon_icrf")[:, :3]
    dm = np.linalg.norm(rm, axis=1); re_ = np.linalg.norm(st[:, :3], axis=1)
    mins = [k for k in range(1, len(dm) - 1) if dm[k] < dm[k - 1] and dm[k] < dm[k + 1]]
    print("\nMoon close approaches along the adopted orbit (gravity-only, no maneuvers):")
    approaches = []
    for k in mins:
        approaches.append(dict(utc=tt[k].utc.iso[:16], moon_km=float(dm[k]), earth_km=float(re_[k])))
        print(f"  {tt[k].utc.iso[:16]}  Moon {dm[k]/1e3:7.1f}k km  (geocentric r {re_[k]/1e3:.0f}k km)")
    k_now = [k for k in range(len(tt)) if abs(tt[k].tt.jd - EPOCH_JDT) < 0.011][0]
    print(f"  at epoch Nov 24.0: Moon distance {dm[k_now]/1e3:.0f}k km")

    # perigees / apogees
    ext = [(k, "perigee" if re_[k] < re_[k - 1] else "apogee") for k in range(1, len(re_) - 1)
           if (re_[k] - re_[k - 1]) * (re_[k + 1] - re_[k]) < 0]
    apsides = [dict(kind=kind, utc=tt[k].utc.iso[:16], r_km=float(re_[k])) for k, kind in ext]

    res = dict(
        hpop_commit=os.popen("git -C ~/ciscluar/hpop rev-parse --short HEAD").read().strip(),
        ephemeris=hpop.EPHEMERIS_NAME, force=traj.force if hasattr(traj, "force") else FORCE,
        fo_state_through_hpop=dict(rms=math.sqrt(((dra[use]**2 + dde[use]**2)/2).mean()),
                                   hpop_minus_fo_ra=[float(np.nanmean(d_ra)), float(np.nanstd(d_ra))],
                                   hpop_minus_fo_dec=[float(np.nanmean(d_de)), float(np.nanstd(d_de))]),
        hpop_fit=dict(rms_per_coord=rms_h, chi2_dof=red, n_resid=int(nres),
                      state_minus_fo_km_kms=(sol.x * SCALE).tolist(), sigma_formal=sig.tolist()),
        kep_fo=kep_fo, kep_hpop=kep_hp, kep_sigma=ksig,
        blind_neocp_to_p13=blind, blind_nov22_25_to_z84_nov30=blind30, moon_approaches=approaches, apsides=apsides,
    )
    CHECKS.mkdir(parents=True, exist_ok=True)
    (CHECKS / "hpop_check.json").write_text(json.dumps(res, indent=1, default=float))

    state = dict(
        object="Chang'e 6 orbiter, 2024-083A = NORAD 59627 (NEOCP A11KcOp)",
        arc=(f"2026-11-22.375 to 2026-11-30.216 UTC; {len(obs)} obs ({sum(o['src'] == 'NEOCP' for o in obs)} NEOCP, "
             f"{sum(o['src'] == 'P13' for o in obs)} P13), {int(use.sum())} used; spans the Nov 26 lunar pass"),
        epoch_jd_tt=EPOCH_JDT, epoch_iso_tt="2026-11-24T00:00:00 TT",
        frame="geocentric ICRF/J2000 equatorial", units="km, km/s",
        source="fo (find_orb 1de55cc) fit orbits/2026-11-22_to_11-30/best; PERTURBERS=7fe (all planets + Moon), DE440, gravity only",
        state_fo=x_fo.tolist(),
        state_hpop=x_hp.tolist(),
        covariance_hpop_formal=cov.tolist(),
        covariance_scale_chi2_dof=red,
        note=("Use state_fo with HPOP or fo. covariance_hpop_formal is from the HPOP refit "
              "(same obs and weights); multiply by covariance_scale_chi2_dof if > 1. "
              "Weights: NEOCP 0.5\" (fo default); P13 sqrt(rmsRA^2 + rmsFit^2). "
              "P13 2026-11-23T16:20:32.58 (3.2\" outlier) removed from obs/CE6-P13.txt."),
    )
    STATE.write_text(json.dumps(state, indent=1))
    print(f"\nwrote {CHECKS/'hpop_check.json'} and {STATE}")
    print("osculating elements at Nov 24.0 TT (fo / HPOP refit / 1σ):")
    for k in kep_fo:
        print(f"  {k:5s} {kep_fo[k]:14.6f} {kep_hp[k]:14.6f}  ± {ksig[k]:.6f}")


if __name__ == "__main__":
    main()
