#!/usr/bin/env python
"""HPOP ephemeris of CE6 from the adopted November orbit (osculating geocentric
elements, J2000 equator, epoch 2026 Nov 24.0 TT, orbits/2026-11-22_to_11-30/best), plus the checks that
say how long it can be trusted.

  python scripts/nov_ephem.py check
      1. elements -> state: full-precision elements.json and the rounded elements.txt
         values, against fo's state vector.
      2. model: HPOP from the elements vs fo (PERTURBERS=7fe) over Nov 13 - Dec 31,
         geocentric position and direction.
      3. writes checks/ephem_check.json.

  python scripts/nov_ephem.py ephem --obs P13 --start 2026-11-26 --end 2026-12-05 --step 1h \
        [--clones 300] [--srp-amr 0.018] [-o orbits/2026-11-22_to_11-30/ephem_P13.csv]
      Astrometric (light-time) topocentric RA/Dec from HPOP, gravity only by default,
      plus the 1-sigma / 95 % sky uncertainty (arcsec, geocentric direction spread of
      covariance clones) when --clones > 0.
"""
import argparse, json, os, re, subprocess, sys
from pathlib import Path

import numpy as np

sys.path.append(os.path.expanduser("~/ciscluar/hpop"))
import hpop_api as hpop  # noqa: E402
from astropy.time import Time  # noqa: E402

sys.path.insert(0, os.path.expanduser("~/.claude/skills/bill-gray"))
from fo_clean import run_fo  # noqa: E402

from nov_paths import ROOT, OBS, BEST as FIT, CHECKS, STATE, FO_CFG  # noqa: E402
AU = 149597870.7


def adopted_elements():
    el = next(iter(json.load(open(FIT / "elements.json"))["objects"].values()))["elements"]
    assert el["central body"] == "Earth" and el["frame"] == "J2000 equator"
    return dict(epoch_jdt=el["epoch"], a_km=el["a"] * AU, e=el["e"], i=el["i"],
                raan=el["asc_node"], argp=el["arg_per"], M=el["M"])


def rounded_elements():
    """The values exactly as printed in elements.txt / the pseudo-MPEC."""
    t = (FIT / "elements.txt").read_text()
    g = lambda rx: float(re.search(rx, t).group(1))  # noqa: E731
    return dict(epoch_jdt=g(r"JDT (\d+\.\d+)"), a_km=g(r"\na\s*([\d.]+)"), e=g(r"\ne\s+([\d.]+)"),
                i=g(r"Incl\.\s+([\d.]+)"), raan=g(r"Node\s+([\d.]+)"), argp=g(r"Peri\.\s+([\d.]+)"),
                M=g(r"\nM\s+([\d.]+)"))


def state_from(el):
    return hpop.from_keplerian(el["a_km"], el["e"], el["i"], el["raan"], el["argp"], el["M"],
                               anomaly_type="mean")


def fo_state():
    t = (FIT / "elements.txt").read_text()
    i = t.index("State vector relative to central body")
    n = [float(x) for x in re.findall(r"[-+]?\d+\.\d+", t[i:i + 300])[:6]]
    return np.concatenate([np.array(n[:3]) * AU, np.array(n[3:]) * 1e-3 * AU / 86400.0])


def fo_ephemeris(start="2026-11-13 0:00", steps=193, step="6h"):
    out = CHECKS / "fo_ephem_7fe"
    eph = out / "eph_geo_states.txt"
    if not eph.exists():
        r = run_fo([str(OBS / "obs_all_w.txt"), "-c", "A11KcOp", "-h", "3", "-tE2461368.5",
                    "-C", "500", "-e", str(eph)], out_dir=str(out),
                   settings={"PERTURBERS": "7fe", "EPHEM_OPTIONS": "0,10", "EPHEM_START": start,
                             "EPHEM_STEPS": str(steps), "EPHEM_STEP_SIZE": step}, cfg_dir=str(FO_CFG))
        assert r.returncode == 0
    L = [l.split() for l in open(eph) if l[0] == "2" and "," not in l and len(l.split()) == 7]
    return np.array([float(l[0]) for l in L]), np.array([[float(v) for v in l[1:]] for l in L])


def cmd_check(a):
    el, er = adopted_elements(), rounded_elements()
    x_fo = fo_state()
    x_el, x_er = state_from(el), state_from(er)
    res = {}
    print("1. elements -> state at Nov 24.0 TT (HPOP from_keplerian, GM_EARTH %.4f)" % hpop.GM_EARTH)
    for lab, x in (("elements.json (full precision)", x_el), ("elements.txt (as printed)", x_er)):
        dr = np.linalg.norm(x[:3] - x_fo[:3]); dv = np.linalg.norm(x[3:] - x_fo[3:]) * 1e6
        print(f"   {lab:32s} |dr| {dr*1e3:8.1f} m  |dv| {dv:8.2f} mm/s")
        res[lab] = dict(dr_m=dr * 1e3, dv_mm_s=dv)

    jd, S = fo_ephemeris()
    t = Time(jd, format="jd", scale="tt")
    rows = []
    print("\n2. HPOP from the elements vs fo 7fe (same orbit), geocentric")
    print("   date (TT)          |dr| km   angle\"   [x_el]    |dr| km [x_er, rounded]")
    for lab, x in (("full", x_el), ("rounded", x_er)):
        tr = hpop.propagate(x, el["epoch_jdt"], scale="tt", start=float(jd[0] - el["epoch_jdt"]),
                            end=float(jd[-1] - el["epoch_jdt"]), srp=False)
        H = tr.states(t)
        d = np.linalg.norm(H[:, :3] - S[:, :3], axis=1)
        ang = np.degrees(np.arccos(np.clip(np.sum(H[:, :3] * S[:, :3], 1) /
                                           np.linalg.norm(H[:, :3], axis=1) / np.linalg.norm(S[:, :3], axis=1), -1, 1))) * 3600
        rows.append((d, ang))
    for k in range(0, len(jd), 8):
        print(f"   {t[k].iso[:16]}  {rows[0][0][k]:9.3f}  {rows[0][1][k]:7.3f}     {rows[1][0][k]:9.3f}")
    res["model_vs_fo"] = [dict(tt=t[k].iso[:16], dr_km=float(rows[0][0][k]), ang_arcsec=float(rows[0][1][k]),
                               dr_km_rounded=float(rows[1][0][k])) for k in range(len(jd))]
    (CHECKS / "ephem_check.json").write_text(json.dumps(res, indent=1))
    print(f"\nwrote {CHECKS / 'ephem_check.json'}")


def cmd_ephem(a):
    el = adopted_elements()
    x0 = state_from(el)
    ep = Time(el["epoch_jdt"], format="jd", scale="tt")
    t0, t1 = Time(a.start, scale="utc"), Time(a.end, scale="utc")
    step = {"m": 60, "h": 3600, "d": 86400}[a.step[-1]] * float(a.step[:-1])
    n = int(round((t1 - t0).sec / step)) + 1
    times = t0 + np.arange(n) * step / 86400.0
    force = dict(srp=a.srp_amr > 0, amr=a.srp_amr or 0.02, cr=1.0)
    span0 = min(0.0, (t0.tt.jd - ep.jd) - 0.1); span1 = max(0.0, (t1.tt.jd - ep.jd) + 0.1)
    tr = hpop.propagate(x0, ep, scale="tt", start=span0, end=span1, **force)
    e = tr.radec(times, a.obs)
    sig = None
    if a.clones:
        S = json.load(open(STATE))
        C = np.array(S["covariance_hpop_formal"]) * a.cov_scale
        X = np.random.default_rng(7).multivariate_normal(x0, C, a.clones)
        trs = [hpop.propagate(x, ep, scale="tt", start=span0, end=span1, **force) for x in X]
        u0 = tr.states(times)[:, :3]; u0 /= np.linalg.norm(u0, axis=1)[:, None]
        sep = np.array([np.degrees(np.arccos(np.clip(np.sum(
            (lambda s: s / np.linalg.norm(s, axis=1)[:, None])(c.states(times)[:, :3]) * u0, 1), -1, 1))) * 3600
            for c in trs])                                       # (N, T) arcsec
        sig = np.percentile(sep, [68.3, 95], axis=0)
    out = ["utc,ra_deg,dec_deg,ra_hms,dec_dms,total_rate_arcsec_min,pa_deg,distance_km,alt_deg,az_deg,sun_alt_deg,"
           "lunar_elong_deg" + (",sky_unc68_arcsec,sky_unc95_arcsec" if sig is not None else "")]
    for k in range(n):
        ra, de = e["ra_deg"][k], e["dec_deg"][k]
        h = ra / 15; hh = int(h); mm = int((h - hh) * 60); ss = ((h - hh) * 60 - mm) * 60
        sgn = "-" if de < 0 else "+"; ad = abs(de); dd = int(ad); dm = int((ad - dd) * 60); ds = ((ad - dd) * 60 - dm) * 60
        row = (f"{times[k].iso[:19]},{ra:.6f},{de:.6f},{hh:02d} {mm:02d} {ss:06.3f},{sgn}{dd:02d} {dm:02d} {ds:05.2f},"
               f"{e['total_rate'][k]:.3f},{e['pa'][k]:.2f},{e['distance_km'][k]:.1f},{e['altitude_deg'][k]:.2f},"
               f"{e['azimuth_deg'][k]:.2f},{e['sun_alt_deg'][k]:.2f},{e['lunar_elong'][k]:.2f}")
        if sig is not None:
            row += f",{sig[0][k]:.1f},{sig[1][k]:.1f}"
        out.append(row)
    txt = "\n".join(out) + "\n"
    meta = (f"# CE6 (2024-083A) HPOP ephemeris for {a.obs}; orbit orbits/2026-11-22_to_11-30/best (epoch 2026 Nov 24.0 TT); "
            f"force {str(tr.force if hasattr(tr, 'force') else force).replace(',', ';')}; {hpop.EPHEMERIS_NAME}; astrometric light-time; "
            f"no maneuvers; sky_unc = geocentric-direction spread of {a.clones} clones; covariance x {a.cov_scale}\n")
    if a.o:
        Path(a.o).write_text(meta + txt); print(f"wrote {a.o} ({n} rows)")
    else:
        sys.stdout.write(meta + txt)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    sp.add_parser("check")
    p = sp.add_parser("ephem")
    p.add_argument("--obs", default="P13"); p.add_argument("--start", required=True); p.add_argument("--end", required=True)
    p.add_argument("--step", default="1h"); p.add_argument("--clones", type=int, default=200)
    p.add_argument("--cov-scale", type=float, default=1.0); p.add_argument("--srp-amr", type=float, default=0.0)
    p.add_argument("-o")
    a = ap.parse_args()
    {"check": cmd_check, "ephem": cmd_ephem}[a.cmd](a)
