#!/usr/bin/env python
"""Orbit custody of the Chang'e 6 orbiter: one routine from new astrometry to the published page.

Custody here means: the object is found where the last solution said it would be, the solution is
updated with the new positions, and a fresh prediction (with the date until which it can be trusted)
goes out.  Each step is a subcommand; `run` does them in order and stops at the first that fails.

  ingest [SRC]   read every CE6_OBS_*.txt in SRC (80-column MPC and ADES PSV, also mixed in one file),
                 drop what the project already holds, file the rest under obs/ and log it
                 (obs/custody_ledger.csv, obs/custody_log.json).  Positions before the 2025 Nov 8
                 maneuver go to an archive file: no solution here covers that phase.
  check          O-C of every position in obs/ that no window fit lists yet, against the saved year
                 solution (after its last node: carried on with no burn).  Is the object where it was
                 predicted?  Verdict: on the solution / held / off prediction.
  fit            find_orb fit of each observing window that has new positions (PERTURBERS=7fe,
                 P13 weighted as in novfit.py), with an SRP and a default-perturber variant.
                 New windows get a folder orbits/<first>_to_<last>/ and a manifest window.json;
                 vis_common.WINDOWS picks the manifests up, so nothing is edited by hand.
  solve          dv_solve.py --extend when the data end more than 3 d after the saved solution (the
                 saved burn set is kept, nodes are added up to the last observation, and a burn is
                 kept there only if the data need it, >= 0.1 m/s), else --polish.  The prediction runs
                 a month past the last observation, to the next 1st (dv_solve.pred_end).
  forecast       covariance clones of the newest window orbit, carried along the year solution's
                 prediction: sky spread by date, lunar passes, and the date custody runs out.
  page           c3d_export.py -> c3d_build.mjs -> c3d_check.py -> c3d_phone_test.mjs (index.html).
  status         orbits/custody/status.json and STATUS.md from the files the steps wrote.
  run [SRC]      all of the above; with no new position only forecast and status are refreshed.

    ~/.venvs/astro313/bin/python scripts/custody.py run
    ~/.venvs/astro313/bin/python scripts/custody.py check        # any single step

Nothing is committed or pushed here.
"""
import argparse, csv, json, math, re, shutil, subprocess, sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from astropy.time import Time

sys.path.insert(0, str(Path(__file__).resolve().parent))

ROOT = Path(__file__).resolve().parents[1]
OBS = ROOT / "obs"
ORBITS = ROOT / "orbits"
CUSTODY = ORBITS / "custody"
SRC_DEFAULT = Path.home() / "Desktop/HighFlyingSat_GEO_Lagrangian/CE6"
LEDGER, LOG = OBS / "custody_ledger.csv", OBS / "custody_log.json"
PY = sys.executable

DESIG = "A11KcOp"                       # packed designation fo is told to fit
T_TRACK0 = Time("2025-11-08T00:00:00", scale="utc").jd     # nothing earlier is modelled (maneuver date)
GAP_D = 10.0                            # positions further apart than this belong to different windows
P13_TIME_SIGMA = 0.3                    # s, as novfit.py
LEGACY_FILE = {"2026-11": "CE6-P13.txt"}                   # ADES month -> file that existed before this script
LEGACY_WINDOW = dict(dir="2026-11-22_to_11-30", key="nov", script="novfit.py",
                     t0="2026-11-22T00:00:00", t1="2026-11-30T12:00:00")
# held: recovered inside this many arcsec of the no-burn prediction per day since the last fitted position
HELD_ARCSEC_PER_DAY = 60.0


# ---------------------------------------------------------------- astrometry files
def parse_obs(path):
    """80-column MPC lines and ADES PSV rows of one file -> list of dicts
    (stn, jd utc, ra deg, dec deg, desig, fmt '80' | 'ades', raw line, ADES header line)."""
    out, hdr, hdr_line = [], None, None
    for ln in open(path, errors="replace"):
        ln = ln.rstrip("\n")
        if "|" in ln:
            c = [x.strip() for x in ln.split("|")]
            if "obsTime" in c:
                hdr, hdr_line = c, ln
                continue
            if hdr is None or len(c) < len(hdr):
                continue
            r = dict(zip(hdr, c))
            out.append(dict(stn=r["stn"], jd=Time(r["obsTime"].rstrip("Z"), scale="utc").jd, ra=float(r["ra"]),
                            dec=float(r["dec"]), desig=r.get("trkSub") or r.get("provID") or r.get("permID") or "",
                            fmt="ades", raw=ln, hdr=hdr_line, src=Path(path).name))
        elif len(ln) >= 80 and re.match(r"\d{4} \d\d \d\d\.\d", ln[15:32]):
            y, m, d = ln[15:32].split()
            day = float(d)
            jd = Time(f"{y}-{m}-{int(day):02d}T00:00:00", scale="utc").jd + (day - int(day))
            ra = ln[32:44].split()
            sg = -1 if ln[44] == "-" else 1
            de = ln[45:56].split()
            out.append(dict(stn=ln[77:80], jd=jd, ra=15 * sum(float(v) / 60 ** i for i, v in enumerate(ra)),
                            dec=sg * sum(float(v) / 60 ** i for i, v in enumerate(de)), desig=ln[5:12].strip(),
                            fmt="80", raw=ln[:80], hdr=None, src=Path(path).name))
    return out


def same(a, b):
    """The same measurement: station, time within 2 s, position within 3 arcsec."""
    return (a["stn"] == b["stn"] and abs(a["jd"] - b["jd"]) < 2 / 86400 and abs(a["dec"] - b["dec"]) < 3 / 3600
            and abs((a["ra"] - b["ra"] + 180) % 360 - 180) * math.cos(math.radians(a["dec"])) < 3 / 3600)


def project_obs(accepted_only=False):
    """Every position the project already holds: obs/, and unless accepted_only the ATLAS measurement
    files and the catch fits (meas/ also holds candidates that were never accepted into a fit)."""
    files = sorted(OBS.glob("*.txt"))
    if not accepted_only:
        files += sorted((ROOT / "meas").glob("*.obs")) + sorted((ROOT / "catch").glob("*/fit/obs_combined.txt"))
    out = []
    for f in files:
        out += parse_obs(f)
    return out


def uniq(rows):
    out = []
    for r in sorted(rows, key=lambda q: q["jd"]):
        if not any(same(r, q) for q in out[-40:]):
            out.append(r)
    return out


def iso(jd, n=19):
    return Time(jd, format="jd", scale="utc").isot[:n]


def nights(rows):
    g = defaultdict(int)
    for r in rows:
        g[(iso(r["jd"], 10), r["stn"])] += 1
    return [dict(date=d, stn=s, n=n) for (d, s), n in sorted(g.items())]


def write_ades(path, rows):
    rows = sorted(rows, key=lambda q: q["jd"])
    path.write_text(rows[0]["hdr"] + "\n" + "\n".join(r["raw"] for r in rows) + "\n")


# ---------------------------------------------------------------- ingest
def ingest(src):
    src = Path(src)
    files = sorted(src.glob("CE6_OBS_*.txt"))
    assert files, f"no CE6_OBS_*.txt in {src}"
    have = project_obs()
    new, report = [], []
    for f in files:
        rows = parse_obs(f)
        fresh = [r for r in rows if not any(same(r, h) for h in have)]
        fresh = [r for r in uniq(fresh) if not any(same(r, q) for q in new)]
        new += fresh
        report.append(dict(file=f.name, rows=len(rows), new=len(fresh),
                           span=[iso(min(r["jd"] for r in rows), 16), iso(max(r["jd"] for r in rows), 16)] if rows else None))
        print(f"{f.name}: {len(rows)} positions, {len(fresh)} new")
    filed = defaultdict(list)
    for r in new:
        if r["jd"] < T_TRACK0:
            filed["archive_2024-2025_SEL2.txt"].append(r)
        elif r["fmt"] == "ades":
            ym = iso(r["jd"], 7)
            filed[LEGACY_FILE.get(ym, f"CE6-P13_{ym}.txt") if r["stn"] == "P13" else f"ades_{r['stn']}_{ym}.txt"].append(r)
        else:
            filed[f"custody_{iso(r['jd'], 7)}.txt"].append(r)
    for name, rows in filed.items():
        p = OBS / name
        old = parse_obs(p) if p.exists() else []
        if rows[0]["fmt"] == "ades":
            assert all(q["fmt"] == "ades" for q in old + rows), f"{name}: mixed formats"
            write_ades(p, old + rows)
        else:
            keep = [q["raw"] for q in sorted(old + rows, key=lambda q: q["jd"])]
            p.write_text("\n".join(keep) + "\n")
        for r in rows:
            r["file"] = name
        print(f"  -> obs/{name}: +{len(rows)} ({len(old) + len(rows)} in the file)")
    # ledger: one line per position the project holds, rebuilt each time; the log keeps the history
    allrows = uniq(project_obs())
    with open(LEDGER, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["utc", "stn", "ra_deg", "dec_deg", "desig", "format", "file"])
        for r in allrows:
            w.writerow([iso(r["jd"], 23), r["stn"], f"{r['ra']:.6f}", f"{r['dec']:.6f}", r["desig"], r["fmt"], r["src"]])
    log = json.load(open(LOG)) if LOG.exists() else []
    entry = dict(run_utc=Time.now().utc.isot[:19] + "Z", source=str(src), files=report, n_new=len(new),
                 new_nights=nights(new), filed={k: len(v) for k, v in filed.items()},
                 n_archived_before_track=sum(1 for r in new if r["jd"] < T_TRACK0), n_ledger=len(allrows))
    if new or not log:
        log.append(entry)
        LOG.write_text(json.dumps(log, indent=1))
    print(f"{len(new)} new positions ({entry['n_archived_before_track']} before the modelled span, archived); "
          f"ledger {len(allrows)} positions -> {LEDGER.relative_to(ROOT)}")
    return entry


# ---------------------------------------------------------------- check
def solution_obs():
    """Positions the saved solutions already account for: everything listed in the window fits
    (used or rejected) and in the 2025 insertion fit."""
    import vis_common as V
    import dv_solve
    out = []
    for key, path, label in dv_solve.SOURCES:
        o = next(iter(json.load(open(V.ROOT / path))["objects"].values()))
        out += [dict(stn=r["obscode"], jd=r["JD"], ra=r["RA"], dec=r["Dec"], key=key, used=bool(r.get("incl", 1)))
                for r in o["observations"]["residuals"]]
    return out


def pending():
    """Positions in obs/ inside the modelled span that no saved solution has seen."""
    import vis_common as V
    seen = solution_obs()
    year0 = Time(float(np.load(V.DATA / "year_traj_dv0.1.npz")["nodes"][0]), format="jd", scale="tt").utc.jd
    rows = [r for r in uniq(project_obs(accepted_only=True)) if r["jd"] >= year0 - 0.02]
    return [r for r in rows if not any(same(r, s) for s in seen)], seen


def oc_table(rows, pieces):
    """O-C (arcsec) of positions against trajectory pieces [(traj, t0_tt, t1_tt)]; adds dra, ddec, range km."""
    for stn in sorted({r["stn"] for r in rows}):
        sub = [r for r in rows if r["stn"] == stn]
        tm = Time([r["jd"] for r in sub], format="jd", scale="utc")
        for (tr, a, b) in pieces:
            m = (tm.tt.jd >= a - 1e-9) & (tm.tt.jd <= b + 1e-9)
            if not m.any():
                continue
            e = tr.radec(tm[m], stn)
            for r, ra, dec, d in zip([s for s, k in zip(sub, m) if k], np.atleast_1d(e["ra_deg"]), np.atleast_1d(e["dec_deg"]),
                                     np.atleast_1d(e["distance_km"])):
                r["dra"] = ((r["ra"] - ra + 180) % 360 - 180) * math.cos(math.radians(r["dec"])) * 3600
                r["ddec"] = (r["dec"] - dec) * 3600
                r["range_km"] = float(d)
    return rows


def by_night(rows):
    g = defaultdict(list)
    for r in rows:
        g[(iso(r["jd"], 10), r["stn"])].append(r)
    out = []
    for (d, s), rr in sorted(g.items()):
        a = np.array([[r["dra"], r["ddec"]] for r in rr])
        m = a.mean(0)
        out.append(dict(date=d, stn=s, n=len(rr), dra=float(m[0]), ddec=float(m[1]), offset=float(np.hypot(*m)),
                        scatter=float(np.sqrt(((a - m) ** 2).sum(1).mean())), jd=float(np.mean([r["jd"] for r in rr])),
                        offset_km=float(np.hypot(*m) / 206265 * np.mean([r["range_km"] for r in rr]))))
    return out


def check():
    import vis_common as V
    import c3d_export as X
    rows, seen = pending()
    Y = np.load(V.DATA / "year_traj_dv0.1.npz")
    last_fit = max(s["jd"] for s in seen if s["used"])
    if not rows:
        print(f"check: nothing pending; the saved solution holds every position up to {iso(last_fit, 16)} UTC")
        return None
    t_end = Time(max(r["jd"] for r in rows), format="jd", scale="utc").tt.jd + 0.05
    pieces = X.pieces_year(Y, max(t_end, float(Y["nodes"][-1]) + 0.05))
    rows = oc_table(rows, pieces)
    tab = by_night(rows)
    for n in tab:
        n["days_after_last_fit"] = n["jd"] - last_fit
        lim = max(3.0, HELD_ARCSEC_PER_DAY * n["days_after_last_fit"])
        n["verdict"] = "on the solution" if n["offset"] <= 3.0 else ("held" if n["offset"] <= lim else "off prediction")
    worst = max(tab, key=lambda n: n["offset"])
    verdict = "off prediction" if any(n["verdict"] == "off prediction" for n in tab) else \
        ("held, solution needs new nodes" if any(n["verdict"] == "held" for n in tab) else "on the solution")
    res = dict(run_utc=Time.now().utc.isot[:19] + "Z", solution_last_fitted_utc=iso(last_fit), n_pending=len(rows),
               verdict=verdict, worst_offset_arcsec=worst["offset"], worst_offset_km=worst["offset_km"], nights=tab,
               note="O-C against the saved year solution; after its last node the last piece is carried on with no burn")
    CUSTODY.mkdir(parents=True, exist_ok=True)
    (CUSTODY / "check.json").write_text(json.dumps(res, indent=1))
    print(f"check: {len(rows)} positions not yet in a solution; last fitted position {iso(last_fit, 16)} UTC")
    print(f"  {'night':10} {'stn':3} {'n':>2} {'days':>6} {'dRA':>8} {'dDec':>8} {'offset':>8} {'km':>7} {'scatter':>7}  verdict")
    for n in tab:
        print(f"  {n['date']} {n['stn']} {n['n']:2d} {n['days_after_last_fit']:6.1f} {n['dra']:+8.1f} {n['ddec']:+8.1f} {n['offset']:7.1f}\" "
              f"{n['offset_km']:7.0f} {n['scatter']:6.2f}\"  {n['verdict']}")
    print(f"  -> {verdict}")
    return res


# ---------------------------------------------------------------- fit
MON = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]


def manifests(live_only=True):
    out = [json.load(open(f)) for f in sorted(ORBITS.glob("*/window.json"))]
    return [m for m in out if not (live_only and m.get("superseded_by"))]


def span_label(j0, j1):
    a, b = Time(j0, format="jd").datetime, Time(j1, format="jd").datetime
    return f"{MON[a.month - 1]} {a.day} – {b.day}" if a.month == b.month else f"{MON[a.month - 1]} {a.day} – {MON[b.month - 1]} {b.day}"


def plan_windows(rows):
    """Group pending positions (gap > GAP_D starts a new group) and attach each group to the legacy
    November window, to a custody window it continues, or to a new one."""
    rows = sorted(rows, key=lambda r: r["jd"])
    groups, cur = [], [rows[0]]
    for r in rows[1:]:
        if r["jd"] - cur[-1]["jd"] > GAP_D:
            groups.append(cur); cur = [r]
        else:
            cur.append(r)
    groups.append(cur)
    lw0, lw1 = (Time(LEGACY_WINDOW[k], scale="utc").jd for k in ("t0", "t1"))
    plan = []
    for g in groups:
        j0, j1 = g[0]["jd"], g[-1]["jd"]
        if lw0 <= j0 and j1 <= lw1:
            plan.append(dict(kind="legacy", rows=g))
            continue
        prev = [m for m in manifests() if 0 < j0 - m["jd1"] <= GAP_D or (m["jd0"] <= j0 <= m["jd1"])]
        plan.append(dict(kind="extend" if prev else "new", rows=g, prev=prev[-1] if prev else None))
    return plan


def fit_window(j0, j1, prev=None):
    """fo fit of every accepted position in [j0, j1] (UTC JD) -> orbits/<first>_to_<last>/."""
    import novfit as N
    rows = [r for r in uniq(project_obs(accepted_only=True)) if j0 - 1e-6 <= r["jd"] <= j1 + 1e-6]
    a, b = Time(j0, format="jd").datetime, Time(j1, format="jd").datetime
    name = f"{a:%Y-%m-%d}_to_{b:%m-%d}"
    win = ORBITS / name
    obs = win / "obs"; obs.mkdir(parents=True, exist_ok=True)
    r80 = [r for r in rows if r["fmt"] == "80"]
    ades = [r for r in rows if r["fmt"] == "ades"]
    last_night = max(iso(r["jd"] - 0.25, 10) for r in rows)      # nights of an east-Asian site do not cross 0 h UTC + 6 h
    sets = {"all": rows, "minus_last": [r for r in rows if iso(r["jd"] - 0.25, 10) != last_night]}
    files = {}
    for tag, sub in sets.items():
        parts = [q["raw"] for q in sub if q["fmt"] == "80"]
        sa = [q for q in sub if q["fmt"] == "ades"]
        if sa:                                   # P13 weights of novfit.py: sigma = rms (+) plate-fit rms, time sigma 0.3 s
            tmp = obs / "_raw.psv"
            write_ades(tmp, sa)
            hl, hdr, rr = N.read_psv(tmp); tmp.unlink()
            for q in rr:
                fit = float(q["rmsFit"] or 0)
                for k in ("rmsRA", "rmsDec"):
                    q[k] = f"{math.hypot(float(q[k]), fit):.2f}"
                q["rmsTime"] = f"{P13_TIME_SIGMA:.1f}"
            N.write_psv(obs / f"_w_{tag}.psv", hl + "|rmsTime", hdr + ["rmsTime"], rr)
            parts.append((obs / f"_w_{tag}.psv").read_text().strip("\n")); (obs / f"_w_{tag}.psv").unlink()
        files[tag] = obs / f"obs_{tag}_w.txt"          # fo reads 80-column lines first, then ADES from its header on
        files[tag].write_text("\n".join(parts) + "\n")
    if ades:
        write_ades(obs / "obs_ades_as_given.psv", ades)
    med = float(np.median([r["jd"] for r in rows]))
    epoch = round(Time(med, format="jd", scale="utc").tt.jd - 0.5) + 0.5           # 0 h TT nearest the median position
    desig = rows[0]["desig"] or DESIG
    variants = {  # name: (obs set, extra fo args, settings, description)
        "grav": ("all", [], N.SETTINGS, "all positions, gravity only, PERTURBERS=7fe  [ADOPTED]"),
        "srp": ("all", ["-g", "17"], N.SETTINGS, "all positions + SRP (AMR free)"),
        # PERTURBERS=0 written out: fo_clean starts from the live ~/.find_orb/environ.dat, which may itself hold 7fe
        "p408": ("all", [], {"PERTURBERS": "0"}, "all positions, fo's own choice of perturbers (PERTURBERS=0)"),
        "minus_last": ("minus_last", [], N.SETTINGS, f"without the last night ({last_night}): blind test of that night"),
    }
    if len({iso(r["jd"] - 0.25, 10) for r in rows}) < 3:
        variants.pop("minus_last")
    res = {}
    for vn, (tag, extra, settings, desc) in variants.items():
        out = win / "best" if vn == "grav" else win / "variants" / vn
        r = N.run_fo([str(files[tag]), "-c", desig, "-h", "3", f"-tE{epoch}"] + extra, out_dir=str(out), settings=settings,
                     cfg_dir=str(ORBITS / "_fo_cfg"))
        if r.returncode != 0 or not (out / "elements.json").exists():
            print(r.stdout[-1500:]); print(f"  fo failed for {name}/{vn}")
            continue
        res[vn] = N.summarise(vn, out, desc)
        N.show(res[vn])
    assert "grav" in res, f"no adopted fit for {name}"
    (win / "checks").mkdir(exist_ok=True)
    (win / "checks" / "fit_variants.json").write_text(json.dumps(res, indent=1))
    tagE = f"epoch{Time(epoch, format='jd', scale='tt').strftime('%Y-%m-%d')}.0TT"
    shutil.copy2(win / "best" / "elements.txt", win / f"CE6_elements_{tagE}.txt")
    # geocentric state and covariance (km, km/s, ICRF) for the forecast: fo's covar.json is heliocentric ecliptic, AU and AU/day
    el = next(iter(json.load(open(win / "best" / "elements.json"))["objects"].values()))["elements"]
    import vis_common as V
    x = V.hpop.from_keplerian(el["a"] * V.AU, el["e"], el["i"], el["asc_node"], el["arg_per"], el["M"], anomaly_type="mean")
    cv = json.load(open(win / "best" / "covar.json"))
    eps = math.radians(23.439291111)
    R = np.array([[1, 0, 0], [0, math.cos(eps), -math.sin(eps)], [0, math.sin(eps), math.cos(eps)]])
    T = np.zeros((6, 6)); T[:3, :3] = R * V.AU; T[3:, 3:] = R * V.AU / 86400.0
    C = T @ np.array(cv["covar"])[:6, :6] @ T.T
    g = res["grav"]
    state = dict(object="Chang'e 6 orbiter, 2024-083A = NORAD 59627",
                 arc=f"{iso(j0, 16)} to {iso(j1, 16)} UTC; {g['n_obs']} positions, {g['n_used']} used",
                 epoch_jd_tt=float(el["epoch"]), frame="geocentric ICRF/J2000 equatorial", units="km, km/s",
                 source=f"fo fit orbits/{name}/best; PERTURBERS=7fe, DE440, gravity only",
                 state_fo=list(map(float, x)), covariance_epoch_jd_tt=float(cv["epoch"]), covariance_fo=C.tolist(),
                 note="covariance_fo is fo's formal covariance rotated to the equator and scaled to km, km/s; it belongs to "
                      "covariance_epoch_jd_tt, not to the state epoch")
    (win / f"CE6_state_{tagE}.json").write_text(json.dumps(state, indent=1))
    # blind test: the last night against the fit without it
    blind = None
    if "minus_last" in res:
        xm = next(iter(json.load(open(win / "variants/minus_last/elements.json"))["objects"].values()))["elements"]
        x0 = V.hpop.from_keplerian(xm["a"] * V.AU, xm["e"], xm["i"], xm["asc_node"], xm["arg_per"], xm["M"], anomaly_type="mean")
        tj1 = Time(j1, format="jd", scale="utc").tt.jd
        tr = V.hpop.propagate(x0, float(xm["epoch"]), scale="tt", start=min(0.0, float(Time(j0, format="jd", scale="utc").tt.jd - xm["epoch"])) - 0.1,
                              end=float(tj1 - xm["epoch"]) + 0.1, srp=False)
        last = oc_table([dict(r) for r in rows if iso(r["jd"] - 0.25, 10) == last_night], [(tr, -1e9, 1e9)])
        blind = by_night(last)
        for n in blind:
            print(f"   blind test, {n['date']} {n['stn']} from the fit without it: O-C ({n['dra']:+.1f}\", {n['ddec']:+.1f}\") = {n['offset']:.1f}\", "
                  f"scatter {n['scatter']:.2f}\"")
    old = json.load(open(win / "window.json")) if (win / "window.json").exists() else {}
    key = old.get("key") or f"{MON[a.month - 1].lower()}{a:%y}"
    man = dict(key=key, label=span_label(j0, j1), dir=name, fit=f"orbits/{name}/best", anchor=True, amr=0.0, jd0=j0, jd1=j1,
               utc0=iso(j0, 16), utc1=iso(j1, 16), epoch_jd_tt=float(el["epoch"]), n_obs=g["n_obs"], n_used=g["n_used"],
               rms_arcsec=g["elements"]["rms_residual"], state=f"orbits/{name}/CE6_state_{tagE}.json", blind_last_night=blind,
               amr_fit=res.get("srp", {}).get("elements", {}).get("AMR"), amr_sigma=res.get("srp", {}).get("elements", {}).get("AMR sigma"),
               fitted_utc=Time.now().utc.isot[:19] + "Z")
    (win / "window.json").write_text(json.dumps(man, indent=1))
    if prev and prev["dir"] != name:                     # a longer arc replaces the earlier window (its folder is kept)
        pm = ORBITS / prev["dir"] / "window.json"
        d = json.load(open(pm)); d["superseded_by"] = name
        pm.write_text(json.dumps(d, indent=1))
        man["key"] = prev["key"]; (win / "window.json").write_text(json.dumps(man, indent=1))
    print(f"   -> orbits/{name}/ ({man['label']}, key {man['key']})")
    return man


def fit():
    rows, _ = pending()
    if not rows:
        print("fit: nothing pending"); return []
    done = []
    for p in plan_windows(rows):
        g = p["rows"]
        print(f"fit: {len(g)} positions {iso(g[0]['jd'], 16)} .. {iso(g[-1]['jd'], 16)} -> {p['kind']} window")
        if p["kind"] == "legacy":                        # the November window keeps its own script and variants
            subprocess.run([PY, str(ROOT / "scripts" / LEGACY_WINDOW["script"])], check=True, cwd=ROOT)
            done.append(dict(key=LEGACY_WINDOW["key"], dir=LEGACY_WINDOW["dir"], kind="legacy"))
        else:
            j0 = min(g[0]["jd"], p["prev"]["jd0"]) if p["prev"] else g[0]["jd"]
            done.append(fit_window(j0, g[-1]["jd"], p["prev"]))
    return done


# ---------------------------------------------------------------- solve
def solve():
    """Year trajectory: --extend when the new positions lie beyond the saved solution, --polish otherwise."""
    import vis_common as V
    import dv_solve
    Y = np.load(V.DATA / "year_traj_dv0.1.npz")
    obs = dv_solve.load_obs()
    beyond = obs[-1]["tt"] + 0.01 - float(Y["nodes"][-1])
    mode = "--extend" if beyond > 2 * dv_solve.NODE_SEP else "--polish"
    keep = CUSTODY / "previous"; keep.mkdir(parents=True, exist_ok=True)
    shutil.copy2(V.DATA / "year_summary_dv0.1.json", keep / "year_summary_dv0.1.json")     # burn list before this update
    (keep / "README.txt").write_text("Summary of the year solution as it was before the last custody.py solve; status and the page "
                                     "compare burn lists with it.  The trajectory file itself is in the git history of plots/data/.\n")
    print(f"solve: {len(obs)} positions, last {V.utc_str(obs[-1]['tt'])}; saved solution ends {V.utc_str(float(Y['nodes'][-1]))} -> dv_solve.py {mode}")
    subprocess.run([PY, str(ROOT / "scripts/dv_solve.py"), mode], check=True, cwd=ROOT)


# ---------------------------------------------------------------- forecast
SKY_LIMITS = (60.0, 300.0, 1800.0)      # arcsec: 1', 5', 30' (97.5 % of the clones inside)
PATTERN_KM = 45e3                       # a pass keeps the pattern if it is behind the Moon and closer than this


def newest_state():
    live = manifests()
    if live:
        m = max(live, key=lambda q: q["jd1"])
        S = json.load(open(ROOT / m["state"]))
        return m["dir"], S["covariance_epoch_jd_tt"], np.array(S["covariance_fo"])
    S = json.load(open(ORBITS / LEGACY_WINDOW["dir"] / "CE6_state_epoch2026-11-24.0TT.json"))
    return LEGACY_WINDOW["dir"], S["epoch_jd_tt"], np.array(S["covariance_hpop_formal"])


def forecast(n=400, scale=4.0, site="P13"):
    """Clones of the newest window orbit about the year solution's prediction (no burn after the last node)."""
    import vis_common as V
    import dv_solve
    Y = np.load(V.DATA / "year_traj_dv0.1.npz")
    t, amr = Y["nodes"], float(Y["amr"])
    t_end = float(Y["jd"][-1])
    obs = dv_solve.load_obs()
    t_last = obs[-1]["tt"]
    win, tc, C = newest_state()
    assert t[-2] < tc < t_end, "the newest window's covariance epoch is not on the last piece"
    force = {k: v for k, v in dv_solve.FORCE.items() if k not in ("cr",)}
    nom = V.hpop.propagate(Y["X"][-1], float(t[-2]), scale="tt", end=float(t_end - t[-2]) + 0.02, amr=amr, **dv_solve.FORCE)
    x0 = nom.states(V.tt(tc))
    rng = np.random.default_rng(42)
    X = np.vstack([x0, rng.multivariate_normal(x0, C * scale, n)])             # member 0 = nominal
    step = 1800.0
    R = V.hpop.propagate_many(X, V.tt(tc), V.tt(t_end), step_sec=step, scale="tt", procs=9, cr=1.0, amr=amr, **force)
    assert not R["errors"], R["errors"]
    tm, st = R["times"], R["states"]
    jd = tm.tt.jd
    ok = jd >= t_last - 0.5
    ym = V.moon_state(jd)
    u = st[:, :, :3] / np.linalg.norm(st[:, :, :3], axis=2)[:, :, None]
    sep = np.degrees(np.arccos(np.clip((u[1:] * u[0][None]).sum(2), -1, 1))) * 3600          # (n, T) arcsec, geocentric
    p50, p84, p975 = np.percentile(sep, [50, 84, 97.5], axis=0)
    ju = tm.utc.jd                                                            # the clone grid starts at the covariance epoch:
    hours = np.arange(np.ceil((ju[ok][0]) * 24), np.floor(ju[-1] * 24) + 1) / 24.0      # read it off on whole UTC hours
    h975 = np.interp(hours, ju, p975)
    horizon = {}
    for lim in SKY_LIMITS:
        k = np.where(h975 > lim)[0]
        horizon[f"{lim / 60:g}'"] = iso(hours[k[0]], 16) if len(k) else None
    r0, m0 = np.linalg.norm(st[0, :, :3], axis=1), np.linalg.norm(st[0, :, :3] - ym[:, :3], axis=1)
    daily = [dict(utc=iso(d, 16), p50=float(np.interp(d, ju, p50)), p84=float(np.interp(d, ju, p84)), p975=float(np.interp(d, ju, p975)),
                  r_km=float(np.interp(d, ju, r0)), moon_km=float(np.interp(d, ju, m0)))
             for d in np.arange(np.ceil(V.tt(t_last).utc.jd - 0.5) + 0.5, ju[-1] + 1e-6, 1.0)]
    # lunar passes: nominal times, clone distances at their own minimum inside +-2 d
    dm = np.linalg.norm(st[:, :, :3] - ym[None, :, :3], axis=2)
    passes = []
    for tp, d, i in V.lunar_passes(jd, st[0], ym, 150e3):
        if jd[i] < t_last - 14:
            continue
        m = np.abs(jd - jd[i]) < 2.0
        dmin = dm[:, m].min(1)
        kk = np.where(m)[0][dm[:, m].argmin(1)]
        rot = V.rotating(st[np.arange(len(kk)), kk, :3], ym[kk])
        keep = (rot[:, 0] > 1) & (dmin < PATTERN_KM)
        passes.append(dict(utc=V.utc_str(tp), d_km=float(d), predicted=bool(tp > t_last), behind=bool(rot[0, 0] > 1),
                           keeps_pattern=bool(keep[0]), clones_keep_pattern=float(keep[1:].mean()),
                           d_km_pct=[float(v) for v in np.percentile(dmin[1:], [2.5, 50, 97.5])]))
    npat = 0
    for q in [q for q in passes if q["predicted"]]:
        if not q["keeps_pattern"]:
            break
        npat += 1
    # topocentric ephemeris of the nominal for one site, hourly, with the spread
    te = Time(np.ceil(V.tt(t_last).utc.jd * 24) / 24 + np.arange(0, int((t_end - t_last) * 24) - 1) / 24.0, format="jd", scale="utc")
    e = nom.radec(te, site)
    s68, s95 = (np.interp(te.tt.jd, jd, v) for v in np.percentile(sep, [68.3, 95], axis=0))
    name = f"ephem_{site}_{te[0].strftime('%Y-%m-%d')}_{te[-1].strftime('%m-%d')}.csv"
    CUSTODY.mkdir(parents=True, exist_ok=True)
    for f in CUSTODY.glob(f"ephem_{site}_*.csv"):
        f.unlink()
    rows = [f"# CE6 (2024-083A) ephemeris for {site}: year solution of dv_solve.py, last piece from {V.utc_str(float(t[-2]))} UTC carried on "
            f"with no burn; SRP AMR {amr:.4f} m2/kg; {V.hpop.EPHEMERIS_NAME}; astrometric (light-time); sky_unc = geocentric spread of {n} clones; "
            f"covariance of orbits/{win} x {scale:g}",
            "utc,ra_deg,dec_deg,ra_hms,dec_dms,total_rate_arcsec_min,pa_deg,distance_km,alt_deg,az_deg,sun_alt_deg,lunar_elong_deg,"
            "sky_unc68_arcsec,sky_unc95_arcsec"]
    for k in range(len(te)):
        ra, de = e["ra_deg"][k], e["dec_deg"][k]
        h = ra / 15; hh = int(h); mm = int((h - hh) * 60); ss = ((h - hh) * 60 - mm) * 60
        ad = abs(de); dd = int(ad); dmn = int((ad - dd) * 60); ds = ((ad - dd) * 60 - dmn) * 60
        rows.append(f"{te[k].iso[:19]},{ra:.6f},{de:.6f},{hh:02d} {mm:02d} {ss:06.3f},{'-' if de < 0 else '+'}{dd:02d} {dmn:02d} {ds:05.2f},"
                    f"{e['total_rate'][k]:.3f},{e['pa'][k]:.2f},{e['distance_km'][k]:.1f},{e['altitude_deg'][k]:.2f},{e['azimuth_deg'][k]:.2f},"
                    f"{e['sun_alt_deg'][k]:.2f},{e['lunar_elong'][k]:.2f},{s68[k]:.1f},{s95[k]:.1f}")
    (CUSTODY / name).write_text("\n".join(rows) + "\n")
    res = dict(run_utc=Time.now().utc.isot[:19] + "Z", window=win, n_clones=n, cov_scale=scale, amr=amr,
               last_obs_utc=V.utc_str(t_last), last_node_utc=V.utc_str(float(t[-2])), pred_end_utc=V.utc_str(t_end),
               horizon_utc=horizon, passes=passes, pattern_passes_predicted=npat, daily=daily, ephemeris=f"orbits/custody/{name}",
               note="no burn after the last node; spread = geocentric direction of the clones about the nominal, 50 / 84 / 97.5 %; "
                    "horizon = first time the 97.5 % spread passes the limit")
    (CUSTODY / "forecast.json").write_text(json.dumps(res, indent=1))
    print(f"forecast: {n} clones, covariance of {win} x {scale:g}, to {res['pred_end_utc']} UTC")
    for q in passes:
        print(f"  pass {q['utc']}  {q['d_km'] / 1e3:6.1f}k km  {'predicted' if q['predicted'] else 'observed span'}  "
              f"clones {q['d_km_pct'][0] / 1e3:.1f}-{q['d_km_pct'][2] / 1e3:.1f}k  keep the pattern {q['clones_keep_pattern'] * 100:.0f} %")
    for d in daily[::3]:
        print(f"  {d['utc']}  spread 50/84/97.5 % {d['p50']:8.0f} {d['p84']:8.0f} {d['p975']:8.0f}\"   r {d['r_km'] / 1e3:.0f}k  Moon {d['moon_km'] / 1e3:.0f}k km")
    print("  97.5 % spread passes " + ", ".join(f"{k} on {v}" for k, v in horizon.items()))
    print(f"  -> orbits/custody/{name}")
    return res


# ---------------------------------------------------------------- page
def page(phone=True):
    """Export, build, check; the phone test (2 min) can be skipped with --no-phone."""
    import c3d_check
    node = c3d_check.node()                              # a node that actually runs (see c3d_check.node)
    steps = [[PY, "scripts/c3d_export.py"], [node, "scripts/c3d_build.mjs"], [PY, "scripts/c3d_check.py"]]
    if phone:
        steps.append([node, "scripts/c3d_phone_test.mjs"])
    for cmd in steps:
        print("page:", " ".join(cmd), flush=True)
        subprocess.run(cmd, check=True, cwd=ROOT)


# ---------------------------------------------------------------- status
def status():
    import vis_common as V
    S = json.load(open(V.DATA / "year_summary_dv0.1.json"))
    Y = np.load(V.DATA / "year_traj_dv0.1.npz")
    b = S["bridges"][0]
    rd = lambda f: json.load(open(CUSTODY / f)) if (CUSTODY / f).exists() else None  # noqa: E731
    chk, fc = rd("check.json"), rd("forecast.json")
    log = json.load(open(LOG)) if LOG.exists() else []
    wins = manifests()
    last = max(wins, key=lambda q: q["jd1"]) if wins else None
    prev = rd("previous/year_summary_dv0.1.json")
    old_t = {round(i["jd"], 4) for i in prev["bridges"][0]["impulses"]} if prev else set()
    st = dict(
        updated_utc=Time.now().utc.isot[:19] + "Z", object="Chang'e 6 orbiter, 2024-083A",
        last_obs_utc=fc["last_obs_utc"] if fc else None, n_positions=S["fit"]["n_obs"], chi2=S["fit"]["chi2"],
        n_residuals=2 * S["fit"]["n_obs"], rms_arcsec=S["fit"]["rms_arcsec"], amr=S["fit"]["amr"],
        n_burns=len(b["impulses"]), sum_dv_ms=b["sum_dv_ms"], seam_km=b["max_seam_km"],
        new_burns=[dict(utc=i["utc"], mag_ms=i["mag_ms"], moon_km=i["moon_km"]) for i in b["impulses"] if round(i["jd"], 4) not in old_t]
        if prev else None,
        prediction_end_utc=V.utc_str(float(Y["jd"][-1])), check=chk, newest_window=last, forecast=fc,
        # counts only: the log itself (source folder, nights of every file) stays in obs/, which is local
        last_ingest=dict(run_utc=log[-1]["run_utc"], n_new=log[-1]["n_new"], n_archived_before_track=log[-1]["n_archived_before_track"],
                         files=[dict(file=f["file"], rows=f["rows"], new=f["new"]) for f in log[-1]["files"]]) if log else None)
    CUSTODY.mkdir(parents=True, exist_ok=True)
    (CUSTODY / "status.json").write_text(json.dumps(st, indent=1))
    L = ["# Chang'e 6 orbiter: custody status", "",
         f"Written by `scripts/custody.py status` on {st['updated_utc'][:10]}. Times are UTC.", ""]
    if chk:
        L += ["## Recovery", "",
              f"New positions against the solution that ended on {chk['solution_last_fitted_utc'][:16].replace('T', ' ')} "
              f"(carried on with no burn): **{chk['verdict']}**.", "",
              "| night | site | n | days after the last fitted position | O−C RA, Dec | offset | on the sky plane |", "|---|---|---|---|---|---|---|"]
        L += [f"| {n['date']} | {n['stn']} | {n['n']} | {n['days_after_last_fit']:.1f} | {n['dra']:+.1f}″, {n['ddec']:+.1f}″ | "
              f"{n['offset']:.1f}″ | {n['offset_km']:.0f} km |" for n in chk["nights"]]
        L.append("")
    if last:
        bl = (last.get("blind_last_night") or [None])[0]
        L += ["## Newest window", "",
              f"`orbits/{last['dir']}/`: {last['label']}, {last['n_used']} of {last['n_obs']} positions, {last['rms_arcsec']:.2f}″ rms "
              f"(find_orb, all planets, gravity only)."
              + (f" The fit without the last night puts that night {bl['offset']:.0f}″ away." if bl else ""), ""]
    L += ["## Trajectory", "",
          f"{st['n_positions']} positions, χ² {st['chi2']:.1f} for {st['n_residuals']} residuals, {st['n_burns']} burns, "
          f"{st['sum_dv_ms']:.2f} m/s in total, SRP area/mass {st['amr']:.4f} m²/kg, worst seam {st['seam_km']:.2f} km.", ""]
    if st["new_burns"] is not None:
        L += ["Burns added by this update: " + ("; ".join(f"{i['utc']}, {i['mag_ms']:.2f} m/s" for i in st["new_burns"]) or "none") + ".", ""]
    if fc:
        L += ["## Prediction", "",
              f"No burn after the last fitted one ({b['impulses'][-1]['utc']}, {b['impulses'][-1]['mag_ms']:.2f} m/s); drawn to "
              f"{fc['pred_end_utc']}. {fc['n_clones']} clones, covariance of "
              f"`orbits/{fc['window']}` × {fc['cov_scale']:g}.", "",
              "| lunar pass | distance | clones, 2.5–97.5 % | clones that keep the pattern |", "|---|---|---|---|"]
        L += [f"| {q['utc']}{'' if q['predicted'] else ' (inside the data)'} | {q['d_km']:,.0f} km | {q['d_km_pct'][0]:,.0f}–{q['d_km_pct'][2]:,.0f} km | "
              f"{q['clones_keep_pattern'] * 100:.0f} % |" for q in fc["passes"]]
        L += ["", "97.5 % of the clones leave a circle of " + ", ".join(f"{k.replace(chr(39), '′')} on {v.replace('T', ' ') if v else 'never (inside the span)'}"
                                                                         for k, v in fc["horizon_utc"].items())
              + ". A burn ends the prediction sooner: the reconstruction has one about every "
              + f"{(b['impulses'][-1]['jd'] - b['impulses'][0]['jd']) / (len(b['impulses']) - 1):.0f} days.", "",
              "| date (0 h) | spread 50 % | 84 % | 97.5 % | geocentric distance | from the Moon |", "|---|---|---|---|---|---|"]
        fmt = lambda a: f"{a:.0f}″" if a < 120 else (f"{a / 60:.1f}′" if a < 7200 else f"{a / 3600:.1f}°")  # noqa: E731
        L += [f"| {d['utc'][:10]} | {fmt(d['p50'])} | {fmt(d['p84'])} | {fmt(d['p975'])} | {d['r_km']:,.0f} km | {d['moon_km']:,.0f} km |"
              for d in fc["daily"][::2]]
        L += ["", f"Ephemeris with the spread, hourly: `{fc['ephemeris']}`.", ""]
    (CUSTODY / "STATUS.md").write_text("\n".join(L))
    print(f"status -> {(CUSTODY / 'STATUS.md').relative_to(ROOT)}, status.json")
    return st


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("step", choices=["ingest", "check", "fit", "solve", "forecast", "page", "status", "run"])
    ap.add_argument("src", nargs="?", default=str(SRC_DEFAULT))
    ap.add_argument("--no-phone", action="store_true", help="page: skip the phone / tablet test")
    a = ap.parse_args()
    if a.step == "ingest":
        ingest(a.src)
    elif a.step == "check":
        check()
    elif a.step == "fit":
        fit()
    elif a.step == "solve":
        solve()
    elif a.step == "forecast":
        forecast()
    elif a.step == "page":
        page(not a.no_phone)
    elif a.step == "status":
        status()
    else:                                                # run: every step; an update only when something is new
        ingest(a.src)
        res = check()
        if res is None:
            print("run: no new positions; forecast and status refreshed, trajectory and page left as they are")
        else:
            fit()
            solve()
        forecast()
        if res is not None:
            page(not a.no_phone)
        status()
