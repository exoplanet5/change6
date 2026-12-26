#!/usr/bin/env python
"""November 2026 orbit of CE6 (A11KcOp): NEOCP Nov 22-23 + P13 (Baihuashan) Nov 23-29 + NEOCP (Z84) Nov 30.

Builds the fo input files in orbits/2026-11-22_to_11-30/obs/, runs fo (through the
bill-gray fo_clean wrapper, so ~/.find_orb is never written) for a set of variants and
writes checks/fit_variants.json with elements at a common epoch, per-station residual
statistics and the fo covariance. The adopted variant (all_w) goes to best/ and its
elements.txt is copied to CE6_elements_epoch2026-11-24.0TT.txt; the others go to
variants/<name>/. Paths: scripts/nov_paths.py.

    python scripts/novfit.py            # all variants
    python scripts/novfit.py all_w      # one variant

P13 weighting: the ADES rmsRA/rmsDec in obs/CE6-P13.txt are centroid-only (0.10-0.50";
mean 0.22") while the P13 positions scatter 0.30" per coordinate about the orbit
(chi/coord 1.7). The '_w' P13 file sets rmsRA = rmsDec = sqrt(rms^2 + rmsFit^2), i.e.
adds the plate-fit rms in quadrature, which brings P13 to chi/coord ~1, and adds
rmsTime = 0.3 s (fo otherwise uses 1 s and stretches the error ellipse along the
0.45"/s motion). NEOCP obs keep fo's defaults (0.5", 1 s).
"""
import json, math, os, shutil, sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, os.path.expanduser("~/.claude/skills/bill-gray"))
from fo_clean import run_fo  # noqa: E402

from nov_paths import ROOT, OBS, CHECKS, ELEMENTS, FO_CFG, BEST_VARIANT, fit_dir  # noqa: E402

EPOCH_JDT = 2461368.5            # 2026 Nov 24.0 TT (obs Nov 22.375 - 30.216; epoch kept from the Nov 22-25 fit)
DESIG = "A11KcOp"

P13_TIME_SIGMA = 0.3             # s (ADES rmsTime written into the weighted P13 file)
NEOCP = [ROOT / "obs" / "apparition_11.txt",   # 29 obs, Nov 22.375-23.135 (A11KcOp)
         ROOT / "obs" / "apparition_12.txt"]   # 4 obs, Nov 30.211-30.216 (A11KcOp, Z84), after the Nov 26 lunar pass
P13 = ROOT / "obs" / "CE6-P13.txt"             # 27 obs, Nov 23.435-29.824, ADES PSV (22 to Nov 25.547 until 2026-12-26;
                                               # custody.py ingest added Nov 25.668, 25.676 and three of Nov 29)
PASS_UTC = "2026-11-26"                        # the lunar pass inside the window; "pre30" = everything before it


def read_psv(path):
    lines = [ln.rstrip("\n") for ln in open(path) if ln.strip()]
    hdr = [h.strip() for h in lines[0].split("|")]
    rows = [dict(zip(hdr, [c.strip() for c in ln.split("|")])) for ln in lines[1:]]
    return lines[0], hdr, rows


def write_psv(path, hdr_line, hdr, rows):
    widths = [len(c) for c in hdr_line.split("|")]
    out = [hdr_line]
    for r in rows:
        cells = []
        for h, w in zip(hdr, widths):
            v = r.get(h, "")
            cells.append(v.rjust(w) if v else " " * w)
        out.append("|".join(cells))
    Path(path).write_text("\n".join(out) + "\n")


def build_obs():
    OBS.mkdir(parents=True, exist_ok=True)
    neocp = [ln.rstrip("\n") for f in NEOCP for ln in open(f) if len(ln.rstrip("\n")) >= 80]
    pre = [ln for ln in neocp if " 11 30." not in ln]
    hdr_line, hdr, rows = read_psv(P13)
    # weighted copy: plate-fit rms added in quadrature
    w_rows = []
    for r in rows:
        rr = dict(r)
        fit = float(r["rmsFit"])
        for k in ("rmsRA", "rmsDec"):
            rr[k] = f"{math.hypot(float(r[k]), fit):.2f}"
        w_rows.append(rr)
    write_psv(OBS / "obs_p13_w1s.psv", hdr_line, hdr, w_rows)
    # + time sigma: P13 along-track rms 0.27" < cross-track 0.36" at 0.48"/s, so its
    # timing is good to <~0.3 s; fo's default time sigma (1 s, sigma.txt) is kept for NEOCP,
    # whose sites show 0.3-2.6 s along-track offsets.
    for rr in w_rows:
        rr["rmsTime"] = f"{P13_TIME_SIGMA:.1f}"
    write_psv(OBS / "obs_p13_w.psv", hdr_line + "|rmsTime", hdr + ["rmsTime"], w_rows)
    (OBS / "obs_p13.psv").write_text(open(P13).read())
    (OBS / "obs_neocp.txt").write_text("\n".join(neocp) + "\n")
    p13_raw = open(P13).read().strip("\n")
    p13_w1 = (OBS / "obs_p13_w1s.psv").read_text().strip("\n")
    p13_w = (OBS / "obs_p13_w.psv").read_text().strip("\n")
    # fo reads 80-col lines first, then switches to ADES PSV at the header line
    (OBS / "obs_all.txt").write_text("\n".join(neocp) + "\n" + p13_raw + "\n")
    (OBS / "obs_all_w1s.txt").write_text("\n".join(neocp) + "\n" + p13_w1 + "\n")
    (OBS / "obs_all_w.txt").write_text("\n".join(neocp) + "\n" + p13_w + "\n")
    pre_rows = [rr for rr in w_rows if rr["obsTime"] < PASS_UTC]
    write_psv(OBS / "obs_p13_pre_w.psv", hdr_line + "|rmsTime", hdr + ["rmsTime"], pre_rows)
    (OBS / "obs_pre30_w.txt").write_text("\n".join(pre) + "\n" + (OBS / "obs_p13_pre_w.psv").read_text().strip("\n") + "\n")


VARIANTS = {
    # name: (obs file, extra fo args, description)
    "neocp":     ("obs_neocp.txt", [], "NEOCP only, Nov 22-23 and Nov 30 (published A11KcOp set)"),
    "pre30":     ("obs_pre30_w.txt", [], "Nov 22-25 only, before the Nov 26 pass (51 obs until 2026-12-26, 53 with the two later P13 positions of Nov 25)"),
    "p13":       ("obs_p13_w.psv", [], "P13 Nov 23-29 only, weighted"),
    "all":       ("obs_all.txt", [], "all, P13 ADES sigmas as given"),
    "all_w1s":   ("obs_all_w1s.txt", [], "all, P13 sigma = rms (+) rmsFit, time sigma 1 s"),
    "all_w":     ("obs_all_w.txt", [], "all, P13 sigma = rms (+) rmsFit, time sigma 0.3 s  [ADOPTED]"),
    "all_w_srp": ("obs_all_w.txt", ["-g", "17"], "all weighted + SRP (AMR free)"),
}


# PERTURBERS=7fe (all planets + Moon). fo's automatic choice for this object is 0x408
# (Sun/Earth/Moon). fo integrates heliocentrically and takes the Earth from DE440, so with
# 0x408 the Earth feels Venus/Jupiter/... and the object does not: a spurious geocentric
# acceleration of 1.4e-10 km/s^2 (Venus near inferior conjunction), 2 km in +-2 d against
# HPOP and a point-mass referee. 7fe removes it (see README, "fo perturbers").
SETTINGS = {"PERTURBERS": "7fe"}


def run_variant(name, settings=None, suffix=""):
    obs, extra, desc = VARIANTS[name]
    out = fit_dir(name + suffix)
    args = [str(OBS / obs), "-c", DESIG, "-h", "3", f"-tE{EPOCH_JDT}"] + extra
    r = run_fo(args, out_dir=str(out), settings=SETTINGS if settings is None else settings, cfg_dir=str(FO_CFG))
    if r.returncode != 0:
        print(r.stdout[-2000:]); raise SystemExit(f"fo failed for {name}")
    return summarise(name, out, desc)


def summarise(name, out, desc):
    out = Path(out)
    el = next(iter(json.load(open(out / "elements.json"))["objects"].values()))["elements"]
    res = next(iter(json.load(open(out / "total.json"))["objects"].values()))["observations"]["residuals"]
    au = 149597870.7
    keys = ["epoch", "a", "e", "i", "asc_node", "arg_per", "M", "q", "Q", "P", "Tp_iso",
            "rms_residual", "weighted_rms_residual", "U", "H"]
    E = {k: el.get(k) for k in keys}
    for k in ("a", "q", "Q"):
        E[k + "_km"] = el[k] * au
        E[k + "_km_sigma"] = el.get(k + " sigma", float("nan")) * au
    for k in ("e", "i", "asc_node", "arg_per", "M", "P", "Tp"):
        E[k + "_sigma"] = el.get(k + " sigma")
    for k in el:
        if "AMR" in k or k.startswith("A1"):
            E[k] = el[k]
    st = defaultdict(list)
    for x in res:
        st[(x["iso date"][:10], x["obscode"])].append(x)
    per = []
    for (dt, code), rr in sorted(st.items()):
        a = np.array([[x["dRA"], x["dDec"], x["sigma_1"]] for x in rr])
        use = np.array([x["incl"] for x in rr], bool)
        u = a[use] if use.any() else a[:0]
        per.append(dict(date=dt, site=code, n=len(rr), used=int(use.sum()),
                        mean_dRA=float(u[:, 0].mean()) if len(u) else None,
                        mean_dDec=float(u[:, 1].mean()) if len(u) else None,
                        rms=float(np.sqrt(((u[:, 0] ** 2 + u[:, 1] ** 2) / 2).mean())) if len(u) else None,
                        chi=float(np.sqrt(((u[:, 0] ** 2 + u[:, 1] ** 2) / u[:, 2] ** 2 / 2).mean())) if len(u) else None,
                        rejected=[(x["iso date"][11:19], round(x["dRA"], 2), round(x["dDec"], 2))
                                  for x in rr if not x["incl"]]))
    cov = json.load(open(out / "covar.json"))
    n_used = sum(1 for x in res if x["incl"])
    return dict(name=name, desc=desc, out=str(out.relative_to(ROOT)), n_obs=len(res), n_used=n_used,
                elements=E, per_night_site=per,
                covar_epoch_jdt=cov["epoch"], covar_state_helio_ecl_au=cov["state_vect"],
                covar_helio_ecl_au=cov["covar"])


def show(s):
    E = s["elements"]
    amr = {k: v for k, v in E.items() if "AMR" in k}
    print(f"\n== {s['name']}: {s['desc']}  [{s['n_used']}/{s['n_obs']} obs, rms {E['rms_residual']:.2f}\"]")
    print(f"   a {E['a_km']:.0f}±{E['a_km_sigma']:.0f} km  e {E['e']:.5f}±{E['e_sigma']:.5f}  "
          f"i {E['i']:.4f}±{E['i_sigma']:.4f}  Ω {E['asc_node']:.4f}±{E['asc_node_sigma']:.4f}  "
          f"ω {E['arg_per']:.3f}±{E['arg_per_sigma']:.3f}  P {E['P']:.3f}±{E['P_sigma']:.3f} d  "
          f"q {E['q_km']:.0f}  Q {E['Q_km']:.0f}  Tp {E['Tp_iso']}  {amr if amr else ''}")
    for p in s["per_night_site"]:
        if p["used"]:
            print(f"   {p['date']} {p['site']} {p['used']:2d}/{p['n']:2d}  mean ({p['mean_dRA']:+.2f},{p['mean_dDec']:+.2f})"
                  f"  rms {p['rms']:.2f}  chi {p['chi']:.2f}  rej {p['rejected'] or ''}")
        else:
            print(f"   {p['date']} {p['site']}  0/{p['n']}  rej {p['rejected']}")


if __name__ == "__main__":
    build_obs()
    names = sys.argv[1:] or list(VARIANTS)
    allres = {}
    CHECKS.mkdir(parents=True, exist_ok=True)
    jf = CHECKS / "fit_variants.json"
    if jf.exists():
        allres = json.load(open(jf))
    for n in names:
        s = run_variant(n)
        show(s)
        allres[n] = s
        if n == BEST_VARIANT:
            shutil.copy2(fit_dir(n) / "elements.txt", ELEMENTS)
            print(f"   -> {ELEMENTS.relative_to(ROOT)}")
    if "all_w" in names:             # fo's default perturbers, kept for comparison
        # PERTURBERS=0 is written out: fo_clean builds its config from the live ~/.find_orb/environ.dat, which has
        # held PERTURBERS=7fe since 2026-12-21, so an empty settings dict no longer gives fo's own choice
        s = run_variant("all_w", settings={"PERTURBERS": "0"}, suffix="_p408")
        s["desc"] += "  (fo default PERTURBERS: Sun/Earth/Moon only)"
        show(s)
        allres["all_w_p408"] = s
    jf.write_text(json.dumps(allres, indent=1))
    print(f"\nwrote {jf}")
