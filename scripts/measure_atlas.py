#!/usr/bin/env python
"""Measure a trailed moving target in ATLAS SBN cutouts from catch-atlas runs.

For each frame of a catch-atlas run that has a FITS cutout:

1. Time: shutter mid-time from the DFM blade timestamps
   ((DFM0+DFM1)/2 + (DFM2+DFM3)/2) / 2, falling back to MJD-OBS + EXPTIME/2.
2. Plate: the header TPV WCS (ATLAS-RefCat2), checked against Gaia DR3 stars
   (VizieR I/355, proper motion applied to the frame epoch) and corrected
   with a local affine fit in the tangent plane (mean offset if < 8 stars).
3. Target: background-subtracted image; candidates near the prediction
   (within k*sigma along the line of variations); each is fitted with a
   trailed Gaussian (line segment convolved with a Gaussian), length and
   PA starting from the predicted trail.  Candidates that coincide with a
   Gaia star (G < 20) are rejected unless the trail is clearly resolved.
4. Photometry: model flux -> o/c AB mag with the header MAGZPT
   (m = zp - 2.5 log10(ADU/s)), checked against Gaia G of field stars.

Output: <out>/<label>_meas.csv (all frames, with flags) and
<out>/<label>_good.obs (MPC 80-column, detections passing the cuts),
plus <out>/png/<obsid>.png stamps for vetting.

    measure_atlas.py RUN [RUN ...] --out DIR --label NAME [--desig CE6ATLS]
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time

warnings.filterwarnings("ignore")

CACHE = Path.home() / ".cache" / "catch-atlas" / "gaia_dr3"
CACHE.mkdir(parents=True, exist_ok=True)


# ------------------------------------------------------------------ helpers
def load_wcs(h):
    from astropy.wcs import WCS
    h = h.copy()
    if "TPV" in str(h.get("CTYPE1", "")):
        for k in list(h.keys()):
            if k.split("_")[0] in ("A", "B", "AP", "BP") and "_" in k:
                del h[k]
    return WCS(h)


def mid_time(h) -> tuple[float, float, str]:
    """(mjd_utc_mid, exptime_s, method)."""
    try:
        d = [float(h[f"MJD-DFM{i}"]) for i in range(4)]
        t_open = 0.5 * (d[0] + d[1])
        t_close = 0.5 * (d[2] + d[3])
        if 0 < (t_close - t_open) * 86400 < 400:
            return 0.5 * (t_open + t_close), (t_close - t_open) * 86400, "dfm"
    except (KeyError, ValueError):
        pass
    exp = float(h["EXPTIME"])
    return float(h["MJD-OBS"]) + exp / 2 / 86400, exp, "mjdobs"


def tangent(ra, dec, ra0, dec0):
    """Gnomonic projection (deg in, arcsec out)."""
    ra, dec, ra0, dec0 = map(np.radians, (ra, dec, ra0, dec0))
    c = np.sin(dec0) * np.sin(dec) + np.cos(dec0) * np.cos(dec) * np.cos(ra - ra0)
    xi = np.cos(dec) * np.sin(ra - ra0) / c
    eta = (np.cos(dec0) * np.sin(dec) - np.sin(dec0) * np.cos(dec) * np.cos(ra - ra0)) / c
    return np.degrees(xi) * 3600, np.degrees(eta) * 3600


def untangent(xi, eta, ra0, dec0):
    xi, eta = np.radians(np.asarray(xi) / 3600), np.radians(np.asarray(eta) / 3600)
    ra0, dec0 = np.radians(ra0), np.radians(dec0)
    rho = np.hypot(xi, eta)
    c = np.arctan(rho)
    with np.errstate(invalid="ignore", divide="ignore"):
        dec = np.arcsin(np.cos(c) * np.sin(dec0) + np.where(rho > 0, eta * np.sin(c) * np.cos(dec0) / rho, 0))
        ra = ra0 + np.arctan2(xi * np.sin(c), rho * np.cos(dec0) * np.cos(c) - eta * np.sin(dec0) * np.sin(c))
    return np.degrees(ra) % 360, np.degrees(dec)


_SESSION = None


def _gaia_fetch(ra, dec, radius_arcmin):
    """Gaia DR3 cone (epoch 2016.0) from the ESA TAP, CfA VizieR as fallback.
    Returns columns ra, dec, pmra, pmdec, g (mas/yr, mag)."""
    import io
    import time
    import requests
    global _SESSION
    if _SESSION is None:
        _SESSION = requests.Session()
    r_deg = radius_arcmin / 60
    q = ("SELECT ra,dec,pmra,pmdec,phot_g_mean_mag FROM gaiadr3.gaia_source WHERE "
         f"1=CONTAINS(POINT(ra,dec),CIRCLE({ra:.6f},{dec:.6f},{r_deg:.5f})) AND phot_g_mean_mag<20.5")
    last = None
    for attempt in range(4):
        try:
            if attempt < 2:
                r = _SESSION.post("https://gea.esac.esa.int/tap-server/tap/sync",
                                  data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=90)
                r.raise_for_status()
                t = np.genfromtxt(io.StringIO(r.text), delimiter=",", names=True, dtype=float)
                t = np.atleast_1d(t)
                return {"ra": t["ra"], "dec": t["dec"], "pmra": np.nan_to_num(t["pmra"]),
                        "pmdec": np.nan_to_num(t["pmdec"]), "g": t["phot_g_mean_mag"]}
            u = ("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=I/355/gaiadr3"
                 f"&-c={ra:.6f}{dec:+.6f}&-c.rm={radius_arcmin:.3f}&-out.max=999999"
                 "&-out=RA_ICRS,DE_ICRS,pmRA,pmDE,Gmag&Gmag=<20.5")
            r = _SESSION.get(u, timeout=90)
            r.raise_for_status()
            lines = [ln for ln in r.text.splitlines() if ln and not ln.startswith("#")]
            rows = [ln.split("\t") for ln in lines[3:]]
            arr = np.array([[float(x) if x.strip() else np.nan for x in row[:5]] for row in rows]).reshape(-1, 5)
            return {"ra": arr[:, 0], "dec": arr[:, 1], "pmra": np.nan_to_num(arr[:, 2]),
                    "pmdec": np.nan_to_num(arr[:, 3]), "g": arr[:, 4]}
        except Exception as e:  # noqa: BLE001
            last = e
            time.sleep(2)
    raise last


def gaia_stars(ra, dec, radius_arcmin, key):
    """Gaia DR3 cone, cached per key."""
    f = CACHE / f"{key}.json"
    if f.exists():
        d = json.loads(f.read_text())
        if d.get("radius", 0) >= radius_arcmin - 1e-6:
            return {k: np.array(v, float) for k, v in d["cols"].items()}
    cols = _gaia_fetch(ra, dec, radius_arcmin)
    f.write_text(json.dumps({"radius": radius_arcmin,
                             "cols": {k: [float(x) for x in v] for k, v in cols.items()}}))
    return cols


def trail_model(p, x, y):
    """Line segment (length L px, angle th rad from +x) convolved with Gaussian sigma s."""
    x0, y0, F, bg, s, L, th = p
    c, sn = math.cos(th), math.sin(th)
    u = (x - x0) * c + (y - y0) * sn
    v = -(x - x0) * sn + (y - y0) * c
    from scipy.special import erf
    L = max(L, 1e-3)
    r2 = math.sqrt(2) * s
    prof = (erf((u + L / 2) / r2) - erf((u - L / 2) / r2)) / (2 * L)
    return bg + F * prof * np.exp(-v * v / (2 * s * s)) / (math.sqrt(2 * math.pi) * s)


SEARCH_RADIUS_PIX = 0.0


def fit_trail(img, var, x0, y0, L0, th0, s0, half, stars=(), star_flux=None, fix_shape=False):
    """Trailed-Gaussian fit in a box around (x0, y0).  `stars` are (x, y) pixel
    positions of neighbouring field stars, fitted simultaneously as Gaussians
    of the same width with free fluxes, so they do not bias the trail."""
    from scipy.optimize import least_squares
    ny, nx = img.shape
    xa, xb = int(max(0, round(x0 - half))), int(min(nx, round(x0 + half) + 1))
    ya, yb = int(max(0, round(y0 - half))), int(min(ny, round(y0 + half) + 1))
    if xb - xa < 7 or yb - ya < 7:
        return None
    yy, xx = np.mgrid[ya:yb, xa:xb]
    d = img[ya:yb, xa:xb]
    w = 1 / np.sqrt(var[ya:yb, xa:xb])
    good = np.isfinite(d) & np.isfinite(w) & (w > 0)
    xx, yy, d, w = xx[good].astype(float), yy[good].astype(float), d[good], w[good]
    keep = [k for k, (sx, sy) in enumerate(stars) if xa - 4 <= sx <= xb + 3 and ya - 4 <= sy <= yb + 3]
    st = [stars[k] for k in keep]
    sfx = [star_flux[k] if star_flux is not None else np.nan for k in keep]
    ns = len(st)

    def model(p):
        mdl = trail_model(p[:7], xx, yy)
        s_ = p[4]
        for k, (sx, sy) in enumerate(st):
            mdl = mdl + p[7 + k] * np.exp(-((xx - sx) ** 2 + (yy - sy) ** 2) / (2 * s_ * s_)) / (2 * math.pi * s_ * s_)
        return mdl

    F0 = max(np.sum(np.clip(d, 0, None)) * 0.3, 10.0)
    sf0, slo, shi = [], [], []
    for (sx, sy), fx in zip(st, sfx):
        if np.isfinite(fx) and fx > 0:          # flux expected from Gaia G and the frame zero point
            sf0.append(fx); slo.append(0.35 * fx); shi.append(2.8 * fx)
        else:
            ix, iy = int(round(sx)), int(round(sy))
            pk = img[iy, ix] if (0 <= iy < ny and 0 <= ix < nx) else 0.0
            sf0.append(max(pk, 1.0) * 2 * math.pi * s0 * s0); slo.append(0.0); shi.append(np.inf)
    p0 = [x0, y0, F0, 0.0, s0, max(L0, 0.5), th0] + sf0
    lo = [x0 - half, y0 - half, 0, -np.inf, 0.6 * s0, max(0.0, 0.5 * L0 - 2), th0 - 0.35] + slo
    hi = [x0 + half, y0 + half, np.inf, np.inf, 2.0 * s0, 1.6 * L0 + 3, th0 + 0.35] + shi
    if fix_shape:                         # pin L and PA (tiny box keeps least_squares happy)
        lo[5], hi[5] = max(L0, 0.5) - 1e-4, max(L0, 0.5) + 1e-4
        lo[6], hi[6] = th0 - 1e-5, th0 + 1e-5
        p0[5], p0[6] = max(L0, 0.5), th0
    p0 = np.clip(p0, np.array(lo, float) + 1e-7, np.array(hi, float) - 1e-7)
    try:
        r = least_squares(lambda p: (model(p) - d) * w, p0, bounds=(lo, hi), x_scale="jac", max_nfev=600)
    except Exception:  # noqa: BLE001
        return None
    J = r.jac
    dof = max(len(d) - len(p0), 1)
    chi2 = float(np.sum(r.fun ** 2)) / dof
    try:
        cov = np.linalg.inv(J.T @ J) * max(chi2, 1.0)
        err = np.sqrt(np.diag(cov))
    except np.linalg.LinAlgError:
        err = np.full(len(p0), np.nan)
    return {"p": r.x[:7], "err": err[:7], "chi2": chi2, "n": len(d), "ok": r.success, "nstars": ns}


# ------------------------------------------------------------------ per frame
def measure(fits_path: Path, m: dict, png_dir: Path | None, k_sigma=5.0):
    import sep
    out = {"obsid": m["obsid"], "code": m["code"], "date_mid_catch": m["date_mid"],
           "pred_ra": m["ra"], "pred_dec": m["dec"], "sigma_arcsec": m["sigma_arcsec"],
           "sigma_pa": m["sigma_pa"], "trail_pred": m["trail_arcsec"], "track": m.get("track", ""),
           "reported": m.get("reported", ""), "flag": ""}
    with fits.open(fits_path) as hl:
        hdu = next(h for h in hl if h.data is not None)
        h = hdu.header
        img = hdu.data.astype(np.float64)
    ny, nx = img.shape
    if nx < 30 or ny < 30:
        out["flag"] = "tiny_cutout"
        return out
    w = load_wcs(h)
    mjd, exptime, tmeth = mid_time(h)
    out.update(mjd_mid=mjd, exptime=exptime, tmethod=tmeth, filter=h.get("FILTER", ""),
               mag5sig=h.get("MAG5SIG"), fwhm_pix=h.get("FWHM"))
    gain = float(h.get("GAIN", 1.9))
    satur = float(h.get("SATURATE", 60000))
    bad = ~np.isfinite(img) | (img >= 0.95 * satur)
    img_c = np.ascontiguousarray(np.where(bad, np.nanmedian(img), img))
    bkg = sep.Background(img_c, mask=bad, bw=32, bh=32, fw=3, fh=3)
    sub = img_c - bkg.back()
    rms = bkg.rms()
    var = rms ** 2 + np.clip(sub, 0, None) / gain
    var[bad] = np.inf

    # ---- stars and plate
    ra_c, dec_c = w.wcs_pix2world([[nx / 2, ny / 2]], 0)[0]
    rad = math.hypot(nx, ny) / 2 * 1.87 / 60 + 0.3
    try:
        g = gaia_stars(ra_c, dec_c, rad, f"{m['obsid']}_{ra_c:.4f}_{dec_c:.4f}")
    except Exception as e:  # noqa: BLE001
        out["flag"] = f"gaia_fail:{type(e).__name__}"
        return out
    ep = Time(mjd, format="mjd", scale="utc").jyear
    dt = ep - 2016.0
    g_ra = g["ra"] + g["pmra"] * dt / 3.6e6 / np.cos(np.radians(g["dec"]))
    g_dec = g["dec"] + g["pmdec"] * dt / 3.6e6
    gx, gy = w.wcs_world2pix(g_ra, g_dec, 0) if len(g_ra) else (np.array([]), np.array([]))

    objs = sep.extract(sub, 3.0, err=np.sqrt(np.where(np.isfinite(var), var, 1e12)), minarea=5,
                       deblend_cont=0.005, mask=bad)
    fwhm = float(h.get("FWHM", 2.2) or 2.2)
    s_psf = fwhm / 2.3548
    # windowed centroids for stars
    if len(objs):
        xw, yw, fl = sep.winpos(sub, objs["x"], objs["y"], np.full(len(objs), s_psf))
        good_w = fl == 0
        sx = np.where(good_w, xw, objs["x"])
        sy = np.where(good_w, yw, objs["y"])
    else:
        sx = sy = np.array([])

    # match Gaia (G 12-19) to detected round sources
    plate = {"n": 0, "rms": np.nan, "mode": "none"}
    corr = None
    if len(sx) and len(gx):
        sel = (g["g"] > 11.5) & (g["g"] < 19.5) & (gx > 3) & (gx < nx - 4) & (gy > 3) & (gy < ny - 4)
        ii = np.where(sel)[0]
        pairs = []
        for i in ii:
            d2 = (sx - gx[i]) ** 2 + (sy - gy[i]) ** 2
            j = int(np.argmin(d2))
            if d2[j] < 1.5 ** 2 and objs["flag"][j] < 4 and objs["peak"][j] < 0.8 * satur:
                # isolation: no other Gaia star within 4 px brighter than G+2
                nb = (np.hypot(gx - gx[i], gy - gy[i]) < 4) & (g["g"] < g["g"][i] + 2.5)
                if nb.sum() == 1:
                    pairs.append((i, j))
        if len(pairs) >= 3:
            gi = np.array([p[0] for p in pairs]); sj = np.array([p[1] for p in pairs])
            m_ra, m_dec = w.wcs_pix2world(sx[sj], sy[sj], 0)
            xi_m, eta_m = tangent(m_ra, m_dec, ra_c, dec_c)
            xi_g, eta_g = tangent(g_ra[gi], g_dec[gi], ra_c, dec_c)
            keep = np.ones(len(gi), bool)
            mode = "affine" if len(gi) >= 8 else "offset"
            for _ in range(4):
                if mode == "affine":
                    A = np.c_[np.ones(keep.sum()), xi_m[keep], eta_m[keep]]
                    cx, *_ = np.linalg.lstsq(A, xi_g[keep], rcond=None)
                    cy, *_ = np.linalg.lstsq(A, eta_g[keep], rcond=None)
                    fx = cx[0] + cx[1] * xi_m + cx[2] * eta_m
                    fy = cy[0] + cy[1] * xi_m + cy[2] * eta_m
                else:
                    ox = np.median(xi_g[keep] - xi_m[keep]); oy = np.median(eta_g[keep] - eta_m[keep])
                    cx = np.array([ox, 1, 0]); cy = np.array([oy, 0, 1])
                    fx, fy = xi_m + ox, eta_m + oy
                res = np.hypot(fx - xi_g, fy - eta_g)
                s_rob = 1.4826 * np.median(res[keep]) + 0.05
                newkeep = res < max(3 * s_rob, 0.4)
                if (newkeep == keep).all():
                    break
                keep = newkeep
                if keep.sum() < 3:
                    break
            if keep.sum() >= 3:
                rr = res[keep]
                plate = {"n": int(keep.sum()), "rms": float(np.sqrt(np.mean(rr ** 2))), "mode": mode,
                         "dxi0": float(cx[0]), "deta0": float(cy[0])}
                corr = (cx, cy)
                # photometric zero-point check vs Gaia G
                fl_ap, _, _ = sep.sum_circle(sub, sx[sj[keep]], sy[sj[keep]], 3 * fwhm, gain=gain)
                okf = fl_ap > 0
                if okf.sum() >= 3:
                    zp_g = np.median(g["g"][gi[keep]][okf] + 2.5 * np.log10(fl_ap[okf] / exptime))
                    plate["zp_gaiaG"] = float(zp_g)
    out.update(plate_n=plate["n"], plate_rms=plate["rms"], plate_mode=plate["mode"],
               plate_off=math.hypot(plate.get("dxi0", np.nan), plate.get("deta0", np.nan))
               if plate["n"] else np.nan, zp_hdr=h.get("MAGZPT"), zp_gaiaG=plate.get("zp_gaiaG", np.nan))

    def pix2sky(x, y):
        r, d = w.wcs_pix2world([[x, y]], 0)[0]
        if corr is None:
            return float(r), float(d)
        xi, eta = tangent(np.array([r]), np.array([d]), ra_c, dec_c)
        cx, cy = corr
        xi2 = cx[0] + cx[1] * xi + cx[2] * eta
        eta2 = cy[0] + cy[1] * xi + cy[2] * eta
        r2, d2 = untangent(xi2, eta2, ra_c, dec_c)
        return float(r2[0]), float(d2[0])

    # ---- predicted trail in pixels
    (xp, yp), = w.wcs_world2pix([[m["ra"], m["dec"]]], 0)
    (xs, ys), = w.wcs_world2pix([[m["ra_start"], m["dec_start"]]], 0)
    (xe, ye), = w.wcs_world2pix([[m["ra_stop"], m["dec_stop"]]], 0)
    # catch's ra_start/stop span its exposure window; rescale to the actual exposure
    L0 = math.hypot(xe - xs, ye - ys)
    th0 = math.atan2(ye - ys, xe - xs) if L0 > 0.3 else 0.0
    # correct the predicted mid point for the catch-vs-header mid-time difference
    t_catch = Time(m["date_mid"].replace(" ", "T"), format="isot", scale="utc").mjd
    dt_s = (mjd - t_catch) * 86400
    span = (m["mjd_stop"] - m["mjd_start"]) * 86400
    if span > 0:
        xp += (xe - xs) / span * dt_s
        yp += (ye - ys) / span * dt_s
    out.update(pred_x=xp, pred_y=yp, dt_catch_s=dt_s)
    if not (0 <= xp < nx and 0 <= yp < ny):
        out["flag"] = "pred_off_cutout"

    # LOV search region (pixels): major axis along sigma_pa
    sig_pix = float(m["sigma_arcsec"]) / 1.86
    pa = math.radians(float(m["sigma_pa"]))
    # PA east of north -> pixel direction: use WCS local derivative
    (xn, yn), = w.wcs_world2pix([[m["ra"], m["dec"] + 10 / 3600]], 0)
    (xe1, ye1), = w.wcs_world2pix([[m["ra"] + 10 / 3600 / math.cos(math.radians(m["dec"])), m["dec"]]], 0)
    nvec = np.array([xn - xp, yn - yp]); evec = np.array([xe1 - xp, ye1 - yp])
    nvec /= np.linalg.norm(nvec); evec /= np.linalg.norm(evec)
    lov = math.cos(pa) * nvec + math.sin(pa) * evec
    perp = np.array([-lov[1], lov[0]])
    a_srch = k_sigma * sig_pix + 6
    b_srch = max(0.15 * k_sigma * sig_pix, 0) + 6
    if SEARCH_RADIUS_PIX:                 # --radius: plain circle (e.g. whole cutout)
        a_srch = b_srch = SEARCH_RADIUS_PIX

    # candidates: peaks of the trail-matched filter (kernel = predicted trail)
    from scipy.signal import fftconvolve
    from scipy.ndimage import maximum_filter
    nk = int(L0 + 8 * s_psf) | 1
    ky, kx = np.mgrid[:nk, :nk]
    K = trail_model([nk // 2, nk // 2, 1.0, 0.0, s_psf, max(L0, 0.01), th0], kx.astype(float), ky.astype(float))
    K /= K.sum()
    sub0 = np.where(bad, 0.0, sub)
    mf = fftconvolve(sub0, K[::-1, ::-1], mode="same") / (rms * math.sqrt((K ** 2).sum()))
    pk = (maximum_filter(mf, size=5) == mf) & (mf >= 4.0)
    pyy, pxx = np.nonzero(pk)
    du, dv = (pxx - xp) * lov[0] + (pyy - yp) * lov[1], (pxx - xp) * perp[0] + (pyy - yp) * perp[1]
    rho2 = (du / a_srch) ** 2 + (dv / b_srch) ** 2
    inside = rho2 <= 1
    order = np.argsort(-mf[pyy[inside], pxx[inside]])[:15]
    cand_xy = [(float(pxx[inside][i]), float(pyy[inside][i]), float(mf[pyy[inside][i], pxx[inside][i]]))
               for i in order]
    out["n_cand"] = len(cand_xy)
    gsel = (g["g"] < 20.0) if len(gx) else np.array([], bool)
    gxs, gys, ggs = (gx[gsel], gy[gsel], g["g"][gsel]) if len(gx) else (np.array([]),) * 3

    best = second = None
    allc = out["_cands"] = []
    half = 0.5 * L0 + 4 * s_psf + 3
    for cx_, cy_, mfs in cand_xy:
        dst = np.hypot(gxs - cx_, gys - cy_) if len(gxs) else np.array([])
        sh = bool(len(dst) and (dst < 2.0).any())
        # all Gaia stars in the box are modelled; their flux is bounded by Gaia G when the
        # frame zero point is known, so a star under the trail cannot absorb the target
        kk = [k for k in range(len(gxs)) if dst[k] < half * 1.5 + 4]
        nbr = [(gxs[k], gys[k]) for k in kk]
        zpg = plate.get("zp_gaiaG")
        sflux = ([exptime * 10 ** (-0.4 * (ggs[k] - zpg)) for k in kk] if zpg and np.isfinite(zpg) else None)
        if sh and sflux is None:
            nbr = [(gxs[k], gys[k]) for k in kk if dst[k] >= 2.0]
        blend = sh and sflux is not None     # star under the trail, modelled with Gaia-bounded flux
        sh = sh and not blend
        f = fit_trail(sub, var, cx_, cy_, L0, th0, s_psf, half, nbr, sflux)
        if f is None or not np.isfinite(f["p"][0]):
            continue
        x0, y0, F, bg, s, L, th = f["p"]
        snr = F / max(f["err"][2], 1e-9)
        dL = L - L0
        dth = math.degrees(((th - th0 + math.pi / 2) % math.pi) - math.pi / 2)
        d = np.array([x0 - xp, y0 - yp])
        u, v = d @ lov, d @ perp
        # point-like or far too long; or a confidently wrong PA (another mover).  A faint
        # (S/N < 15) real trail can wander to the +/-20 deg PA bound, so PA alone does not reject it.
        shape_bad = (L < 0.55 * L0 - 1) or (L > 1.5 * L0 + 3) or (snr > 15 and L0 > 5 and abs(dth) > 12)
        r2 = (u / a_srch) ** 2 + (v / b_srch) ** 2
        # clean (shape-consistent, off-star) candidates always outrank flagged ones
        score = snr * (1 - 0.5 * min(r2, 1)) - (1000 if shape_bad else 0) - (500 if sh else 0)
        cand = dict(x=x0, y=y0, F=F, s=s, L=L, th=th, snr=snr, mf=mfs, dL=dL, dth=dth, u=u, v=v,
                    chi2=f["chi2"], ex=f["err"][0], ey=f["err"][1], star=sh, shape_bad=shape_bad,
                    nstars=f["nstars"], score=score, blend=blend, nbr=nbr, sflux=sflux)
        if not shape_bad and not sh and snr >= 4.0:
            fc = fit_trail(sub, var, x0, y0, L0, th0, s_psf, half, nbr, sflux, fix_shape=True)
            if fc is not None and np.all(np.isfinite(fc["p"][:3])) and fc["p"][2] > 0:
                rc, dc = pix2sky(fc["p"][0], fc["p"][1])
                pxs_ = abs(np.linalg.det(w.pixel_scale_matrix)) ** 0.5 * 3600
                allc.append(dict(obsid=m["obsid"], code=m["code"], mjd_mid=mjd, ra=rc, dec=dc,
                                 snr=fc["p"][2] / max(fc["err"][2], 1e-9),
                                 mag=float(h["MAGZPT"]) - 2.5 * math.log10(fc["p"][2] / exptime),
                                 cen_err=math.hypot(fc["err"][0], fc["err"][1]) * pxs_,
                                 off_ra=(rc - m["ra"]) * math.cos(math.radians(m["dec"])) * 3600,
                                 off_dec=(dc - m["dec"]) * 3600, sigma_arcsec=m["sigma_arcsec"],
                                 blend=blend, L_ratio=L / max(L0, 1e-3), dth=dth, filter=h.get("FILTER", "o"),
                                 plate_n=plate["n"]))
        if best is None or score > best["score"]:
            second, best = best, cand
        elif second is None or score > second["score"]:
            second = cand
    if best is None:
        out["flag"] = out["flag"] or "no_detection"
        if png_dir:
            stamp(png_dir / f"{m['obsid']}.png", sub, rms, xp, yp, xs, ys, xe, ye, lov, a_srch, b_srch, None, m, out)
        return out
    # final astrometry: refit the chosen candidate with trail length and PA fixed at the
    # prediction (the rate is far better known than the trail ends; 1.09" vs 1.15" rms
    # about the fo orbit on 16 ATLAS-reported CE6 frames)
    ff = fit_trail(sub, var, best["x"], best["y"], L0, th0, s_psf, half, best["nbr"], best["sflux"],
                   fix_shape=True)
    if ff is not None and np.all(np.isfinite(ff["p"][:3])) and ff["p"][2] > 0:
        best.update(x=ff["p"][0], y=ff["p"][1], F=ff["p"][2], ex=ff["err"][0], ey=ff["err"][1],
                    snr=ff["p"][2] / max(ff["err"][2], 1e-9), chi2=ff["chi2"])
        d = np.array([best["x"] - xp, best["y"] - yp])
        best["u"], best["v"] = d @ lov, d @ perp
    ra_m, dec_m = pix2sky(best["x"], best["y"])
    pxs = abs(np.linalg.det(w.pixel_scale_matrix)) ** 0.5 * 3600
    flux_ps = best["F"] / exptime
    mag = float(h["MAGZPT"]) - 2.5 * math.log10(flux_ps) if flux_ps > 0 else np.nan
    dra = (ra_m - m["ra"]) * math.cos(math.radians(m["dec"])) * 3600
    ddec = (dec_m - m["dec"]) * 3600
    cen_err = math.hypot(best["ex"], best["ey"]) * pxs
    out.update(ra=ra_m, dec=dec_m, x=best["x"], y=best["y"], snr=best["snr"], mag=mag,
               L_fit=best["L"] * pxs, L_pred=L0 * pxs, dth=best["dth"], fwhm_fit=best["s"] * 2.3548 * pxs,
               chi2=best["chi2"], cen_err=cen_err,
               sig_pos=math.hypot(cen_err, plate["rms"] if plate["n"] else 1.0),
               off_along=best["u"] * pxs, off_cross=best["v"] * pxs,
               off_ra=dra, off_dec=ddec, on_star=best["star"], shape_bad=best["shape_bad"],
               mf_snr=best["mf"], n_nbr_stars=best["nstars"],
               second_snr=(second["snr"] if second else np.nan))
    flags = []
    if best["snr"] < 5:
        flags.append("low_snr")
    if best["shape_bad"]:
        flags.append("shape")
    if best["star"]:
        flags.append("on_star")
    if best["blend"]:
        flags.append("blend")
    if plate["n"] < 5:
        flags.append("weak_plate")
    if second and second["snr"] > 0.6 * best["snr"] and not second["shape_bad"] \
            and not second["star"]:
        flags.append("ambiguous")
    out["flag"] = ",".join([out["flag"]] + flags if out["flag"] else flags)
    if png_dir:
        stamp(png_dir / f"{m['obsid']}.png", sub, rms, xp, yp, xs, ys, xe, ye, lov, a_srch, b_srch, best, m, out)
    return out


def stamp(path, sub, rms, xp, yp, xs, ys, xe, ye, lov, a, b, best, m, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Ellipse
    path.parent.mkdir(parents=True, exist_ok=True)
    ny, nx = sub.shape
    cx, cy = (best["x"], best["y"]) if best else (xp, yp)
    half = 40
    xa, xb = int(max(0, cx - half)), int(min(nx, cx + half))
    ya, yb = int(max(0, cy - half)), int(min(ny, cy + half))
    fig, ax = plt.subplots(1, 2, figsize=(8, 4), dpi=90)
    med = np.nanmedian(rms)
    for k, (axx, (lo, hi)) in enumerate(zip(ax, [(None, None), (None, None)])):
        if k == 0:
            axx.imshow(sub, origin="lower", cmap="gray", vmin=-2 * med, vmax=8 * med)
            axx.add_patch(Ellipse((xp, yp), 2 * a, 2 * b, angle=math.degrees(math.atan2(lov[1], lov[0])),
                                  fill=False, ec="c", lw=0.8))
        else:
            axx.imshow(sub[ya:yb, xa:xb], origin="lower", cmap="gray", vmin=-2 * med, vmax=10 * med,
                       extent=(xa - 0.5, xb - 0.5, ya - 0.5, yb - 0.5))
        dxs, dys = xs - xp, ys - yp
        axx.plot([xp + (xs - xp), xp + (xe - xp)], [yp + dys, yp + (ye - yp)], "y-", lw=0.8, alpha=0.7)
        axx.plot(xp, yp, "y+", ms=8)
        if best:
            axx.plot(best["x"], best["y"], "rx", ms=6)
    ax[1].set_xlim(xa - 0.5, xb - 0.5); ax[1].set_ylim(ya - 0.5, yb - 0.5)
    t = f"{m['code']} {m['obsid']} {m['date_mid'][:19]}  σ={m['sigma_arcsec']:.0f}\""
    if best:
        t += f"\nS/N {out['snr']:.1f}  o={out['mag']:.2f}  off {out['off_along']:+.1f}/{out['off_cross']:+.1f}\"  {out['flag']}"
    else:
        t += f"\n{out['flag']}"
    fig.suptitle(t, fontsize=8)
    for axx in ax:
        axx.set_xticks([]); axx.set_yticks([])
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


# ------------------------------------------------------------------ MPC
def mpc_line(desig, mjd, ra, dec, mag, band, code, note2="C", cat="V"):
    t = Time(mjd, format="mjd", scale="utc")
    y, mo, d = t.datetime.year, t.datetime.month, t.datetime.day
    frac = (mjd - math.floor(mjd))
    dd = d + frac  # mjd fraction == UT day fraction
    date = f"{y:4d} {mo:02d} {dd:09.6f}"
    rh = ra / 15
    h_ = int(rh); mm = int((rh - h_) * 60); ss = ((rh - h_) * 60 - mm) * 60
    if round(ss, 3) >= 60:
        ss = 0; mm += 1
    if mm >= 60:
        mm = 0; h_ = (h_ + 1) % 24
    sgn = "-" if dec < 0 else "+"
    ad = abs(dec); dg = int(ad); dm = int((ad - dg) * 60); ds = ((ad - dg) * 60 - dm) * 60
    if round(ds, 2) >= 60:
        ds = 0; dm += 1
    if dm >= 60:
        dm = 0; dg += 1
    ra_s = f"{h_:02d} {mm:02d} {ss:06.3f}"
    de_s = f"{sgn}{dg:02d} {dm:02d} {ds:05.2f}"
    mag_s = f"{mag:5.2f}" if np.isfinite(mag) else "     "
    line = f"     {desig:<7s}  {note2}{date}{ra_s}{de_s}         {mag_s}{band}{cat}     {code}"
    assert len(line) == 80, (len(line), line)
    return line


# ------------------------------------------------------------------ main
def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--out", required=True)
    ap.add_argument("--label", required=True)
    ap.add_argument("--desig", default="CE6ATLS")
    ap.add_argument("--k-sigma", type=float, default=5.0)
    ap.add_argument("--min-snr", type=float, default=6.0)
    ap.add_argument("--no-png", action="store_true")
    ap.add_argument("--radius", type=float, default=0.0,
                    help="search circle radius in arcsec instead of the k-sigma ellipse")
    ap.add_argument("--only", nargs="*", help="only these obsids")
    a = ap.parse_args(argv)
    global SEARCH_RADIUS_PIX
    SEARCH_RADIUS_PIX = a.radius / 1.86
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    rows, cands = [], []
    seen = set()
    for run in a.runs:
        run = Path(run)
        ms = json.loads((run / "matches.json").read_text())
        for m in ms:
            cp = m.get("cutout_path")
            if not cp or not (run / cp).exists() or m["obsid"] in seen or (a.only and m["obsid"] not in a.only):
                continue
            seen.add(m["obsid"])
            try:
                r = measure(run / cp, m, None if a.no_png else out / "png" / a.label, a.k_sigma)
            except Exception as e:  # noqa: BLE001
                r = {"obsid": m["obsid"], "code": m["code"], "date_mid_catch": m["date_mid"],
                     "flag": f"error:{type(e).__name__}:{e}"[:120]}
            r["run"] = run.name
            for c in r.pop("_cands", []):
                c["run"] = run.name
                cands.append(c)
            rows.append(r)
            print(f"{r['code']} {r['obsid']} {r.get('date_mid_catch','')[:16]} "
                  f"snr={r.get('snr', float('nan')):5.1f} mag={r.get('mag', float('nan')):5.2f} "
                  f"off={r.get('off_along', float('nan')):+7.1f}/{r.get('off_cross', float('nan')):+6.1f}\" "
                  f"plate={r.get('plate_n', 0)}/{r.get('plate_rms', float('nan')):.2f}\" {r.get('flag','')}",
                  flush=True)
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(out / f"{a.label}_meas.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, keys)
        wr.writeheader()
        for r in sorted(rows, key=lambda r: r.get("mjd_mid", 0)):
            wr.writerow(r)
    if cands:
        ck = list(cands[0].keys())
        with open(out / f"{a.label}_cands.csv", "w", newline="") as f:
            wr = csv.DictWriter(f, ck)
            wr.writeheader()
            wr.writerows(sorted(cands, key=lambda c: c["mjd_mid"]))
    good = [r for r in rows if "ra" in r and r.get("snr", 0) >= a.min_snr
            and not any(x in r["flag"] for x in ("shape", "on_star", "ambiguous", "error"))]
    with open(out / f"{a.label}_good.obs", "w") as f:
        for r in sorted(good, key=lambda r: r["mjd_mid"]):
            f.write(mpc_line(a.desig, r["mjd_mid"], r["ra"], r["dec"], r["mag"], r.get("filter", "o") or "o",
                             r["code"]) + "\n")
    print(f"{len(rows)} frames measured, {len(good)} pass -> {out}/{a.label}_good.obs")


if __name__ == "__main__":
    main()
