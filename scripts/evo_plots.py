#!/usr/bin/env python
"""Orbit-evolution figures of the CE6 orbiter built from the tracklets and the reconstruction.

    python scripts/evo_plots.py          # 10-13 (10 needs plots/data/insertion.npz from dyn_insertion.py)
    python scripts/evo_plots.py 12       # one figure

10_insertion_flyby.png     2025 Nov - 2026 Jan: the Dec 12 lunar flyby that put the orbiter on the vertical orbit
11_tracklets_geometry.png  where and when the orbiter was seen: obs on the figure-8, on the sky, by station
12_plane_precession.png    orbit pole: precession about the Moon's orbit pole, equatorial inclination 2025-2030
13_pass_occultation.png    every pass behind the Moon is an occultation: sky tracks across the disc, minutes hidden

Writes plots/data/evo.json (precession model check and forecast) for the page.
"""
import json, sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle

sys.path.insert(0, str(Path(__file__).resolve().parent))
import vis_common as V  # noqa: E402
from dyn_eph import Eph  # noqa: E402

S = V.style()
OBJ = "Chang'e 6 orbiter (2024-083A)"
D = np.load(V.DATA / "year_traj_dv0.1.npz")
JD, Y, YM, ROT, KIND = D["jd"], D["y"], D["ym"], D["rot"], D["kind"]
SUMM = json.load(open(V.DATA / "year_summary_dv0.1.json"))
EVO = V.DATA / "evo.json"
MOONC, CE6C = "#cfd6dd", S.ACCENT
R_MOON = 1737.4
num = lambda t: mdates.date2num(V.tt(np.atleast_1d(t)).utc.datetime)  # noqa: E731
WCOL = {"jan": "#4fc3f7", "feb": "#81c784", "mar": "#aed581", "apr": "#fff176", "may": "#ffb74d",
        "jul": "#ff8a65", "aug": "#f06292", "oct": "#ba68c8", "nov": "#9575cd", "pre": "#e0e0e0", "post": "#90a4ae"}
WLAB = {"pre": "2025 Nov 28 – Dec 10", "post": "2025 Dec 13 – 15", "jan": "Dec 29 – Jan 6", "feb": "Jan 30 – Feb 6",
        "mar": "Feb 26 – Mar 6", "apr": "Apr 23", "may": "May 2 – 4", "jul": "Jul 5 – 6", "aug": "Aug 1", "oct": "Oct 1",
        "nov": "Nov 22 – 30"}


def save(fig, name):
    V.save_fig(fig, str(V.PLOTS / name))
    print("wrote", name)


def unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def pole(y):
    return unit(np.cross(y[..., :3], y[..., 3:]))


def i_node(h):
    """Equatorial inclination and node (deg) of orbit poles h (N,3)."""
    h = np.atleast_2d(h)
    return np.degrees(np.arccos(np.clip(h[:, 2], -1, 1))), np.degrees(np.arctan2(h[:, 0], -h[:, 1])) % 360


def h_from(i, node):
    i, node = np.radians(i), np.radians(node)
    return np.array([np.sin(i) * np.sin(node), -np.sin(i) * np.cos(node), np.cos(i)])


def all_obs():
    """2026 obs (fo inclusion flags, as used by dv_solve) + the 2025 Nov 28 - Dec 15 obs."""
    import dv_solve
    obs = dv_solve.load_obs()
    from vis_build import read_obs
    t_fb = V.jd_tt("2025-12-12T19:15:00")
    for jd, ra, dec, code in read_obs("obs/apparition_1.txt"):
        tt = V.Time(jd, format="jd", scale="utc").tt.jd
        obs.append(dict(jd=jd, tt=tt, ra=ra, dec=dec, code=code.strip(), key="pre" if tt < t_fb else "post"))
    obs.sort(key=lambda o: o["jd"])
    return obs


def window_poles():
    """(label, key, epoch JD TT, i, node, sigma_i, sigma_node) of every window / tracklet fit."""
    out = []
    for w in V.WINDOWS + V.TRACKLETS:
        p = w["fit"] + ("/fo_out" if w in V.TRACKLETS else "") + "/elements.json"
        o = next(iter(json.load(open(V.ROOT / p))["objects"].values()))
        el = o["elements"]
        si = el.get("i sigma", 0.0); sn = el.get("asc_node sigma", 0.0)
        out.append((w["label"], w["key"], float(el["epoch"]), float(el["i"]), float(el["asc_node"]), float(si), float(sn)))
    ins = V.DATA / "insertion.json"
    if ins.exists():
        R = json.load(open(ins))
        e = R["pre"]["el_dec4"]
        out.append(("2025 Nov 28 – Dec 10", "pre", V.jd_tt("2025-12-04T00:00:00"), e["i"], e["node"], 0.0, 0.0))
    return sorted(out, key=lambda r: r[2])


# ------------------------------------------------------------------ precession model
def lunar_pole(E, t, win=27.32):
    """Moon's orbit pole at JD t, averaged over one month (removes the monthly wobble)."""
    t = np.atleast_1d(t)
    out = []
    for tt in t:
        s = tt + np.linspace(-win / 2, win / 2, 55)
        ym = E.moon_state(s)
        out.append(pole(ym).mean(0))
    return unit(np.array(out))


def passes_rot(jd, rot):
    """Plane crossings (rotating z = 0) behind the Moon: times and direction (+1 northward)."""
    z = rot[:, 2]
    k = np.where((z[:-1] * z[1:] < 0) & (rot[:-1, 0] > 0.9))[0]
    t = jd[k] + z[k] / (z[k] - z[k + 1]) * (jd[k + 1] - jd[k])
    return t, np.sign(z[k + 1] - z[k])


def model_poles(E, t_cross, sgn, inc):
    """Pole of an orbit inclined `inc` to the Moon's orbit plane whose node line is the Moon's
    direction at each crossing (the defining property of the family)."""
    m = unit(E.moon(t_cross).T if E.moon(t_cross).shape[0] == 3 else E.moon(t_cross))
    n = lunar_pole(E, t_cross)
    N = sgn[:, None] * m                        # ascending node: the Moon direction at a northward crossing
    N = unit(N - (N * n).sum(1)[:, None] * n)
    c, s = np.cos(np.radians(inc)), np.sin(np.radians(inc))
    return unit(c * n - s * np.cross(n, N)), n


def precession():
    E = Eph(JD[0] - 60, V.jd_tt("2031-03-01T00:00:00"))
    tc, sg = passes_rot(JD, ROT)
    # reconstruction's pole at the apexes (half-way between crossings), and its angle to the lunar pole
    ta = 0.5 * (tc[1:] + tc[:-1])
    ya = np.array([np.interp(ta, JD, Y[:, j]) for j in range(6)]).T
    ha = pole(ya)
    na = lunar_pole(E, ta)
    inc_moon = np.degrees(np.arccos((ha * na).sum(1)))
    I = float(inc_moon.mean())
    # model at the 2026 crossings, compared at the apexes (pole of the half-revolution = mean of its two crossings)
    hm, _ = model_poles(E, tc, sg, I)
    # a northward and the next southward crossing share the node line; the pole of the half-revolution
    # between them is the same in the model -> average the two
    hm_a = unit(0.5 * (hm[1:] + hm[:-1]))
    dang = np.degrees(np.arccos(np.clip((hm_a * ha).sum(1), -1, 1)))
    ie_rec, ne_rec = i_node(ha); ie_mod, ne_mod = i_node(hm_a)
    # forecast: crossings every T/2 from the last reconstructed crossing, to 2031
    half = float(np.mean(np.diff(tc)))
    tf = tc[-1] + half * np.arange(1, int((V.jd_tt("2031-01-01T00:00:00") - tc[-1]) / half))
    sf = sg[-1] * (-1.0) ** np.arange(1, tf.size + 1)
    hf, nf = model_poles(E, tf, sf, I)
    hf_a = unit(0.5 * (hf[1:] + hf[:-1])); tf_a = 0.5 * (tf[1:] + tf[:-1])
    ie_f, ne_f = i_node(hf_a)
    # lunar orbit inclination to the equator over the same span
    tl = np.arange(V.jd_tt("2025-11-01T00:00:00"), V.jd_tt("2031-01-01T00:00:00"), 15.0)
    il, nl = i_node(lunar_pole(E, tl))
    res = dict(I_moon_mean=I, I_moon_min=float(inc_moon.min()), I_moon_max=float(inc_moon.max()),
               half_period_d=half, model_vs_rec_deg_rms=float(np.sqrt((dang ** 2).mean())), model_vs_rec_deg_max=float(dang.max()),
               i_eq_rec_first=float(ie_rec[0]), i_eq_rec_last=float(ie_rec[-1]),
               forecast=[dict(utc=V.utc_str(t, "%Y-%m-%d"), i_eq=float(i)) for t, i in zip(tf_a[::4], ie_f[::4])],
               i_eq_min=dict(utc=V.utc_str(tf_a[np.argmin(ie_f)], "%Y-%m-%d"), i=float(ie_f.min())),
               i_eq_max_after_min=dict(utc=V.utc_str(tf_a[np.argmin(ie_f) + np.argmax(ie_f[np.argmin(ie_f):])], "%Y-%m-%d"),
                                       i=float(ie_f[np.argmin(ie_f):].max())),
               lunar_incl_eq=[dict(utc=V.utc_str(t, "%Y-%m-%d"), i=float(i)) for t, i in zip(tl[::24], il[::24])])
    arr = dict(ta=ta, ie_rec=ie_rec, ne_rec=ne_rec, ie_mod=ie_mod, ne_mod=ne_mod, inc_moon=inc_moon, tf=tf_a, ie_f=ie_f,
               ne_f=ne_f, tl=tl, il=il, nl=nl, ha=ha, hf=hf_a)
    return res, arr


# ------------------------------------------------------------------ 12
def polar_xy(i, node):
    """Pole position on a polar map centred on the north celestial pole: radius = equatorial
    inclination of the orbit, angle = RA of the pole (node - 90 deg), RA increasing anticlockwise."""
    a = np.radians(np.asarray(node) - 90.0)
    return np.asarray(i) * np.cos(a), np.asarray(i) * np.sin(a)


def p12():
    res, A = precession()
    W = window_poles()
    E = Eph(V.jd_tt("2025-11-01T00:00:00"), V.jd_tt("2031-03-01T00:00:00"))
    fig = plt.figure(figsize=(16, 8.6))
    V.header(fig, f"{OBJ} · the orbit plane precesses about the Moon's orbit pole",
             "orbit pole on a map centred on the north celestial pole (distance from the centre = inclination to the equator) · "
             "forecast assumes the orbit is held on the same family member")
    ax = fig.add_axes([0.035, 0.07, 0.40, 0.80])
    b1 = fig.add_axes([0.505, 0.555, 0.475, 0.315]); b2 = fig.add_axes([0.505, 0.07, 0.475, 0.37])
    # rings
    for r in (30, 60, 90):
        ax.add_patch(Circle((0, 0), r, fill=False, ec=(1, 1, 1, 0.25 if r < 90 else 0.45), lw=0.8, ls="-" if r == 90 else ":"))
        S.label(ax, r * np.cos(np.radians(160)), r * np.sin(np.radians(160)) + 2, f"{r}°", size=8, color=S.FGDIM, ha="center")
    for ra in range(0, 360, 30):
        a = np.radians(ra)
        ax.plot([0, 95 * np.cos(a)], [0, 95 * np.sin(a)], color=(1, 1, 1, 0.08), lw=0.6)
        S.label(ax, 100 * np.cos(a), 100 * np.sin(a), f"{ra // 15}h", size=8, color=S.FGDIM, ha="center")
    ax.plot(0, 0, "+", color=S.FG, ms=10, mew=1.2)
    S.label(ax, 2, -6, "Earth's pole", size=8.5, color=S.FG, ha="left")
    # lunar orbit pole 2025 -> 2030
    lx, ly = polar_xy(A["il"], A["nl"])
    ax.plot(lx, ly, color=MOONC, lw=1.6)
    ax.plot(lx[0], ly[0], "o", color=MOONC, ms=4)
    S.label(ax, lx[0] + 3, ly[0] + 3, "Moon's orbit pole\n2025 → 2030", size=8.5, color=MOONC, ha="left")
    # forecast circle
    fx, fy = polar_xy(A["ie_f"], A["ne_f"])
    ax.plot(fx, fy, color=CE6C, lw=1.0, ls=(0, (4, 3)), alpha=0.85)
    # reconstruction
    cmap = plt.get_cmap("turbo"); nrm = plt.Normalize(JD[0], JD[-1])
    rx, ry = polar_xy(A["ie_rec"], A["ne_rec"])
    ax.plot(rx, ry, color=CE6C, lw=2.6, zorder=6)
    for lab, key, ep, i, node, si, sn in W:
        x, y = polar_xy(i, node)
        col = WCOL.get(key, "w")
        ax.plot(x, y, "o", color=col, ms=6.5, mec="k", mew=0.6, zorder=8)
        if key == "oct":
            ax.add_patch(Circle((x, y), si, fill=False, ec=col, lw=0.8, ls=":"))
    # pre-flyby pole and the jump
    pre = [r for r in W if r[1] == "pre"]
    if pre:
        x0, y0 = polar_xy(pre[0][3], pre[0][4])
        ax.annotate("", xy=(rx[0], ry[0]), xytext=(x0, y0), arrowprops=dict(arrowstyle="->", color=S.WARN, lw=1.4))
        S.label(ax, (x0 + rx[0]) / 2 + 3, (y0 + ry[0]) / 2, "2025 Dec 12\nlunar flyby", size=8.5, color=S.WARN, ha="left")
    S.label(ax, rx[0] + 3, ry[0] + 5, "2026 Jan", size=8.5, color=CE6C, ha="left")
    S.label(ax, rx[-1] + 4, ry[-1] + 4, "2026 Nov", size=8.5, color=CE6C, ha="left")
    k = np.argmin(A["ie_f"])
    S.label(ax, fx[k], fy[k] - 8, "forecast:\nminimum " + V.utc_str(A["tf"][k], "%b %Y"), size=8.5, color=CE6C, ha="center")
    ax.set_xlim(-108, 108); ax.set_ylim(-108, 108); ax.set_aspect("equal"); ax.axis("off")
    ax.legend(handles=[Line2D([], [], color=CE6C, lw=2.6, label="reconstruction, 2026"),
                       Line2D([], [], color=CE6C, lw=1.0, ls=(0, (4, 3)), label="forecast to 2030"),
                       Line2D([], [], marker="o", color="w", lw=0, ms=6, mec="k", label="orbit fits of the windows"),
                       Line2D([], [], color=MOONC, lw=1.6, label="Moon's orbit pole")],
              loc="lower left", fontsize=8.5, bbox_to_anchor=(0.0, -0.02))
    # (b1) inclination to the Moon's orbit plane: constant
    xa = num(A["ta"])
    b1.plot(xa, A["inc_moon"], "-o", color=CE6C, ms=3.5, lw=1.2, label="reconstruction, at each apex")
    for lab, key, ep, i, node, si, sn in W:
        if key in ("pre",):
            continue
        n = lunar_pole(E, np.array([ep]))[0]
        a = np.degrees(np.arccos(np.clip(h_from(i, node) @ n, -1, 1)))
        b1.errorbar(num(ep), a, yerr=si if key == "oct" else None, fmt="o", color=WCOL.get(key, "w"), ms=6, mec="k", mew=0.6,
                    capsize=2, zorder=5)
    b1.axhline(res["I_moon_mean"], color=CE6C, lw=0.8, ls=(0, (4, 3)))
    b1.set_ylim(50, 62); b1.set_ylabel("inclination to the\nMoon's orbit plane  [°]")
    b1.set_xlim(num(JD[0])[0] - 5, num(JD[-1])[0] + 5)
    b1.xaxis.set_major_locator(mdates.MonthLocator()); b1.xaxis.set_major_formatter(mdates.DateFormatter("%b"))
    b1.set_title(f"against the Moon's orbit plane nothing changes: {res['I_moon_mean']:.1f}° all year "
                 f"({res['I_moon_min']:.1f}–{res['I_moon_max']:.1f}°)", color=S.FGDIM, fontsize=10)
    b1.text(num(V.jd_tt("2026-10-05T00:00:00"))[0], 59.6, "Oct 1: ±11° (one 23-min tracklet)", color=WCOL["oct"], fontsize=8, ha="center")
    # (b2) equatorial inclination 2025 -> 2030
    b2.plot(xa, A["ie_rec"], "-", color=CE6C, lw=2.4, label="reconstruction (at apexes)")
    b2.plot(num(A["tf"]), A["ie_f"], "-", color=CE6C, lw=1.0, ls=(0, (4, 3)), label="forecast if the orbit is held")
    for lab, key, ep, i, node, si, sn in W:
        b2.errorbar(num(ep), i, yerr=si if key == "oct" else None, fmt="o", color=WCOL.get(key, "w"), ms=6, mec="k", mew=0.6,
                    capsize=2, zorder=5)
    b2.plot(num(A["tl"]), A["il"], color=MOONC, lw=1.2, label="Moon's orbit, to the equator")
    b2.plot(num(A["tl"]), res["I_moon_mean"] + A["il"], color=MOONC, lw=0.7, ls=":")
    b2.plot(num(A["tl"]), res["I_moon_mean"] - A["il"], color=MOONC, lw=0.7, ls=":")
    Im = res["I_moon_mean"]
    b2.text(num(V.jd_tt("2030-06-01T00:00:00"))[0], Im + A["il"][-12] + 1.5, f"{Im:.1f}° + Moon's tilt", color=MOONC, fontsize=8, ha="center")
    b2.text(num(V.jd_tt("2030-06-01T00:00:00"))[0], Im - A["il"][-12] - 4.5, f"{Im:.1f}° − Moon's tilt", color=MOONC, fontsize=8, ha="center")
    if pre:
        tfb = num(V.jd_tt("2025-12-12T19:27:00"))[0]
        b2.plot([tfb, tfb], [pre[0][3], A["ie_rec"][0]], color=S.WARN, lw=1.4)
        b2.annotate("lunar flyby", xy=(num(V.jd_tt("2025-12-12T19:00:00"))[0], 56), xytext=(num(V.jd_tt("2026-03-01T00:00:00"))[0], 45),
                    color=S.WARN, fontsize=8.5, arrowprops=dict(arrowstyle="->", color=S.WARN, lw=1.0))
    b2.set_ylim(0, 100); b2.set_ylabel("inclination to the equator  [°]")
    b2.xaxis.set_major_locator(mdates.YearLocator()); b2.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    b2.xaxis.set_minor_locator(mdates.MonthLocator((4, 7, 10)))
    b2.set_xlim(num(V.jd_tt("2025-11-01T00:00:00"))[0], num(V.jd_tt("2031-01-01T00:00:00"))[0])
    b2.legend(loc="lower right", fontsize=8, ncol=1)
    b2.set_title(f"against the equator it swings between {Im:.1f}° ± the Moon's own tilt (which shrinks to 23° by 2030)",
                 color=S.FGDIM, fontsize=10)
    V.credit(fig)
    save(fig, "12_plane_precession.png")
    return res


# ------------------------------------------------------------------ 11
def p11():
    obs = all_obs()
    ins = np.load(V.DATA / "insertion.npz") if (V.DATA / "insertion.npz").exists() else None
    fig = plt.figure(figsize=(16, 11.2))
    V.header(fig, f"{OBJ} · the tracklets behind the reconstruction: where and when it was seen",
             f"{len(obs)} positions from NEOCP, ATLAS (re-measured from CATCH archive frames) and ZTF · "
             "colour = observing window · the 2026 trajectory is the reconstruction with 20 burns")
    a1 = fig.add_axes([0.035, 0.475, 0.17, 0.415]); a2 = fig.add_axes([0.255, 0.475, 0.725, 0.415])
    a3 = fig.add_axes([0.06, 0.055, 0.92, 0.355])
    # (a) rotating y-z with obs
    a1.plot(ROT[:, 1], ROT[:, 2], color=(1, 1, 1, 0.22), lw=0.5)
    if ins is not None:
        a1.plot(ins["rot_joint"][:, 1], ins["rot_joint"][:, 2], color=(1, 1, 1, 0.22), lw=0.5)
    a1.add_patch(Circle((0, 0), 0.012, color=MOONC, zorder=7))
    for o in obs:
        if o["key"] in ("pre", "post") and ins is not None:
            r = np.array([np.interp(o["tt"], ins["jd"], ins["rot_joint"][:, j]) for j in range(3)])
        elif o["tt"] >= JD[0]:
            r = np.array([np.interp(o["tt"], JD, ROT[:, j]) for j in range(3)])
        else:
            continue
        if abs(r[1]) < 0.6:
            a1.plot(r[1], r[2], "o", color=WCOL.get(o["key"], "w"), ms=3.2, mec="none", zorder=5)
    a1.set_xlim(-0.42, 0.42); a1.set_ylim(-0.95, 0.95); a1.set_aspect("equal")
    a1.set_xlabel("y"); a1.set_ylabel("z  [Earth–Moon distance]"); a1.tick_params(labelsize=8)
    a1.set_title("on the figure-8 (rotating frame)", color=S.FGDIM, fontsize=10)
    # (b) sky map, geocentric RA/Dec of the track; obs at their topocentric positions
    def radec(y):
        r = y[:, :3]
        ra = np.degrees(np.arctan2(r[:, 1], r[:, 0])) % 360
        dec = np.degrees(np.arcsin(r[:, 2] / np.linalg.norm(r, axis=1)))
        return ra, dec
    ra, dec = radec(Y)
    brk = np.where(np.abs(np.diff(ra)) > 180)[0] + 1
    cmap = plt.get_cmap("turbo"); nrm = plt.Normalize(JD[0], JD[-1])
    for seg in np.split(np.arange(ra.size), brk):
        a2.scatter(ra[seg][::6], dec[seg][::6], c=JD[seg][::6], cmap=cmap, norm=nrm, s=1.2, lw=0, alpha=0.55)
    if ins is not None:
        ri, di = radec(ins["y_joint"])
        m = ins["jd"] < JD[0]
        a2.scatter(ri[m][::3], di[m][::3], color=(1, 1, 1, 0.5), s=1.0, lw=0)
    for o in obs:
        a2.plot(o["ra"], o["dec"], "o", color=WCOL.get(o["key"], "w"), ms=4.5, mec="k", mew=0.4, zorder=5)
    # label windows at their mean sky position
    for key in WLAB:
        sel = [o for o in obs if o["key"] == key]
        if not sel:
            continue
        r0 = np.median([o["ra"] for o in sel]); d0 = np.median([o["dec"] for o in sel])
        S.label(a2, r0, d0 + (5 if d0 < 70 else -8), WLAB[key], size=8, color=WCOL[key], ha="center")
    a2.set_xlim(360, 0); a2.set_ylim(-90, 90); a2.set_xticks(range(0, 361, 30))
    a2.set_xticklabels([f"{h}h" for h in range(0, 25, 2)], fontsize=8)
    a2.set_xlabel("right ascension (geocentric track; obs topocentric)"); a2.set_ylabel("declination  [°]")
    a2.set_title("on the sky: the orbit takes it to ±62–84° declination every revolution", color=S.FGDIM, fontsize=10)
    # (c) station timeline
    codes = []
    for o in obs:
        if o["code"] not in codes:
            codes.append(o["code"])
    yk = {c: i for i, c in enumerate(codes)}
    nights = {}
    for o in obs:
        k = (o["code"], round(o["jd"] - 0.3))
        nights.setdefault(k, []).append(o)
    for (c, n), ob in nights.items():
        a3.scatter(num(np.mean([q["tt"] for q in ob])), yk[c], s=12 + 9 * len(ob), color=WCOL.get(ob[0]["key"], "w"),
                   edgecolor="k", lw=0.4, zorder=5)
    for p in SUMM["passes_final"]:
        a3.axvline(num(p["jd"])[0], color=S.SUN, lw=0.5, alpha=0.4)
    a3.axvline(num(V.jd_tt("2025-12-12T19:15:00"))[0], color=S.WARN, lw=1.4)
    a3.text(num(V.jd_tt("2025-12-14T00:00:00"))[0], len(codes) - 0.4, "flyby", color=S.WARN, fontsize=8)
    a3.set_yticks(range(len(codes))); a3.set_yticklabels(["" if c_ == "P13" else c_ for c_ in codes], fontsize=7.5)   # P13 not named in the figures; a3.set_ylim(-0.8, len(codes) - 0.2)
    a3.invert_yaxis()
    a3.xaxis.set_major_locator(mdates.MonthLocator()); a3.xaxis.set_major_formatter(mdates.DateFormatter("%b"))
    a3.set_xlim(num(V.jd_tt("2025-11-24T00:00:00"))[0], num(V.jd_tt("2026-12-14T00:00:00"))[0])
    a3.set_ylabel("station")
    a3.set_title("by station and night (dot size = number of positions) · yellow lines = passes behind the Moon",
                 color=S.FGDIM, fontsize=10)
    a3.text(num(V.jd_tt("2025-11-26T00:00:00"))[0], -1.15, "2025", color=S.FGDIM, fontsize=8)
    V.credit(fig)
    save(fig, "11_tracklets_geometry.png")
    return dict(n_obs=len(obs), n_codes=len(codes), n_nights=len(nights), codes=codes)


# ------------------------------------------------------------------ 13
def p13():
    E = Eph(JD[0], JD[-1] + 2, amr=float(D["amr"]))
    P = SUMM["passes_final"]
    fig = plt.figure(figsize=(16, 7.2))
    V.header(fig, f"{OBJ} · every pass behind the Moon is an occultation",
             f"position relative to the centre of the lunar disc as seen from the Earth's centre, ±2 h around each of the {len(P)} passes · "
             "dashed circle = disc plus the largest parallax of a ground station")
    ax = fig.add_axes([0.04, 0.09, 0.42, 0.78]); bx = fig.add_axes([0.53, 0.09, 0.45, 0.78])
    ax.add_patch(Circle((0, 0), 1.0, color="#3a4048", zorder=1))
    ax.add_patch(Circle((0, 0), 1.0, fill=False, ec=MOONC, lw=1.0, zorder=2))
    cmap = plt.get_cmap("turbo"); nrm = plt.Normalize(JD[0], JD[-1])
    rows = []
    for p in P:
        tp = p["jd"]
        i0 = np.searchsorted(JD, tp - 0.25)
        te = np.arange(tp - 2 / 24, tp + 2 / 24, 1 / 1440.0)
        sol = E.flow(Y[i0], JD[i0], te[-1] + 1e-4, t_eval=te)
        r = sol.y[:3].T; m = E.moon(te)
        # tangent-plane coordinates on the sky, centred on the Moon, north up, east left
        mh = unit(m)
        e_ = unit(np.cross([0, 0, 1.0], mh)); n_ = np.cross(mh, e_)
        u = unit(r)
        x = (u * e_).sum(1) / (u * mh).sum(1); yv = (u * n_).sum(1) / (u * mh).sum(1)
        rad = np.tan(np.arcsin(R_MOON / np.linalg.norm(m, axis=1)))
        par = 6378.0 * (1 / np.linalg.norm(m, axis=1) - 1 / np.linalg.norm(r, axis=1))
        behind = np.linalg.norm(r, axis=1) > np.linalg.norm(m, axis=1)
        sep = np.hypot(x, yv)
        geo = ((sep < rad) & behind).sum()
        allst = ((sep + par < rad) & behind).sum()
        anyst = ((sep - par < rad) & behind).sum()
        ax.plot(x / rad, yv / rad, color=cmap(nrm(tp)), lw=1.0, alpha=0.9)
        rows.append((tp, geo, allst, anyst, float(sep.min() / rad.mean()), float(par.max() / rad.mean())))
    pr = np.mean([r[5] for r in rows])
    ax.add_patch(Circle((0, 0), 1 + pr, fill=False, ec=MOONC, lw=0.8, ls=(0, (4, 3)), zorder=2))
    ax.add_patch(Circle((0, 0), 1 - pr, fill=False, ec=MOONC, lw=0.8, ls=":", zorder=2))
    S.label(ax, 0, -1 - pr - 0.12, "seen from some station", size=8, color=MOONC, ha="center")
    S.label(ax, 0, -1 + pr + 0.08, "hidden from every station", size=8, color=MOONC, ha="center")
    ax.set_xlim(-2.2, 2.2); ax.set_ylim(-2.2, 2.2); ax.set_aspect("equal")
    ax.set_xlabel("east ← → west  [lunar radii]"); ax.set_ylabel("south ← → north  [lunar radii]")
    ax.set_title("sky tracks across the lunar disc (geocentric)", color=S.FGDIM, fontsize=10)
    sm = plt.cm.ScalarMappable(norm=nrm, cmap=cmap)
    cax = ax.inset_axes([0.62, 0.05, 0.34, 0.025])
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
    tk = [V.jd_tt(f"2026-{m:02d}-01T00:00:00") for m in (2, 5, 8, 11)]
    cb.set_ticks(tk); cb.set_ticklabels(["Feb", "May", "Aug", "Nov"]); cb.ax.tick_params(labelsize=7.5)
    xs = num([r[0] for r in rows])
    bx.bar(xs, [r[3] for r in rows], width=4.5, color=(0.81, 0.84, 0.87, 0.35), label="hidden from at least one station")
    bx.bar(xs, [r[1] for r in rows], width=3.0, color=CE6C, label="hidden from the Earth's centre")
    bx.bar(xs, [r[2] for r in rows], width=1.6, color=S.WARN, label="hidden from every station")
    bx.set_ylabel("minutes behind the Moon"); bx.set_ylim(0, 85)
    bx.xaxis.set_major_locator(mdates.MonthLocator()); bx.xaxis.set_major_formatter(mdates.DateFormatter("%b"))
    bx.legend(loc="upper left", fontsize=8.5, ncol=1)
    bx.set_title(f"duration of each occultation: no ground station sees it for {min(r[2] for r in rows)}–{max(r[2] for r in rows)} "
                 "minutes every 13.4 days", color=S.FGDIM, fontsize=10)
    V.credit(fig)
    save(fig, "13_pass_occultation.png")
    return dict(min_geo=int(min(r[1] for r in rows)), max_geo=int(max(r[1] for r in rows)),
                min_all=int(min(r[2] for r in rows)), max_all=int(max(r[2] for r in rows)),
                min_any=int(min(r[3] for r in rows)), max_any=int(max(r[3] for r in rows)),
                min_sep_disc_radii=float(max(r[4] for r in rows)))


# ------------------------------------------------------------------ 10
def p10():
    I = np.load(V.DATA / "insertion.npz")
    R = json.load(open(V.DATA / "insertion.json"))
    jd, y, ym, rot = I["jd"], I["y_joint"], I["ym"], I["rot_joint"]
    fb = R["joint"]["flyby"]
    fig = plt.figure(figsize=(16, 8.8))
    V.header(fig, f"{OBJ} · into the vertical orbit by a lunar flyby, 2025 Dec 12",
             f"one trajectory fitted to all {R['final']['n']} positions of 2025 Nov 28 – 2026 Jan 6 at {R['final']['rms']:.2f}″ with three burns "
             "(diamonds) · the flyby itself is ballistic · grey = 2026 reconstruction")
    a1 = fig.add_axes([0.035, 0.08, 0.30, 0.79]); a2 = fig.add_axes([0.38, 0.40, 0.30, 0.47])
    a3 = fig.add_axes([0.38, 0.08, 0.30, 0.24]); a4 = fig.add_axes([0.73, 0.40, 0.25, 0.47])
    a5 = fig.add_axes([0.73, 0.08, 0.25, 0.24])
    t_fb = fb["jd"]
    pre = jd < t_fb; post = (jd >= t_fb) & (jd < JD[0] + 9)
    # (a) rotating frame x-y: approach from far out
    a1.plot(ROT[:, 0], ROT[:, 1], color=(1, 1, 1, 0.18), lw=0.4)
    a1.plot(rot[pre, 0], rot[pre, 1], color=MOONC, lw=1.6, label="before the flyby")
    a1.plot(rot[post, 0], rot[post, 1], color=CE6C, lw=1.6, label="after the flyby")
    a1.add_patch(Circle((0, 0), 0.03, color=S.ACCENT, zorder=6)); a1.add_patch(Circle((1, 0), 0.015, color=MOONC, zorder=7))
    S.label(a1, 0, -0.12, "Earth", size=8, color=S.ACCENT, ha="center"); S.label(a1, 1, 0.08, "Moon", size=8, color=MOONC, ha="center")
    for t, lab in ((V.jd_tt("2025-11-05T00:00:00"), "Nov 5"), (V.jd_tt("2025-11-20T00:00:00"), "Nov 20"),
                   (V.jd_tt("2025-12-01T00:00:00"), "Dec 1")):
        k = np.searchsorted(jd, t)
        a1.plot(rot[k, 0], rot[k, 1], "o", color="w", ms=3)
        S.label(a1, rot[k, 0] + 0.06, rot[k, 1], lab, size=8, color=S.FG, ha="left")
    a1.set_aspect("equal"); a1.set_xlabel("x  [Earth–Moon distance]"); a1.set_ylabel("y")
    lim = max(np.abs(rot[pre, :2]).max(), 1.3) * 1.05
    a1.set_xlim(-lim, lim); a1.set_ylim(-lim, lim)
    a1.set_title("rotating frame, lunar orbit plane: the approach", color=S.FGDIM, fontsize=10)
    bt = I["burn_tt"]; bl = [f"{b['dv_ms']:.2f} m/s" for b in R["final"]["burns"]]
    offs = [(0.08, -0.05), (0.45, -0.45), (0.45, 0.30)]
    for (t_, lab), (ox, oy) in zip(zip(bt, bl), offs):
        k = np.searchsorted(jd, t_)
        for ax_, (i_, j_) in ((a1, (0, 1)), (a2, (1, 2))):
            ax_.plot(rot[k, i_], rot[k, j_], "D", color=S.WARN, ms=6, mec="k", mew=0.5, zorder=9)
        a1.annotate(f"{V.utc_str(t_, '%b %d')} · {lab}", xy=(rot[k, 0], rot[k, 1]), xytext=(rot[k, 0] + ox, rot[k, 1] + oy),
                    color=S.WARN, fontsize=8, arrowprops=dict(arrowstyle="-", color=S.WARN, lw=0.6))
    a1.legend(loc="lower left", fontsize=8.5)
    # (b) rotating y-z: from in-plane to the figure-8
    a2.plot(ROT[:, 1], ROT[:, 2], color=(1, 1, 1, 0.18), lw=0.4)
    a2.plot(rot[pre, 1], rot[pre, 2], color=MOONC, lw=1.6); a2.plot(rot[post, 1], rot[post, 2], color=CE6C, lw=1.6)
    a2.add_patch(Circle((0, 0), 0.012, color=MOONC, zorder=7))
    a2.set_aspect("equal"); a2.set_xlim(-1.0, 1.0); a2.set_ylim(-0.9, 0.9); a2.set_xlabel("y"); a2.set_ylabel("z")
    a2.set_title("rotating frame, along the Earth–Moon line", color=S.FGDIM, fontsize=10)
    # (c) residuals
    ot = I["obs_tt"]; rr = I["resid"]
    a3.plot(num(ot), rr[:, 0], "o", ms=3, color=CE6C, label="RA cos Dec"); a3.plot(num(ot), rr[:, 1], "s", ms=3, color=S.WARN, label="Dec")
    a3.axvline(num(t_fb)[0], color=S.WARN, lw=1.0)
    for t_ in I["burn_tt"]:
        a3.axvline(num(t_)[0], color=S.WARN, lw=0.8, ls=(0, (3, 3)))
    a3.set_ylim(-3, 3); a3.set_ylabel("O − C  [″]"); a3.legend(loc="upper right", fontsize=8, ncol=2)
    a3.xaxis.set_major_locator(mdates.WeekdayLocator(byweekday=0, interval=2)); a3.xaxis.set_major_formatter(mdates.DateFormatter("%b %d"))
    a3.set_title(f"residuals of the one trajectory: {R['joint']['n']} positions, {R['joint']['rms']:.2f}″ rms", color=S.FGDIM, fontsize=10)
    # (d) Moon-centred close-up, in the plane of the flyby
    # re-integrate the flyby at one-minute resolution from the hourly state 30 h before perilune (no burn in between)
    k0 = np.searchsorted(jd, t_fb - 1.25)
    tf = np.arange(jd[k0], jd[k0] + 2.5, 1 / 1440.0)
    trf = V.hpop.propagate(y[k0], jd[k0], scale="tt", start=0.0, end=2.5, harmonics=True, srp=True, amr=float(D["amr"]), cr=1.0,
                           rtol=1e-11, atol=1e-12)
    yf = trf.states(V.tt(tf)); ymf = V.moon_state(tf)
    rel = yf[:, :3] - ymf[:, :3]
    k = np.argmin(np.linalg.norm(rel, axis=1))
    vrel = yf[k, 3:] - ymf[k, 3:]
    e1 = unit(rel[k]); e3 = unit(np.cross(rel[k], vrel)); e2 = np.cross(e3, e1)
    a4.plot((rel @ e1) / 1e3, (rel @ e2) / 1e3, color=CE6C, lw=1.6)
    a4.add_patch(Circle((0, 0), R_MOON / 1e3, color="#3a4048")); a4.add_patch(Circle((0, 0), R_MOON / 1e3, fill=False, ec=MOONC, lw=0.8))
    a4.plot(fb["d_km"] / 1e3, 0, "o", color=S.WARN, ms=5)
    S.label(a4, fb["d_km"] / 1e3 + 0.6, 0.6, f"{fb['utc']} UTC\n{fb['d_km']:,.0f} km from the centre\n"
            f"{fb['alt_km']:,.0f} km altitude · {fb['vrel_kms']:.2f} km/s", size=8.5, color=S.WARN, ha="left")
    a4.set_aspect("equal"); a4.set_xlim(-9, 11); a4.set_ylim(-10, 10)
    a4.set_xlabel("10³ km"); a4.set_ylabel("10³ km")
    a4.set_title("Moon-centred, in the plane of the flyby", color=S.FGDIM, fontsize=10)
    # (e) equatorial inclination and Earth distance through the flyby
    el = V.elements(y)
    m = jd < JD[0] + 9
    a5.plot(num(jd[m]), el["i"][m], color=CE6C, lw=1.4)
    a5.set_ylabel("inclination  [°]", color=CE6C); a5.set_ylim(0, 100)
    a6 = a5.twinx(); a6.plot(num(jd[m]), np.linalg.norm(y[m, :3], axis=1) / 1e3, color=MOONC, lw=1.0); a6.grid(False)
    a6.set_ylabel("Earth distance  [10³ km]", color=MOONC); a6.tick_params(labelsize=8, colors=MOONC)
    a5.axvline(num(t_fb)[0], color=S.WARN, lw=1.0)
    for t_ in I["burn_tt"]:
        a5.axvline(num(t_)[0], color=S.WARN, lw=0.8, ls=(0, (3, 3)))
    a5.xaxis.set_major_locator(mdates.WeekdayLocator(byweekday=0, interval=2)); a5.xaxis.set_major_formatter(mdates.DateFormatter("%b %d"))
    a5.set_title("the flyby turns the plane: inclination 29° → 84°", color=S.FGDIM, fontsize=10)
    for a in (a3, a5):
        a.tick_params(labelsize=7.5)
    V.credit(fig)
    save(fig, "10_insertion_flyby.png")


if __name__ == "__main__":
    want = sys.argv[1:] or ["10", "11", "12", "13"]
    out = json.load(open(EVO)) if EVO.exists() else {}
    if "10" in want and (V.DATA / "insertion.npz").exists():
        p10()
    if "11" in want:
        out["tracklets"] = p11()
    if "12" in want:
        out["precession"] = p12()
    if "13" in want:
        out["occultation"] = p13()
    json.dump(out, open(EVO, "w"), indent=1, default=float)
    print(json.dumps({k: v for k, v in out.items() if k != "tracklets"}, indent=1, default=float)[:3000])
