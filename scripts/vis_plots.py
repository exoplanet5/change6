#!/usr/bin/env python
"""Orbit-visual plots of the Chang'e 6 orbiter, 2026: the whole year and November.

    python scripts/vis_build.py     # connected trajectory -> plots/data/
    python scripts/vis_plots.py     # all figures -> plots/
    python scripts/vis_plots.py 05  # one figure

01_year_eci.png              ECI X-Y and X-Z, Dec 29 2025 -> Dec 13 2026
02_year_rotating.png         Earth-Moon rotating frame, three views
03_year_monthly_figure8.png  the figure-8 month by month (rotating y-z), 12 panels: Dec 2025 (approach, flyby) -> Nov 2026
04_nov_eci.png               November, ECI X-Y and X-Z
05_nov_rotating.png          November, rotating frame, three views
06_year_timeline.png         what is fitted and what is bridged: distances, passes, bridge dv
"""
import json, sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.patheffects
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Circle

sys.path.insert(0, str(Path(__file__).resolve().parent))
import vis_common as V  # noqa: E402

S = V.style()
# Which dv_solve.py solution to draw: --tag _dv0.1 (burns >= 0.1 m/s, the default).  Another
# threshold, e.g. --tag _dv0.5, writes its yearly figures with that suffix.
ARGS = sys.argv[1:]
TAG = ARGS.pop(ARGS.index("--tag") + 1) if "--tag" in ARGS else "_dv0.1"
ARGS = [a for a in ARGS if a != "--tag"]
SUFFIX = "" if TAG == "_dv0.1" else TAG
HAVE_YEAR = (V.DATA / f"year_traj{TAG}.npz").exists()
if HAVE_YEAR:
    D = np.load(V.DATA / f"year_traj{TAG}.npz")
    SUM = json.load(open(V.DATA / f"year_summary{TAG}.json"))
    jd, y, ym, rot, kind, piece = D["jd"], D["y"], D["ym"], D["rot"], D["kind"], D["piece"]
    # The short arc after the last observation (Nov 30 -> Dec 12) is drawn like the rest of the reconstruction.
    kind = np.where(kind == 3, 1, kind)
    for p_ in SUM["passes_final"]:
        p_["kind"] = 1 if p_["kind"] == 3 else p_["kind"]
    T0, T1 = jd[0], jd[-1]
    WIN = SUM["windows"]
else:                                   # November figures need only the Nov fit
    T0, T1 = V.jd_tt("2025-12-29T00:00:00"), V.jd_tt("2026-12-13T00:00:00")
CMAP = plt.get_cmap("turbo")
NORM = plt.Normalize(T0, T1)
OBJ = "Chang'e 6 orbiter (2024-083A)"
FIT, BRIDGE, BALL, PRED = 0, 1, 2, 3
LW = {FIT: 2.0, BRIDGE: 0.7, BALL: 1.2, PRED: 1.0}
ALPHA = {FIT: 1.0, BRIDGE: 0.8, BALL: 0.95, PRED: 0.9}
MONTHS = [(f"2026-{m:02d}-01", n) for m, n in zip(range(1, 13), "Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split())]
TRK = [("Apr 23", V.jd_tt("2026-04-23T04:36:00")), ("Oct 1", V.jd_tt("2026-10-01T13:10:00"))]


def runs(mask=None):
    """Index ranges of constant (piece, kind); each run keeps one sample of overlap with the
    next run of the same piece so the line has no hole."""
    key = piece * 10 + kind
    cut = np.concatenate([[0], np.where(np.diff(key))[0] + 1, [jd.size]])
    out = []
    for a, b in zip(cut[:-1], cut[1:]):
        e = b + 1 if b < jd.size and piece[b] == piece[a] else b
        idx = np.arange(a, e)
        if mask is not None:
            idx = idx[mask[idx]]
        if idx.size > 1:
            out.append((int(kind[a]), idx))
    return out


def colored(ax, x, yv, t, lw, alpha=1.0, norm=NORM, cmap=CMAP, z=3, ls="-"):
    pts = np.column_stack([x, yv]).reshape(-1, 1, 2)
    lc = LineCollection(np.concatenate([pts[:-1], pts[1:]], 1), cmap=cmap, norm=norm, lw=lw, alpha=alpha,
                        zorder=z, linestyles=ls, capstyle="round")
    lc.set_array(t[:-1]); ax.add_collection(lc)
    return lc


def draw_track(ax, xyz, i, j, mask=None, norm=NORM, cmap=CMAP, scale=1.0, lw=1.0):
    lc = None
    for k, idx in runs(mask):
        lc = colored(ax, xyz[idx, i] / scale, xyz[idx, j] / scale, jd[idx], LW[k] * lw, ALPHA[k], norm, cmap,
                     z={FIT: 5, BALL: 4, PRED: 4, BRIDGE: 3}[k], ls=(0, (2.2, 1.6)) if k == PRED else "-")
    return lc


def at(t):
    return int(np.argmin(abs(jd - t)))


def mark_windows(ax, xyz, i, j, scale=1.0, size=7.5, offs=None, dots_only=False):
    offs = offs or {}
    for w in WIN:
        k = at(0.5 * (w["obs0"] + w["obs1"]))
        ax.plot(xyz[k, i] / scale, xyz[k, j] / scale, "o", ms=4.2, color="w", mec="k", mew=0.5, zorder=9)
        if not dots_only:
            dx, dy, ha = offs.get(w["key"], (0, 0, "left"))
            S.label(ax, xyz[k, i] / scale + dx, xyz[k, j] / scale + dy, (" " if ha == "left" else "") + w["label"].replace(" – ", "–")
                    + (" " if ha == "right" else ""), size=size, ha=ha)
    for name, t in TRK:
        k = at(t)
        ax.plot(xyz[k, i] / scale, xyz[k, j] / scale, "s", ms=5, mfc="none", mec="w", mew=1.1, zorder=9)
        if not dots_only:
            dx, dy, ha = offs.get(name, (0, 0, "left"))
            S.label(ax, xyz[k, i] / scale + dx, xyz[k, j] / scale + dy, (" " if ha == "left" else "") + name
                    + (" " if ha == "right" else ""), size=size, ha=ha, color=S.FGDIM)


def month_colorbar(fig, lc, cax=None, ax=None, **kw):
    cb = fig.colorbar(lc, cax=cax, ax=ax, orientation="horizontal", **kw)
    tk = [(V.jd_tt(d + "T00:00:00"), n) for d, n in MONTHS if T0 <= V.jd_tt(d + "T00:00:00") <= T1]
    cb.set_ticks([t for t, _ in tk]); cb.set_ticklabels([n for _, n in tk])
    cb.solids.set_alpha(1.0)
    cb.ax.tick_params(labelsize=9, colors=S.FGDIM)
    return cb


def legend_year(ax, loc="lower left", extra=(), fs=8.5):
    c = CMAP(0.62)
    h = [Line2D([], [], color=c, lw=2.4, label="multi-day observed arc"),
         Line2D([], [], color=c, lw=0.8, label="between windows"),
         Line2D([], [], ls="", marker="o", color="w", mec="k", ms=5, label="observing window"),
         Line2D([], [], ls="", marker="s", mfc="none", mec="w", ms=5, label="single tracklet")] + list(extra)
    return ax.legend(handles=h, loc=loc, fontsize=fs, ncol=1, borderpad=0.7)


def earth(ax, r=9.0):
    ax.add_patch(Circle((0, 0), r, color=S.ACCENT, zorder=6))


def save(fig, name):
    V.PLOTS.mkdir(exist_ok=True)
    V.save_fig(fig, str(V.PLOTS / name))


# ------------------------------------------------------------------ rotating-frame furniture
def rot_deco(ax, plane, labels=True, fs=8):
    moon = (V.X_MOON, 0.0)
    if plane in ("xy", "xz"):
        ax.add_patch(Circle((0, 0), 0.022, color=S.ACCENT, zorder=6))
        ax.add_patch(Circle(moon, 0.012, color="#cfd6dd", zorder=7))
        ax.add_patch(Circle(moon, V.R_HILL, fill=False, ec=(1, 1, 1, 0.35), ls="--", lw=0.8, zorder=2))
        for n in ("L1", "L2"):
            ax.plot(V.LPTS[n], 0, "+", color=S.WARN, ms=8, mew=1.4, zorder=7)
            if labels:
                S.label(ax, V.LPTS[n], -0.055, n, size=fs, color=S.WARN, ha="center")
        if labels:
            S.label(ax, 0, -0.07, "Earth", size=fs, color=S.ACCENT, ha="center")
            S.label(ax, moon[0], 0.055, "Moon", size=fs, color="#cfd6dd", ha="center")
    else:
        ax.add_patch(Circle((0, 0), 0.012, color="#cfd6dd", zorder=7))
        ax.add_patch(Circle((0, 0), V.R_HILL, fill=False, ec=(1, 1, 1, 0.35), ls="--", lw=0.8, zorder=2))


XLIM, YLIM, ZLIM = (-0.20, 1.36), (-0.52, 0.52), (-1.02, 1.02)


def three_view(figw=16.0, top=1.25, bottom=1.25, left=0.75, right=0.35, gap=0.72):
    """y-z, x-z and x-y panels at one common scale, plus a free box under x-y.
    Returns fig, {name: ax}, box (figure fractions of the free area)."""
    wx, wy, wz = XLIM[1] - XLIM[0], YLIM[1] - YLIM[0], ZLIM[1] - ZLIM[0]
    s = (figw - left - right - 2 * gap) / (wy + 2 * wx)
    figh = top + bottom + wz * s
    fig = plt.figure(figsize=(figw, figh))
    f = lambda x0, y0, w, h: fig.add_axes([x0 / figw, y0 / figh, w / figw, h / figh])  # noqa: E731
    ax = {"yz": f(left, bottom, wy * s, wz * s),
          "xz": f(left + wy * s + gap, bottom, wx * s, wz * s),
          "xy": f(left + wy * s + wx * s + 2 * gap, bottom + (wz - wy) * s, wx * s, wy * s)}
    for k, (a, b) in (("yz", (YLIM, ZLIM)), ("xz", (XLIM, ZLIM)), ("xy", (XLIM, YLIM))):
        ax[k].set_xlim(*a); ax[k].set_ylim(*b); ax[k].set_aspect("equal"); ax[k].tick_params(labelsize=8)
    ax["yz"].set_xlabel("y"); ax["yz"].set_ylabel("z")
    ax["xz"].set_xlabel("x  [Earth–Moon distance]"); ax["xz"].set_ylabel("z")
    ax["xy"].set_xlabel("x  [Earth–Moon distance]"); ax["xy"].set_ylabel("y")
    ax["yz"].set_title("y–z · along the Earth–Moon line, Moon at centre", color=S.FGDIM, fontsize=10)
    ax["xz"].set_title("x–z · side view", color=S.FGDIM, fontsize=10)
    ax["xy"].set_title("x–y · lunar orbit plane", color=S.FGDIM, fontsize=10)
    x0 = left + wy * s + wx * s + 2 * gap
    box = [x0 / figw, bottom / figh, wx * s / figw, ((wz - wy) * s - 0.75) / figh]
    return fig, ax, box


IJ = {"yz": (1, 2), "xz": (0, 2), "xy": (0, 1)}


# ------------------------------------------------------------------ 01 year, ECI
def p01():
    fig = plt.figure(figsize=(16, 9.9))
    V.header(fig, f"{OBJ} · 2026 in the geocentric inertial frame",
             "J2000 equatorial (ECI) · 2025 Dec 29 → 2026 Dec 12 · colour = date · thick = multi-day observed arcs · "
             "thin = reconstructed between windows · grey = Moon")
    axs = [fig.add_axes([0.05, 0.07, 0.44, 0.83]), fig.add_axes([0.535, 0.07, 0.44, 0.83])]
    lim = 540
    offs = [{"jan": (0, 20, "left"), "feb": (0, -20, "left"), "may": (0, 18, "left"), "aug": (0, -18, "left")},
            {"jan": (0, 20, "left"), "mar": (0, -20, "left"), "jul": (0, 16, "left"), "aug": (0, -16, "left")}]
    for ax, (i, j, lab), of in zip(axs, [(0, 1, ("X  [10³ km]", "Y  [10³ km]")), (0, 2, ("X  [10³ km]", "Z  [10³ km]"))], offs):
        ax.plot(ym[::6, i] / 1e3, ym[::6, j] / 1e3, color=(0.75, 0.78, 0.82, 0.22), lw=0.5, zorder=1)
        lc = draw_track(ax, y, i, j, scale=1e3)
        earth(ax)
        mark_windows(ax, y, i, j, scale=1e3, offs=of)
        ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect("equal")
        ax.set_xlabel(lab[0]); ax.set_ylabel(lab[1])
        ax.set_title("equatorial plane (X–Y)" if j == 1 else "meridian plane (X–Z)", color=S.FGDIM, fontsize=10)
    legend_year(axs[0])
    month_colorbar(fig, lc, ax=axs, fraction=0.025, pad=0.06, aspect=60)
    V.credit(fig)
    save(fig, "01_year_eci" + SUFFIX + ".png")


# ------------------------------------------------------------------ 02 year, rotating
def p02():
    fig, ax, box = three_view()
    V.header(fig, f"{OBJ} · 2026 in the Earth–Moon rotating frame",
             "x → Moon, z = lunar orbit normal, unit = instantaneous Earth–Moon distance · colour = date · "
             "thick = multi-day observed arcs · thin = reconstructed · dashed circle = lunar Hill sphere")
    for k, (i, j) in IJ.items():
        lc = draw_track(ax[k], rot if k != "yz" else rot - [V.X_MOON, 0, 0], i, j, lw=0.85)
        rot_deco(ax[k], k)
        mark_windows(ax[k], rot if k != "yz" else rot - [V.X_MOON, 0, 0], i, j, dots_only=True)
    cax = fig.add_axes([box[0], box[1] + box[3] - 0.022, box[2], 0.018])
    month_colorbar(fig, lc, cax=cax)
    lax = fig.add_axes([box[0], box[1], box[2], box[3] - 0.075]); lax.axis("off")
    leg = legend_year(lax, loc="upper left", fs=8.2)
    leg.set_bbox_to_anchor((0.0, 1.0))
    n = [p for p in SUM["passes_final"] if p["kind"] != BRIDGE]
    d = np.array([p["d_km"] for p in SUM["passes_final"]]) / 1e3
    df = np.array([p["d_km"] for p in n]) / 1e3
    dv = sum(b["sum_dv_ms"] for b in SUM["bridges"])
    tp = np.array([p["jd"] for p in SUM["passes_final"]])
    S.hud(lax, [(f"{len(d)} lunar passes behind the Moon", S.FG, True),
                (f"spacing  {np.diff(tp).min():.1f}–{np.diff(tp).max():.1f} d", S.FGDIM, False),
                (f"fitted   {df.min():.1f}–{df.max():.1f}k km", S.FGDIM, False),
                (f"bridged  {d.min():.1f}–{d.max():.1f}k km", S.FGDIM, False),
                (f"z reach  ±{abs(rot[:, 2]).max():.2f}", S.FGDIM, False),
                (f"burns    {sum(len(b['impulses']) for b in SUM['bridges'])}, Σ|Δv| {dv:.1f} m/s", S.FGDIM, False)],
          x0=0.50, y0=0.16, lh=0.105, width=0.50, fontsize=8.2)
    V.credit(fig)
    save(fig, "02_year_rotating" + SUFFIX + ".png")


# ------------------------------------------------------------------ 03 monthly figure-8
def p03():
    """12 panels: December 2025 (approach in the Moon's plane, the Dec 12 flyby, the first loop; insertion fit) and
    January - November 2026; legend and colour bar in a strip below."""
    from vis_build import read_obs
    cols, rows = 6, 2
    wy, wz = 1.04, 2.04
    figw = 16.0; left, right, gap, top, bottom, vgap = 0.6, 0.25, 0.30, 1.25, 1.30, 0.55
    s = (figw - left - right - (cols - 1) * gap) / (cols * wy)
    figh = top + bottom + rows * wz * s + (rows - 1) * vgap
    fig = plt.figure(figsize=(figw, figh))
    V.header(fig, f"{OBJ} · the figure-8, month by month, 2025 Dec – 2026 Nov",
             "Earth–Moon rotating frame, y–z seen along the Earth–Moon line, Moon at the centre · colour = day of month · "
             "thick = observed arc · thin = reconstructed")
    cm = plt.get_cmap("turbo"); nrm = plt.Normalize(1, 32)
    R = rot - [V.X_MOON, 0, 0]
    day = lambda t_: np.array([q.day + (q.hour + q.minute / 60) / 24 for q in V.tt(t_).utc.datetime])  # noqa: E731
    dom = day(jd)
    mon = np.array([q.month if q.year == 2026 else 0 for q in V.tt(jd).utc.datetime])
    # December 2025 from the insertion fit (dyn_insertion.py), up to the first sample of the 2026 solution
    INS = np.load(V.DATA / "insertion.npz")
    t_fb = float(INS["t_perilune"])
    fb = json.load(open(V.DATA / "insertion.json"))["final"]["flyby"]
    ki = (INS["jd"] >= V.jd_tt("2025-12-01T00:00:00")) & (INS["jd"] < jd[0])
    Ri, ti, yi, ymi = INS["rot_joint"][ki] - [V.X_MOON, 0, 0], INS["jd"][ki], INS["y_joint"][ki], INS["ym"][ki]
    o1 = np.array([V.jd_tt(V.Time(j_, format="jd", scale="utc").isot) for j_, *_ in read_obs("obs/apparition_1.txt")])
    arcs = [(o1[o1 < t_fb].min(), o1[o1 < t_fb].max()), (o1[o1 > t_fb].min(), o1[o1 > t_fb].max())]
    ip = [q for q in V.lunar_passes(INS["jd"], INS["y_joint"], INS["ym"], 80e3) if q[0] > t_fb + 2]

    def incl(yy, mm_):
        h_ = np.cross(yy[:, :3], yy[:, 3:]); hm_ = np.cross(mm_[:, :3], mm_[:, 3:])
        return V.elements(yy)["i"], np.degrees(np.arccos((h_ * hm_).sum(1) / np.linalg.norm(h_, axis=1) / np.linalg.norm(hm_, axis=1)))
    el_i, im = incl(y, ym)
    ei_i, eim = incl(yi, ymi)
    before, after = ti < t_fb - 0.5, ti > t_fb + 2.5
    lc = None
    for m in range(0, 12):                                      # 0 = December 2025
        r, c = divmod(m, cols)
        ax = fig.add_axes([(left + c * (wy * s + gap)) / figw, (bottom + (rows - 1 - r) * (wz * s + vgap)) / figh,
                           wy * s / figw, wz * s / figh])
        mk = mon == m
        if m == 0:
            di = day(ti)
            colored(ax, Ri[:, 1], Ri[:, 2], di, LW[BRIDGE] * 0.95, ALPHA[BRIDGE], nrm, cm, z=3)
            for t0_, t1_ in arcs:
                ko = (ti >= t0_) & (ti <= t1_)
                if ko.sum() > 1:
                    colored(ax, Ri[ko, 1], Ri[ko, 2], di[ko], LW[FIT] * 0.95, 1.0, nrm, cm, z=5)
                kmid = int(np.argmin(abs(ti - 0.5 * (t0_ + t1_))))
                ax.plot(Ri[kmid, 1], Ri[kmid, 2], "o", ms=4.5, color="w", mec="k", mew=0.5, zorder=9)
            ax.plot(0, 0, "*", ms=11, mfc=S.WARN, mec="k", mew=0.5, zorder=10)
            S.label(ax, 0.05, -0.11, "Dec 12 flyby", size=6.8, color=S.WARN, ha="left")
            S.label(ax, 0.49, 0.07, "approach in the\nMoon's plane ←", size=6.3, color=S.FGDIM, ha="right", va="bottom")
            for tp_, dp_, kk_ in ip:
                q = INS["rot_joint"][kk_] - [V.X_MOON, 0, 0]
                ax.plot(q[1], q[2], "*", ms=9, mfc=S.SUN, mec="k", mew=0.5, zorder=8)
        for k, idx in runs(mk):
            lc = colored(ax, R[idx, 1], R[idx, 2], dom[idx], LW[k] * 0.95, ALPHA[k], nrm, cm, z=5 if k == FIT else 3)
        rot_deco(ax, "yz", labels=False)
        for t_, mk_ in [(0.5 * (w["obs0"] + w["obs1"]), "o") for w in WIN] + [(t, "s") for _, t in TRK]:
            if mon[at(t_)] == m and (m or t_ >= jd[0]):
                ax.plot(R[at(t_), 1], R[at(t_), 2], mk_, ms=4.5, color="w", mec="k" if mk_ == "o" else "w", mew=0.5 if mk_ == "o" else 1.1,
                        mfc="w" if mk_ == "o" else "none", zorder=9)
        for p in SUM["passes_final"]:
            t = V.tt(p["jd"]).utc.datetime
            if t.month == m and t.year == 2026:
                kk = at(p["jd"])
                ax.plot(R[kk, 1], R[kk, 2], "*", ms=9, mfc=S.SUN, mec="k", mew=0.5, zorder=8)
        ax.set_xlim(-0.52, 0.52); ax.set_ylim(-1.02, 1.02); ax.set_aspect("equal")
        ax.set_xticks([-0.4, 0, 0.4]); ax.set_yticks([-1, -0.5, 0, 0.5, 1]); ax.tick_params(labelsize=7)
        if c:
            ax.set_yticklabels([])
        ax.set_title("Dec 2025" if m == 0 else MONTHS[m - 1][1], color=S.FG, fontsize=10, pad=3)
        if m == 0:
            txt = (f"i {ei_i[before].mean():.0f}°→{ei_i[after].mean():.0f}°  to Moon's plane {eim[before].mean():.0f}°→{eim[after].mean():.0f}°\n"
                   f"flyby {fb['d_km']/1e3:.1f}k km · pass " + ", ".join(f"{dp_/1e3:.0f}k" for _, dp_, _ in ip) + " km")
        else:
            ps = [p for p in SUM["passes_final"] if V.tt(p["jd"]).utc.datetime.month == m and V.tt(p["jd"]).utc.datetime.year == 2026]
            txt = (f"i {el_i[mk].mean():.0f}°  to Moon's plane {im[mk].mean():.0f}°\n"
                   + "passes " + ", ".join(f"{p['d_km']/1e3:.0f}k" for p in ps) + " km")
        S.label(ax, -0.49, -0.99, txt, size=6.8, va="bottom", color=S.FGDIM)
    # legend and colour bar in a strip below the panels
    lax = fig.add_axes([left / figw, 0.30 / figh, 0.66, 0.55 / figh]); lax.axis("off")
    h_ = [Line2D([], [], color=cm(0.6), lw=2.2, label="observed arc"),
          Line2D([], [], color=cm(0.6), lw=0.8, label="reconstructed"),
          Line2D([], [], ls="", marker="*", mfc=S.SUN, mec="k", ms=10, label="lunar pass"),
          Line2D([], [], ls="", marker="*", mfc=S.WARN, mec="k", ms=11, label="2025 Dec 12 flyby"),
          Line2D([], [], ls="", marker="o", color="w", mec="k", ms=5, label="observing window"),
          Line2D([], [], ls="", marker="s", mfc="none", mec="w", ms=5, label="single tracklet"),
          Line2D([], [], color=(1, 1, 1, 0.5), lw=0.8, ls="--", label="Hill sphere")]
    lax.legend(handles=h_, loc="center left", fontsize=8.5, ncol=4, borderpad=0.7, columnspacing=1.6)
    cax = fig.add_axes([0.74, 0.62 / figh, 0.22, 0.15 / figh])
    cb = fig.colorbar(lc, cax=cax, orientation="horizontal"); cb.set_ticks([1, 10, 20, 31]); cb.solids.set_alpha(1)
    cb.set_label("day of month (UTC)", color=S.FGDIM, fontsize=8.5); cb.ax.tick_params(labelsize=8, colors=S.FGDIM)
    V.credit(fig)
    save(fig, "03_year_monthly_figure8" + SUFFIX + ".png")


# ------------------------------------------------------------------ November data
def november():
    w = V.load_window(V.WINDOWS[-1])
    a, b = V.jd_tt("2026-11-01T00:00:00"), V.jd_tt("2026-12-01T00:00:00")
    tr = V.propagate(w["state"], w["epoch"], a - 0.5, b + 0.5)
    t = np.arange(a, b + 1e-9, 10 / 1440)
    yy, mm = V.sample(tr, t)
    N = dict(w=w, t=t, y=yy, ym=mm, rot=V.rotating(yy[:, :3], mm), a=a, b=b)
    N["passes"] = V.lunar_passes(t, yy, mm, 80e3)
    N["days"] = [(d, V.jd_tt(f"2026-11-{d:02d}T00:00:00")) for d in range(1, 31)] + [(1, b)]
    return N


def nov_track(ax, N, xyz, i, j, norm, scale=1.0, lw=1.0):
    t, w = N["t"], N["w"]
    pre, obs, post = t <= w["obs0"], (t >= w["obs0"]) & (t <= w["obs1"]), t >= w["obs1"]
    lc = colored(ax, xyz[pre, i] / scale, xyz[pre, j] / scale, t[pre], 1.5 * lw, 1.0, norm, z=4)
    ax.plot(xyz[obs, i] / scale, xyz[obs, j] / scale, color="w", lw=5.2 * lw, alpha=0.9, zorder=4, solid_capstyle="round")
    colored(ax, xyz[obs, i] / scale, xyz[obs, j] / scale, t[obs], 2.6 * lw, 1.0, norm, z=5)
    colored(ax, xyz[post, i] / scale, xyz[post, j] / scale, t[post], 1.5 * lw, 1.0, norm, z=4)
    return lc


def nov_ticks(ax, N, xyz, i, j, scale=1.0, every=5, size=7.5, offs=None, labels=True):
    offs = offs or {}
    for d, tj in N["days"]:
        k = int(np.argmin(abs(N["t"] - tj)))
        big = d in (1, 5, 10, 15, 20, 25, 30) and tj < N["b"] - 0.5
        ax.plot(xyz[k, i] / scale, xyz[k, j] / scale, "o", ms=3.6 if big else 1.8, color="w", mec="k", mew=0.4 if big else 0, zorder=8)
        if big and labels:
            dx, dy, ha = offs.get(d, (0, 0, "left"))
            S.label(ax, xyz[k, i] / scale + dx, xyz[k, j] / scale + dy, (" " if ha == "left" else "") + f"Nov {d}"
                    + (" " if ha == "right" else ""), size=size, ha=ha)


def nov_arrows(ax, N, xyz, i, j, scale=1.0, days=(3.5, 8.5, 17.5, 21.0, 28.5)):
    for d in days:
        k = int(np.argmin(abs(N["t"] - (N["a"] + d - 1))))
        p0 = xyz[k, [i, j]] / scale; p1 = xyz[k + 30, [i, j]] / scale
        ax.annotate("", xy=p1, xytext=p0, zorder=9,
                    arrowprops=dict(arrowstyle="-|>", color="w", lw=0, mutation_scale=13, shrinkA=0, shrinkB=0))


def nov_cbar(fig, lc, cax):
    cb = fig.colorbar(lc, cax=cax, orientation="horizontal")
    tk = [(V.jd_tt(f"2026-11-{d:02d}T00:00:00"), f"{d}") for d in (1, 5, 10, 15, 20, 25, 30)]
    cb.set_ticks([t for t, _ in tk]); cb.set_ticklabels([n for _, n in tk]); cb.solids.set_alpha(1)
    cb.set_label("November 2026 (UTC)", color=S.FGDIM, fontsize=9); cb.ax.tick_params(labelsize=8.5, colors=S.FGDIM)


def nov_legend(ax, loc, fs=8.5, moon=False):
    c = CMAP(0.6)
    h = [Line2D([], [], color=c, lw=3.0, label="observed arc, Nov 22–30",
                path_effects=[matplotlib.patheffects.withStroke(linewidth=5.5, foreground="w")]),
         Line2D([], [], color=c, lw=1.6, label="fit, propagated"),
         Line2D([], [], ls="", marker="*", mfc=S.SUN, mec="k", ms=12, label="lunar pass")]
    if moon:
        h.append(Line2D([], [], color=c, lw=3.5, alpha=0.45, label="Moon, same dates"))
    return ax.legend(handles=h, loc=loc, fontsize=fs, borderpad=0.7)


# ------------------------------------------------------------------ 04 November, ECI
def p04():
    N = november()
    norm = plt.Normalize(N["a"], N["b"])
    fig = plt.figure(figsize=(16, 9.9))
    V.header(fig, f"{OBJ} · November 2026 in the geocentric inertial frame",
             "J2000 equatorial (ECI) · Nov 1 → Dec 1 · colour = date, for the orbiter and for the Moon · "
             "orbit fitted to Nov 22–30 (55 positions, through the Nov 26 pass), epoch Nov 24.0 TT")
    axs = [fig.add_axes([0.05, 0.07, 0.44, 0.83]), fig.add_axes([0.535, 0.07, 0.44, 0.83])]
    lim = 540
    offs = [{1: (0, 24, "left"), 30: (-6, 20, "right"), 25: (0, -14, "left")}, {}]
    plab = [[(-22, -32, "right"), (30, 42, "left")], [(24, -38, "left"), (-22, 40, "right")]]   # per panel: Nov 12, Nov 26
    for n, (ax, (i, j, lab)) in enumerate(zip(axs, [(0, 1, ("X  [10³ km]", "Y  [10³ km]")), (0, 2, ("X  [10³ km]", "Z  [10³ km]"))])):
        colored(ax, N["ym"][:, i] / 1e3, N["ym"][:, j] / 1e3, N["t"], 3.5, 0.45, norm, z=2)
        for d, tj in N["days"]:
            if d in (1, 5, 10, 15, 20, 25, 30) and tj < N["b"] - 0.5:
                k = int(np.argmin(abs(N["t"] - tj)))
                ax.plot(N["ym"][k, i] / 1e3, N["ym"][k, j] / 1e3, "o", ms=3, color="#cfd6dd", zorder=3)
                S.label(ax, N["ym"][k, i] / 1e3, N["ym"][k, j] / 1e3, f" {d}", size=6.5, color=S.FGDIM)
        lc = nov_track(ax, N, N["y"], i, j, norm, scale=1e3)
        nov_ticks(ax, N, N["y"], i, j, scale=1e3, offs=offs[n])
        nov_arrows(ax, N, N["y"], i, j, scale=1e3)
        earth(ax, r=8)
        for (tp, dp, k) in N["passes"]:
            ax.plot([N["y"][k, i] / 1e3, N["ym"][k, i] / 1e3], [N["y"][k, j] / 1e3, N["ym"][k, j] / 1e3], color=S.SUN, lw=0.9, zorder=6)
            ax.plot(N["ym"][k, i] / 1e3, N["ym"][k, j] / 1e3, "o", ms=9, color="#cfd6dd", mec="k", zorder=7)
            ax.plot(N["y"][k, i] / 1e3, N["y"][k, j] / 1e3, "*", ms=15, mfc=S.SUN, mec="k", zorder=9)
            dx, dy, ha = plab[n][0 if tp < N["a"] + 20 else 1]
            S.label(ax, N["y"][k, i] / 1e3 + dx, N["y"][k, j] / 1e3 + dy,
                    f"{V.utc_str(tp, '%b %d %H:%M')} UTC\n{dp/1e3:.1f}k km from the Moon", size=8, color=S.SUN, ha=ha)
        ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect("equal")
        ax.set_xlabel(lab[0]); ax.set_ylabel(lab[1])
        ax.set_title("equatorial plane (X–Y)" if j == 1 else "meridian plane (X–Z)", color=S.FGDIM, fontsize=10)
    nov_legend(axs[0], "upper left", moon=True)
    el = N["w"]["el"]
    S.hud(axs[1], [("Nov 24.0 TT, geocentric osculating", S.FG, True),
                   (f"a {el['a']*V.AU:,.0f} km   e {el['e']:.4f}", S.FGDIM, False),
                   (f"i {el['i']:.2f}°   Ω {el['asc_node']:.2f}°   ω {el['arg_per']:.2f}°", S.FGDIM, False),
                   (f"q {el['q']*V.AU/1e3:.0f}k   Q {el['Q']*V.AU/1e3:.0f}k km   P {el['P']:.2f} d", S.FGDIM, False)],
          x0=0.012, y0=0.02, lh=0.034, width=0.50, fontsize=8.5)
    cax = fig.add_axes([0.30, 0.045, 0.40, 0.014]); nov_cbar(fig, lc, cax)
    V.credit(fig)
    save(fig, "04_nov_eci.png")


# ------------------------------------------------------------------ 05 November, rotating
def p05():
    N = november()
    norm = plt.Normalize(N["a"], N["b"])
    fig, ax, box = three_view()
    V.header(fig, f"{OBJ} · the November 2026 figure-8",
             "Earth–Moon rotating frame: x → Moon, z = lunar orbit normal, unit = instantaneous Earth–Moon distance · "
             "Nov 1 → Dec 1 · orbit fitted to Nov 22–30")
    R = {"xy": N["rot"], "xz": N["rot"], "yz": N["rot"] - [V.X_MOON, 0, 0]}
    offs = {"yz": {15: (0, 0, "right"), 20: (0, 0, "right"), 10: (0, 0.02, "left")}, "xz": {}, "xy": {}}
    for k, (i, j) in IJ.items():
        lc = nov_track(ax[k], N, R[k], i, j, norm, lw=1.15)
        rot_deco(ax[k], k)
        nov_ticks(ax[k], N, R[k], i, j, offs=offs[k], labels=(k != "xy"))
        if k != "xy":
            nov_arrows(ax[k], N, R[k], i, j)
        for (tp, dp, kk) in N["passes"]:
            ax[k].plot(R[k][kk, i], R[k][kk, j], "*", ms=14, mfc=S.SUN, mec="k", zorder=9)
    for n, (tp, dp, kk) in enumerate(N["passes"]):
        sgn = -1 if n % 2 == 0 else 1
        S.label(ax["yz"], 0.19 * sgn, 0.0, f"{V.utc_str(tp, '%b %d %H:%M')} UTC\n{dp/1e3:.1f}k km", size=7.8,
                color=S.SUN, va="center", ha="right" if sgn < 0 else "left")
    cax = fig.add_axes([box[0], box[1] + box[3] - 0.022, box[2], 0.018]); nov_cbar(fig, lc, cax)
    lax = fig.add_axes([box[0], box[1], box[2], box[3] - 0.10]); lax.axis("off")
    leg = nov_legend(lax, "upper left", fs=8.2); leg.set_bbox_to_anchor((0.0, 1.0))
    r = N["rot"]; dE = np.linalg.norm(N["y"][:, :3], axis=1)
    S.hud(lax, [("one figure-8 ≈ 27 d", S.FG, True),
                (f"z   {r[:, 2].min():+.2f} … {r[:, 2].max():+.2f}", S.FGDIM, False),
                (f"y   {r[:, 1].min():+.2f} … {r[:, 1].max():+.2f}", S.FGDIM, False),
                (f"x   {r[:, 0].min():+.2f} … {r[:, 0].max():+.2f}", S.FGDIM, False),
                (f"Earth  {dE.min()/1e3:.0f}–{dE.max()/1e3:.0f}k km", S.FGDIM, False),
                ("passes " + "–".join(f"{p[1]/1e3:.1f}" for p in sorted(N["passes"], key=lambda q: q[1])) + "k km behind the Moon", S.SUN, False)],
          x0=0.46, y0=0.18, lh=0.125, width=0.54, fontsize=8.0)
    V.credit(fig)
    save(fig, "05_nov_rotating.png")


# ------------------------------------------------------------------ 06 timeline
def p06():
    import matplotlib.dates as mdates
    dt = V.tt(jd).utc.datetime
    num = mdates.date2num(dt)
    n2 = lambda t: mdates.date2num(V.tt(t).utc.datetime)  # noqa: E731
    dE = np.linalg.norm(y[:, :3], axis=1) / 1e3; dM = np.linalg.norm(y[:, :3] - ym[:, :3], axis=1) / 1e3
    el = V.elements(y)
    fig, axs = plt.subplots(4, 1, figsize=(16, 9.9), sharex=True, gridspec_kw=dict(height_ratios=[1.25, 1, 1, 0.9]))
    fig.subplots_adjust(left=0.065, right=0.975, top=0.905, bottom=0.06, hspace=0.08)
    V.header(fig, f"{OBJ} · 2026 timeline: observations, lunar passes and burn history",
             "green bands = observing windows with a fitted orbit · white lines = single tracklets · yellow = lunar passes · "
             "bars = burns of the reconstruction, each ≥ %g m/s (not measured burns)" % SUM["fit"]["dv_min_ms"])

    def seg(ax, v, col, lw=1.0):
        for k, idx in runs():
            ax.plot(num[idx], v[idx], color=col, lw=lw * (1.7 if k == FIT else 0.8), alpha=1 if k != BRIDGE else 0.75,
                    ls="--" if k == PRED else "-")
    ax = axs[0]
    seg(ax, dE, S.ACCENT); seg(ax, dM, "#cfd6dd")
    ax.plot(num, np.linalg.norm(ym[:, :3], axis=1) / 1e3, color=(1, 1, 1, 0.25), lw=0.7)
    ax.set_ylabel("distance  [10³ km]"); ax.set_ylim(0, 640)
    ax.legend(handles=[Line2D([], [], color=S.ACCENT, lw=1.6, label="to Earth"), Line2D([], [], color="#cfd6dd", lw=1.6, label="to Moon"),
                       Line2D([], [], color=(1, 1, 1, 0.35), lw=0.8, label="Earth–Moon")], loc="upper right", fontsize=8, ncol=3)
    ax = axs[1]
    seg(ax, rot[:, 2], "#ce93d8"); seg(ax, rot[:, 1], S.OK)
    ax.set_ylabel("rotating frame  [EM dist]"); ax.set_ylim(-1.05, 1.05)
    ax.legend(handles=[Line2D([], [], color="#ce93d8", lw=1.6, label="z"), Line2D([], [], color=S.OK, lw=1.6, label="y")],
              loc="upper right", fontsize=8, ncol=2)
    ax = axs[2]
    seg(ax, el["i"], "#ffab91")
    ax.set_ylabel("i  [deg]", color="#ffab91"); ax.set_ylim(55, 92)
    ax2 = ax.twinx(); ax2.grid(False)
    for k, idx in runs():
        ax2.plot(num[idx], np.degrees(np.unwrap(np.radians(el["node"])))[idx], color=S.ACCENT, lw=1.7 if k == FIT else 0.8,
                 alpha=1 if k != BRIDGE else 0.75)
    ax2.set_ylabel("Ω  [deg]", color=S.ACCENT)
    ax = axs[3]
    top = max(im["mag_ms"] for b in SUM["bridges"] for im in b["impulses"])
    for b in SUM["bridges"]:
        last, lift = -99.0, 0
        for im in b["impulses"]:
            ax.bar(n2(im["jd"]), im["mag_ms"], width=1.6, color=S.WARN, zorder=3)
            lift = (lift + 1) % 3 if im["jd"] - last < 11 else 0     # stagger the labels of burns close in time
            last = im["jd"]
            yl = im["mag_ms"] + 0.02 * top + lift * 0.27 * top
            if lift:
                ax.plot([n2(im["jd"])] * 2, [im["mag_ms"], yl], color=S.WARN, lw=0.6, alpha=0.6, zorder=2)
            S.label(ax, n2(im["jd"]), yl, f"{im['mag_ms']:.2f}\n{V.utc_str(im['jd'], '%b %d')}", size=7.2, ha="center",
                    va="bottom", color=S.WARN)
        ax.text(n2(b["t0"] + 0.36 * (b["t1"] - b["t0"])), 0.88, f"Σ {b['sum_dv_ms']:.2f} m/s in {len(b['impulses'])} burns",
                color=S.WARN, fontsize=8.5, ha="left", transform=ax.get_xaxis_transform(), path_effects=[S.HALO])
    ax.set_ylabel("burn Δv  [m/s]"); ax.set_ylim(0, 2.15 * top)
    for a in axs:
        for w in WIN:
            a.axvspan(n2(w["obs0"]) - 0.4, n2(w["obs1"]) + 0.4, color=(0.48, 0.85, 0.48, 0.28), lw=0, zorder=0)
        for _, t in TRK:
            a.axvline(n2(t), color=(1, 1, 1, 0.6), lw=1.0, zorder=1)
        for p in SUM["passes_final"]:
            a.axvline(n2(p["jd"]), color=(1, 0.84, 0.31, 0.28), lw=0.8, zorder=1)
    for w in WIN:
        S.label(axs[0], n2(0.5 * (w["obs0"] + w["obs1"])), 40, w["label"].replace(" – ", "–"), size=7.5, ha="center", color=S.OK)
    for name, t in TRK:
        S.label(axs[0], n2(t), 85, name, size=7.5, ha="center", color=S.FG)
    axs[-1].xaxis.set_major_locator(mdates.MonthLocator()); axs[-1].xaxis.set_major_formatter(mdates.DateFormatter("%b"))
    axs[-1].set_xlim(n2(T0) - 3, n2(T1) + 3)
    V.credit(fig)
    save(fig, "06_year_timeline" + SUFFIX + ".png")


if __name__ == "__main__":
    todo = ARGS or ["01", "02", "03", "04", "05", "06"]
    for n in todo:
        globals()[f"p{n}"]()
