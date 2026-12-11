#!/usr/bin/env python
"""Figures of the CE6 orbit-dynamics study (same look as vis_plots.py).

    python scripts/dyn_cr3bp.py     # family            -> plots/data/dyn_family.npz
    python scripts/dyn_ce6.py       # CE6 in real model -> plots/data/dyn_ce6.npz, dyn_ce6.json
    python scripts/dyn_plots.py     # all three figures (or: dyn_plots.py 08)

07_vertical_family.png        the Earth-Moon L2 vertical Lyapunov family and where CE6 sits in it
08_ce6_vs_cr3bp.png           the flown track against the CR3BP member; what the real Moon adds
09_instability_control.png    growth rates on the flown track, life without burns, station-keeping cost, fate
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
import dyn_cr3bp as C  # noqa: E402
from dyn_eph import Eph, MU_EM  # noqa: E402

S = V.style()
OBJ = "Chang'e 6 orbiter (2024-083A)"
FAM = np.load(V.DATA / "dyn_family.npz")
A = np.load(V.DATA / "dyn_ce6.npz")
R = json.load(open(V.DATA / "dyn_ce6.json"))
D = np.load(V.DATA / "year_traj_dv0.1.npz")
MOONC, CE6C, MEMC = "#cfd6dd", S.ACCENT, S.SUN
num = lambda t: mdates.date2num(V.tt(np.atleast_1d(t)).utc.datetime)  # noqa: E731


def save(fig, name):
    V.save_fig(fig, str(V.PLOTS / name))
    print("wrote", name)


def moon_deco(ax, plane, fs=8):
    """Moon at x = 1 (geocentric synodic frame, as in figures 02 and 05)."""
    if plane == "yz":
        ax.add_patch(Circle((0, 0), 0.012, color=MOONC, zorder=7))
        ax.add_patch(Circle((0, 0), V.R_HILL, fill=False, ec=(1, 1, 1, 0.35), ls="--", lw=0.8, zorder=2))
        return
    ax.add_patch(Circle((0, 0), 0.022, color=S.ACCENT, zorder=6))
    ax.add_patch(Circle((1, 0), 0.012, color=MOONC, zorder=7))
    ax.add_patch(Circle((1, 0), V.R_HILL, fill=False, ec=(1, 1, 1, 0.35), ls="--", lw=0.8, zorder=2))
    for n in ("L1", "L2"):
        ax.plot(V.LPTS[n], 0, "+", color=S.WARN, ms=8, mew=1.4, zorder=7)
        S.label(ax, V.LPTS[n], -0.07, n, size=fs, color=S.WARN, ha="center")
    S.label(ax, 0, -0.08, "Earth", size=fs, color=S.ACCENT, ha="center")
    S.label(ax, 1, 0.06, "Moon", size=fs, color=MOONC, ha="center")


def date_axis(ax):
    ax.xaxis.set_major_locator(mdates.MonthLocator())
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%b"))


# ------------------------------------------------------------------ 07 family
def p07():
    q, T, inc = FAM["q"], FAM["T"] * C.TU, FAM["inc"]
    nu1, nu2 = FAM["nu1"].real, FAM["nu2"].real
    m = R["match"]["member"]
    fig = plt.figure(figsize=(16, 6.7))
    V.header(fig, "Earth–Moon L2 vertical Lyapunov family · where the Chang'e 6 orbiter sits",
             "circular restricted three-body problem, rotating frame, lengths in Earth–Moon distances · the family runs from L2 "
             "(inclination 0°) to a planar retrograde orbit round the Earth (180°)")
    sc, y0 = 2.2 / 16, 0.10                        # 2.2 in per Earth-Moon distance: both views at one scale
    hh = 2.16 * sc * 16 / 6.7
    a1 = fig.add_axes([0.04, y0, 2.16 * sc, hh]); a2 = fig.add_axes([0.04 + 2.16 * sc + 0.035, y0, 2.38 * sc, hh])
    xr = 0.04 + 4.54 * sc + 0.035 + 0.055
    a3 = fig.add_axes([xr, y0 + 0.53 * hh, 0.985 - xr, 0.47 * hh]); a4 = fig.add_axes([xr, y0, 0.985 - xr, 0.47 * hh], sharex=a3)
    cmap = plt.get_cmap("turbo"); norm = plt.Normalize(0, 180)
    targets = [5, 12, 20, 30, 42, 70, 90, 110, 130, 150, 170]
    for it in targets:
        i = int(np.argmin(np.abs(inc - it)))
        tr = C.member(q[i], nsamp=721)["traj"]
        col = cmap(norm(inc[i]))
        a1.plot(tr[:, 1], tr[:, 2], color=col, lw=1.0, alpha=0.9)
        a2.plot(tr[:, 0] + MU_EM, tr[:, 2], color=col, lw=1.0, alpha=0.9)
    mt = A["mem_traj"]
    a1.plot(mt[:, 1], mt[:, 2], color=CE6C, lw=2.6, zorder=8); a2.plot(mt[:, 0] + MU_EM, mt[:, 2], color=CE6C, lw=2.6, zorder=8)
    for ax, pl in ((a1, "yz"), (a2, "xz")):
        moon_deco(ax, pl); ax.set_aspect("equal"); ax.tick_params(labelsize=8); ax.set_ylim(-1.08, 1.08)
    a1.set_xlim(-1.08, 1.08); a2.set_xlim(-1.08, 1.30)
    a1.set_xlabel("y"); a1.set_ylabel("z"); a2.set_xlabel("x"); a2.set_ylabel("z")
    a1.set_title("y–z · along the Earth–Moon line, Moon at centre", color=S.FGDIM, fontsize=10)
    a2.set_title("x–z · side view", color=S.FGDIM, fontsize=10)
    S.label(a1, 0.0, 0.70, "CE6", size=9.5, color=CE6C, ha="center")
    S.label(a1, 0.0, -1.03, "each orbit is flown twice through the centre per period", size=8, color=S.FGDIM, ha="center")
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    cax = a2.inset_axes([0.05, 0.13, 0.40, 0.018]); cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
    cb.set_ticks([0, 45, 90, 135, 180]); cb.ax.tick_params(labelsize=7.5)
    cb.set_label("inclination to the Moon's orbit plane  [°]", fontsize=8, color=S.FGDIM)
    # stability
    a3.semilogy(inc, nu1, color=S.WARN, lw=1.8, label="first pair  ν₁")
    a3.semilogy(inc, np.maximum(nu2, 1e-3), color=S.OK, lw=1.8, label="second pair  ν₂")
    a3.axhline(1, color=(1, 1, 1, 0.45), lw=0.8, ls="--")
    a3.text(100, 0.66, "stable below 1", color=S.FGDIM, fontsize=8, ha="left")
    a3.plot([m["inc"]] * 2, [m["nu1"], m["nu2"]], "o", color=CE6C, ms=7, zorder=9)
    S.label(a3, m["inc"] + 4, m["nu1"] * 1.25, f"CE6  ν₁ = {m['nu1']:.0f}", size=9, color=CE6C, ha="left")
    S.label(a3, m["inc"] + 4, m["nu2"] * 0.52, f"ν₂ = {m['nu2']:.1f}", size=9, color=CE6C, ha="left")
    a3.set_ylim(0.5, 2000); a3.set_ylabel("stability index ν"); a3.legend(loc="upper right", fontsize=8.5)
    a3.set_title("instability per revolution", color=S.FGDIM, fontsize=10); plt.setp(a3.get_xticklabels(), visible=False)
    lam = lambda nu: nu + np.sqrt(np.maximum(nu * nu - 1, 0))  # noqa: E731
    with np.errstate(divide="ignore", invalid="ignore"):
        e1 = T / np.log(lam(nu1)); e2 = np.where(nu2 > 1.0005, T / np.log(lam(nu2)), np.nan)
    a4.plot(inc, e1, color=S.WARN, lw=1.8, label="e-folding time, first mode")
    a4.plot(inc, e2, color=S.OK, lw=1.8, label="e-folding time, second mode")
    a4.plot(inc, T, color=MOONC, lw=1.4, ls="-", label="period")
    a4.axhline(C.T_SID, color=(1, 1, 1, 0.45), lw=0.8, ls="--"); a4.text(60, C.T_SID + 0.9, "sidereal month", color=S.FGDIM, fontsize=7.5, ha="left")
    a4.plot([m["inc"]] * 3, [m["efold1_d"], m["efold2_d"], R["match"]["period_mean_d"]], "o", color=CE6C, ms=7, zorder=9)
    S.label(a4, m["inc"] + 4, m["efold1_d"] - 1.6, f"{m['efold1_d']:.1f} d", size=9, color=CE6C, ha="left")
    S.label(a4, m["inc"] + 4, m["efold2_d"] + 1.4, f"{m['efold2_d']:.1f} d", size=9, color=CE6C, ha="left")
    S.label(a4, m["inc"] + 4, R["match"]["period_mean_d"] - 2.3, f"{R['match']['period_mean_d']:.2f} d", size=9, color=CE6C, ha="left")
    a4.set_ylim(0, 40); a4.set_xlim(0, 180); a4.set_xticks(range(0, 181, 30))
    a4.set_xlabel("inclination to the Moon's orbit plane  [°]"); a4.set_ylabel("days"); a4.legend(loc="upper center", fontsize=7.5, ncol=1)
    a4.set_title("instability per day", color=S.FGDIM, fontsize=10)
    V.credit(fig, extra="CR3BP family: this work (checked against the JPL three-body periodic-orbit catalogue)")
    save(fig, "07_vertical_family.png")


# ------------------------------------------------------------------ 08 flown track vs member
def moon_longitude(E, jd):
    """Continuous longitude of the Moon in its own (instantaneous) orbit plane, rad."""
    ym = E.moon_state(jd)
    r, v = ym[:, :3], ym[:, 3:]
    w = np.linalg.norm(np.cross(r, v), axis=1) / (r * r).sum(1)            # rad/s
    return np.concatenate([[0], np.cumsum(0.5 * (w[1:] + w[:-1]) * np.diff(jd) * 86400.0)])


def p08():
    E = Eph(D["jd"][0], D["jd"][-1] + 30)
    jd, syn, cj = D["jd"], A["syn"], A["cj"]
    m, c6 = R["match"]["member"], R["match"]["ce6"]
    mt = A["mem_traj"]
    fig = plt.figure(figsize=(16, 8.8))
    V.header(fig, f"{OBJ} · the flown 2026 track against the L2 vertical Lyapunov orbit of the same period",
             "pulsating rotating frame (lengths in the instantaneous Earth–Moon distance) · blue = flown track, 2025 Dec 29 – 2026 Dec 12 · "
             f"yellow = CR3BP member, period {R['match']['period_mean_d']:.2f} d")
    a1 = fig.add_axes([0.04, 0.08, 0.185, 0.80]); a2 = fig.add_axes([0.265, 0.08, 0.324, 0.80])
    x0, w, h, g = 0.652, 0.30, 0.215, 0.0775
    b1 = fig.add_axes([x0, 0.08 + 2 * (h + g), w, h]); b2 = fig.add_axes([x0, 0.08 + (h + g), w, h]); b3 = fig.add_axes([x0, 0.08, w, h])
    a1.plot(syn[:, 1], syn[:, 2], color=CE6C, lw=0.5, alpha=0.75); a1.plot(mt[:, 1], mt[:, 2], color=MEMC, lw=1.8, ls=(0, (5, 3)), zorder=8)
    a2.plot(syn[:, 0] + MU_EM, syn[:, 2], color=CE6C, lw=0.5, alpha=0.75)
    a2.plot(mt[:, 0] + MU_EM, mt[:, 2], color=MEMC, lw=1.8, ls=(0, (5, 3)), zorder=8)
    for ax, pl in ((a1, "yz"), (a2, "xz")):
        moon_deco(ax, pl); ax.set_aspect("equal"); ax.tick_params(labelsize=8); ax.set_ylim(-0.95, 0.95)
    a1.set_xlim(-0.40, 0.40); a2.set_xlim(-0.12, 1.28)
    a1.set_xlabel("y"); a1.set_ylabel("z"); a2.set_xlabel("x"); a2.set_ylabel("z")
    a1.set_title("y–z · along the Earth–Moon line", color=S.FGDIM, fontsize=10); a2.set_title("x–z · side view", color=S.FGDIM, fontsize=10)
    a2.legend(handles=[Line2D([], [], color=CE6C, lw=1.6, label="flown track, 12 revolutions"),
                       Line2D([], [], color=MEMC, lw=1.8, ls=(0, (5, 3)), label="CR3BP vertical Lyapunov member")],
              loc="lower left", fontsize=8.5)
    # passes: distance in km and in Earth-Moon distances
    tp, dx, dem = A["pass_jd"], A["pass_dx"], A["pass_dem"]
    xp = num(tp)
    b1.plot(xp, dx * dem / 1e3, "-o", color=MOONC, ms=4.5, lw=1.0, label="in km (left)")
    b1.set_ylabel("behind the Moon  [10³ km]"); b1.set_ylim(31.5, 39.5)
    bt = b1.twinx(); bt.plot(xp, dx, "-o", color=CE6C, ms=4.5, lw=1.0)
    bt.axhline(m["dmoon"], color=MEMC, lw=1.2, ls=(0, (5, 3)))
    bt.set_ylim(31.5 / 384.4, 39.5 / 384.4); bt.set_ylabel("in Earth–Moon distances", color=CE6C); bt.grid(False); bt.tick_params(labelsize=8, colors=CE6C)
    b1.set_title("distance behind the Moon at each pass: it breathes with the Earth–Moon distance", color=S.FGDIM, fontsize=9.5)
    b1.legend(handles=[Line2D([], [], color=MOONC, marker="o", ms=4.5, lw=1, label="km"),
                       Line2D([], [], color=CE6C, marker="o", ms=4.5, lw=1, label="Earth–Moon distances"),
                       Line2D([], [], color=MEMC, lw=1.2, ls=(0, (5, 3)), label="CR3BP member")], loc="upper left", fontsize=8, ncol=3)
    # intervals against the Moon's own motion
    tg = np.arange(tp[0] - 1, tp[-1] + 1, 1 / 48.0)
    lon = moon_longitude(E, tg)
    lp = np.interp(tp, tg, lon)
    step = (lp[-1] - lp[0]) / (len(tp) - 1)                     # mean lunar advance between passes
    pred = np.array([np.interp(lp[k] + step, lon, tg) - tp[k] for k in range(len(tp) - 1)])
    b2.plot(xp[1:], np.diff(tp), "-o", color=CE6C, ms=4.5, lw=1.0, label="flown")
    b2.plot(xp[1:], pred, "--s", color=MEMC, ms=3.5, lw=1.0, mfc="none",
            label=f"Moon advances {np.degrees(step):.1f}°")
    b2.set_ylabel("days between passes"); b2.set_ylim(11.8, 15.2); b2.legend(loc="upper right", fontsize=8, ncol=2)
    b2.set_title("time between passes: set by the Moon's uneven motion on its ellipse", color=S.FGDIM, fontsize=9.5)
    # Jacobi constant
    xj = num(jd)
    b3.plot(xj, cj, color=CE6C, lw=0.6, alpha=0.9)
    b3.axhline(m["C"], color=MEMC, lw=1.2, ls=(0, (5, 3)))
    b3.text(xj[-1], m["C"] + 0.004, "CR3BP member", color=MEMC, fontsize=8, ha="right")
    b3.set_ylabel("Jacobi constant"); b3.set_ylim(2.02, 2.105)
    b3.set_title("Jacobi constant of the flown track: the Sun moves it up and down every ~146 d", color=S.FGDIM, fontsize=9.5)
    for b in (b1, b2, b3):
        date_axis(b); b.set_xlim(num(jd[0])[0] - 3, num(jd[-1])[0] + 3); b.tick_params(labelsize=8)
    V.credit(fig)
    save(fig, "08_ce6_vs_cr3bp.png")
    return dict(interval_pred_rms_d=float(np.sqrt(np.mean((pred - np.diff(tp)) ** 2))), lunar_step_deg=float(np.degrees(step)))


# ------------------------------------------------------------------ 09 instability and control
def p09():
    E = Eph(D["jd"][0], D["jd"][-1] + 120, amr=float(D["amr"]))
    jd, y = D["jd"], D["y"]
    mono, k = A["mono"], A["apex_idx"]
    m = R["match"]["member"]
    fig, axs = plt.subplots(2, 2, figsize=(16, 9.9))
    fig.subplots_adjust(left=0.06, right=0.978, top=0.875, bottom=0.075, hspace=0.33, wspace=0.17)
    V.header(fig, f"{OBJ} · why the orbit needs constant station-keeping",
             "full ephemeris model (Earth, Moon, Sun, solar radiation pressure) along the flown 2026 track · "
             "burns are the ≥ 0.1 m/s reconstruction from astrometry, not measured burns")
    # (a) multipliers
    ax = axs[0, 0]
    xm = num(mono[:, 0])
    ax.semilogy(xm, mono[:, 2], "o", color=S.WARN, ms=5, label="first unstable mode")
    ax.semilogy(xm, mono[:, 3], "o", color=S.OK, ms=5, label="second unstable mode")
    ax.axhline(m["lam1"], color=S.WARN, lw=1.0, ls=(0, (5, 3))); ax.axhline(m["lam2"], color=S.OK, lw=1.0, ls=(0, (5, 3)))
    ax.text(xm[-1] + 28, m["lam1"] * 1.12, f"CR3BP {m['lam1']:.0f}", color=S.WARN, fontsize=8.5, ha="right")
    ax.text(xm[-1] + 28, m["lam2"] * 1.12, f"CR3BP {m['lam2']:.1f}", color=S.OK, fontsize=8.5, ha="right")
    ax.set_ylim(5, 2000); ax.set_ylabel("growth factor per revolution"); date_axis(ax)
    ax.set_xlim(num(jd[0])[0] - 3, num(jd[-1])[0] + 3); ax.legend(loc="center right", fontsize=8.5)
    ax.set_title("error growth over one revolution, started at each northern or southern apex", color=S.FGDIM, fontsize=10)
    # (b) leave it alone: ballistic runs from the flown track, distance from the burn-free reference
    ax = axs[0, 1]
    rj, ry = A["ref_jd"], A["ref_y"]
    cmap = plt.get_cmap("turbo"); nrm = plt.Normalize(jd[0], jd[-1])
    for i in k:
        if jd[i] > rj[-1] - 45:
            continue
        te = np.arange(jd[i], min(jd[i] + 60, rj[-1]), 0.25)
        sol = E.flow(y[i], jd[i], te[-1] + 1e-6, t_eval=te)
        ref = np.array([np.interp(te, rj, ry[:, j]) for j in range(3)]).T
        dd = np.linalg.norm(sol.y[:3].T - ref, axis=1)
        ax.semilogy(te - jd[i], dd, color=cmap(nrm(jd[i])), lw=0.9, alpha=0.9)
    tt = np.linspace(0, 45, 10)
    ax.semilogy(tt, 60 * np.exp(tt / m["efold1_d"]), color="w", lw=1.4, ls=(0, (5, 3)))
    ax.text(27, 60 * np.exp(27 / m["efold1_d"]) * 2.2, f"e-folding {m['efold1_d']:.1f} d", color="w", fontsize=9, ha="right")
    ax.axhline(35.5e3, color=MOONC, lw=0.8, ls=":"); ax.text(59, 35.5e3 * 1.25, "pass distance behind the Moon", color=MOONC, fontsize=8, ha="right")
    ax.set_xlim(0, 60); ax.set_ylim(5, 2e6); ax.set_xlabel("days after the last burn"); ax.set_ylabel("distance from the natural orbit  [km]")
    ax.set_title("with no further burns: each coloured line starts from the flown track at one apex", color=S.FGDIM, fontsize=10)
    # (c) station-keeping cost
    ax = axs[1, 0]
    G = R["sk"]["grid"]
    for cad, col, mk in ((3.4, S.OK, "s"), (6.7, CE6C, "o"), (13.4, S.WARN, "D")):
        g = [r for r in G if abs(r["cad_days"] - cad) < 0.3 and r["sig_a_mms"] == 7.0 and r["dv_per_year_median"] is not None]
        ax.loglog([r["sig_v_mms"] for r in g], [r["dv_per_year_median"] for r in g], "-" + mk, color=col, ms=6, lw=1.4,
                  label=f"burn every {cad:.1f} d")
    yr = (D["jd"][-1] - D["jd"][0]) / 365.25
    dv_ce6 = float(np.linalg.norm(D["dv"][D["active"]], axis=1).sum()) / yr          # dv is stored in m/s
    ax.axhline(dv_ce6, color=MEMC, lw=1.4, ls=(0, (5, 3)))
    ax.text(125, dv_ce6 * 0.74, f"CE6 reconstruction: {dv_ce6:.1f} m/s per year, {int(D['active'].sum())} burns", color=MEMC, fontsize=9, ha="right")
    ax.set_xlabel("velocity knowledge at each burn, 1σ per axis  [mm/s]   (position 0.1 – 30 km)")
    ax.set_ylabel("station-keeping Δv  [m/s per year]"); ax.set_xlim(0.8, 130); ax.set_ylim(0.8, 300)
    ax.legend(loc="upper left", fontsize=8.5)
    ax.text(125, 1.0, "one burn per revolution (26.8 d) does not hold the orbit", color=S.FGDIM, fontsize=8.5, ha="right")
    ax.set_title("simulated cost against navigation error and burn cadence", color=S.FGDIM, fontsize=10)
    # (d) fate
    ax = axs[1, 1]
    why, tf = A["fate_why"], A["fate_t"]
    tg = np.linspace(0, R["fate"]["span_days"], 400)
    n = len(why)
    for w, col, lab in (("escape", S.WARN, "escaped to solar orbit"), ("earth", CE6C, "re-entered at Earth"), ("moon", MOONC, "hit the Moon")):
        ax.plot(tg / 365.25, [100.0 * ((why == w) & (tf <= t)).sum() / n for t in tg], color=col, lw=1.8, label=lab)
    ax.plot(tg / 365.25, [100.0 * ((why != "bound") & (tf <= t)).sum() / n for t in tg], color="w", lw=1.0, ls=(0, (5, 3)), label="all three")
    ax.set_xlabel("years after 2026 Nov 24 with no control"); ax.set_ylabel("share of 400 clones  [%]")
    ax.set_xlim(0, R["fate"]["span_days"] / 365.25); ax.set_ylim(0, 60); ax.legend(loc="upper left", fontsize=8.5)
    ax.set_title("long-term fate of the November 2026 orbit if station-keeping stopped", color=S.FGDIM, fontsize=10)
    V.credit(fig)
    save(fig, "09_instability_control.png")


if __name__ == "__main__":
    want = sys.argv[1:] or ["07", "08", "09"]
    extra = {}
    if "07" in want:
        p07()
    if "08" in want:
        extra = p08()
    if "09" in want:
        p09()
    if extra:
        R.setdefault("plots", {}).update(extra)
        json.dump(R, open(V.DATA / "dyn_ce6.json", "w"), indent=1, default=float)
        print(extra)
