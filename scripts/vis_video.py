#!/usr/bin/env python
"""Video: the Chang'e 6 orbiter on its figure-8 in the Earth-Moon rotating frame, 2026, with
the burn history of dv_solve.py.

    python scripts/vis_video.py                  # -> plots/CE6_figure8_2026.mp4  (1920x1080, 30 fps)
    python scripts/vis_video.py --frames 0 600 1500 --keep     # still frames only, for checking

Scene (rotating frame: x Earth -> Moon, z = lunar orbit normal, unit = instantaneous Earth-Moon
distance, Earth at the origin and the Moon at x = 1):
  Earth, Moon   textured spheres lit from the true Sun direction (DE440s).  Earth turns at its
                true rate, so at ~4 h of orbit time per frame its texture is averaged over the
                rotation during the frame; the Moon keeps its near side to the Earth (librations
                ignored).  Both are drawn at true size unless that is under a few pixels.
  stars         a random field fixed in inertial space: its drift shows the frame turning
  track         dim = the path so far, green = multi-day observed arcs, white = the last 20 days
  burns         orange diamonds where dv_solve.py puts a burn, and the same burns on the timeline
"""
import argparse, json, multiprocessing as mp, shutil, subprocess, sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import vis_common as V  # noqa: E402

W, H, FPS = 1920, 1080, 30
FOV = 30.0
F = (H / 2) / np.tan(np.radians(FOV / 2))
CX, CY = W / 2, H * 0.575
T_INTRO, T_MAIN, T_OUTRO = 2.0, 72.0, 5.0
TRAIL_D = 20.0
R_E, R_M = 6378.137, 1737.4
MIN_PX = dict(earth=26.0, moon=14.0)
CAPTIONS = [(0.5, 7.0, "Earth–Moon rotating frame: Earth and Moon stay put, the Sun and the stars turn"),
            (9.5, 19.0, "along the Earth–Moon line, from behind the Moon: the figure-8"),
            (24.0, 31.0, "side view: the path wraps round the far side of the Moon"),
            (37.0, 43.5, "from above the lunar orbit plane"),
            (49.5, 58.5, "close-up from the Earth side: one lunar pass"),
            (71.5, 77.0, "2026: 25 lunar passes on the same figure-8")]
SLOW, SLOW_AT, SLOW_W = 7.0, 54.0, 1.7          # close-up: orbit time runs SLOW x slower around s = SLOW_AT (width, s)
TEX = Path.home() / "sda/satobserver/app/assets"
# camera keyframes: seconds into the main part, azimuth and elevation of the camera as seen from
# the target (deg; azimuth from +x towards +y), distance, target x
KEYS = np.array([
    #  t     az    el    D    tx
    [0.0,  -55,   26,  4.9, 0.60],      # oblique, from beyond the Moon
    [9.0,   -5,    7,  4.5, 0.80],      # along the Earth-Moon line from behind the Moon: the figure-8
    [17.0,   5,    5,  4.5, 0.80],
    [25.0,  90,    4,  4.7, 0.60],      # side view: the arc that wraps the far side
    [30.0, 100,    6,  4.7, 0.60],
    [38.0, 150,   72,  4.4, 0.70],      # from above: the loop in the lunar orbit plane
    [42.0, 165,   70,  4.4, 0.70],
    [50.0, 166,   11,  0.50, 1.035],    # close to the Moon, from the Earth side: one pass in slow motion
    [58.0, 204,   13,  0.52, 1.035],
    [65.0, 290,   22,  4.8, 0.65],      # pull back
    [72.0, 352,    8,  4.5, 0.80],      # ... and end on the figure-8 again
    [77.0, 368,    7,  4.4, 0.80],      # outro (time stopped): the whole year
])


# ---------------------------------------------------------------- scene data (built once)
def build_scene(tag):
    from scipy.interpolate import PchipInterpolator
    from jplephem.spk import SPK
    D = np.load(V.DATA / f"year_traj{tag}.npz")
    S = json.load(open(V.DATA / f"year_summary{tag}.json"))
    keep = np.concatenate([np.diff(D["jd"]) > 0, [True]])          # one sample per time (the outgoing one)
    jd, y, ym, rot, kind = D["jd"][keep], D["y"][keep], D["ym"][keep], D["rot"][keep], D["kind"][keep]
    n_i, n_m, n_o = int(T_INTRO * FPS), int(T_MAIN * FPS), int(T_OUTRO * FPS)
    s_m = np.linspace(0, T_MAIN, n_m)
    tp = np.array([p["jd"] for p in S["passes_final"]])

    def warp(c):                            # orbit time against video seconds, slow around s = c
        rate = 1 - (1 - 1 / SLOW) * np.exp(-0.5 * ((s_m - c) / SLOW_W) ** 2)
        cum = np.concatenate([[0], np.cumsum(0.5 * (rate[1:] + rate[:-1]))])
        return jd[0] + (jd[-1] - jd[0]) * cum / cum[-1]
    from scipy.optimize import brentq
    t_p = tp[np.argmin(abs(tp - np.interp(SLOW_AT, s_m, warp(SLOW_AT))))]      # the lunar pass nearest to the close-up
    c = brentq(lambda c_: np.interp(c_, s_m, warp(c_)) - t_p, SLOW_AT - 5, SLOW_AT + 5)
    t_m = warp(c)
    tf = np.concatenate([np.full(n_i, jd[0]), t_m, np.full(n_o, jd[-1])])
    sec = np.concatenate([np.zeros(n_i), s_m, T_MAIN + np.arange(1, n_o + 1) / FPS])
    cam = PchipInterpolator(KEYS[:, 0], KEYS[:, 1:])(sec)
    # per-frame geometry
    ymf = V.moon_state(tf)
    rm, vm = ymf[:, :3], ymf[:, 3:]
    dm = np.linalg.norm(rm, axis=1)
    xh = rm / dm[:, None]; zh = np.cross(rm, vm); zh /= np.linalg.norm(zh, axis=1)[:, None]; yh = np.cross(zh, xh)
    R = np.stack([xh, yh, zh], 1)                                  # rows = rotating axes in ICRF
    k = SPK.open(str(Path.home() / "JPLDE/de440s.bsp"))
    sun = (k[0, 10].compute(tf) - k[0, 3].compute(tf) - k[3, 399].compute(tf)).T
    sun_rot = np.einsum("nij,nj->ni", R, sun / np.linalg.norm(sun, axis=1)[:, None])
    pos = np.column_stack([np.interp(tf, jd, rot[:, c]) for c in range(3)])
    yf = np.column_stack([np.interp(tf, jd, y[:, c]) for c in range(3)])
    gmst = np.radians((280.46061837 + 360.98564736629 * (tf - 69.2 / 86400 - 2451545.0)) % 360)
    spin = np.gradient(tf) * 360.98564736629                       # Earth rotation per frame, deg
    slow = (np.gradient(tf) > 0) & (np.gradient(tf) < 0.45 * (jd[-1] - jd[0]) / n_m)
    burns = [b for br in S["bridges"] for b in br["impulses"] if b["mag_ms"] > 0]
    for b in burns:
        b["p"] = np.array([np.interp(b["jd"], jd, rot[:, c]) for c in range(3)])
    rng = np.random.default_rng(7)
    st = rng.normal(size=(6000, 3)); st /= np.linalg.norm(st, axis=1)[:, None]
    return dict(jd=jd, rot=rot, kind=kind, tf=tf, sec=sec, cam=cam, R=R, dm=dm, sun=sun_rot, pos=pos,
                dE=np.linalg.norm(yf, axis=1), dM=np.linalg.norm(yf - rm, axis=1), gmst=gmst, spin=spin,
                burns=burns, S=S, stars=st, slow=slow, star_mag=rng.power(0.35, 6000), n=tf.size, n_i=n_i, n_m=n_m)


# ---------------------------------------------------------------- renderer (one per process)
class Renderer:
    def __init__(self, sc):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.collections import LineCollection
        from PIL import Image
        self.plt, self.sc = plt, sc
        S = self.S = V.style()
        plt.rcParams["axes.grid"] = False
        self.fig = plt.figure(figsize=(W / 100, H / 100), dpi=100)
        ax = self.ax = self.fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
        self.fig.patch.set_facecolor("#04060a"); ax.set_facecolor("#04060a")

        def tex(name, w):
            return np.asarray(Image.open(TEX / name).convert("RGB").resize((w, w // 2), Image.LANCZOS), float) / 255
        self.tex_e, self.tex_n, self.tex_m = tex("earth_day.jpg", 1440), tex("earth_night.jpg", 1440), tex("moon_1024.jpg", 1024)
        self._blur = {}
        self.stars = ax.scatter([], [], s=[], c="w", lw=0, zorder=0)
        # reference geometry in the lunar orbit plane
        th = np.linspace(0, 2 * np.pi, 241)
        self.ref3d = [np.column_stack([r * np.cos(th), r * np.sin(th), 0 * th]) for r in (0.5, 1.0, 1.5)] + \
                     [np.array([[0, 0, 0], [1.5 * np.cos(a), 1.5 * np.sin(a), 0]]) for a in np.radians(np.arange(0, 360, 30))]
        self.ref = LineCollection([], colors=[(1, 1, 1, 0.07)] * 3 + [(1, 1, 1, 0.045)] * 12, lw=0.8, zorder=0.5)
        ax.add_collection(self.ref)
        self.eml, = ax.plot([], [], color=(1, 1, 1, 0.22), lw=0.9, zorder=0.6)
        self.lpt = ax.scatter([], [], marker="+", s=90, lw=1.5, color=S.WARN, zorder=6.5, alpha=0.85)
        self.lpt_txt = [ax.text(0, 0, n, color=S.WARN, fontsize=9, ha="center", va="top", path_effects=[S.HALO], zorder=6.5)
                        for n in ("L1", "L2")]
        self.ghost = [LineCollection([], zorder=z) for z in (1, 3, 5)]
        self.trail = [LineCollection([], zorder=z + 0.2, capstyle="round") for z in (1, 3, 5)]
        for c in self.ghost + self.trail:
            ax.add_collection(c)
        blank = np.zeros((4, 4, 4))
        self.img = {b: ax.imshow(blank, extent=(0, 1, 0, 1), interpolation="bilinear", zorder=2) for b in ("earth", "moon")}
        ax.set_xlim(0, W); ax.set_ylim(0, H)
        self.lab = {b: ax.text(0, 0, b.capitalize(), color=c, fontsize=10, ha="center", va="top", path_effects=[S.HALO], zorder=7)
                    for b, c in (("earth", S.ACCENT), ("moon", "#cfd6dd"))}
        self.sun_ar = [ax.annotate("", xy=(0, 0), xytext=(0, 0), zorder=7,
                                   arrowprops=dict(arrowstyle="-|>", color=S.SUN, lw=1.6, mutation_scale=14)) for _ in range(2)]
        self.sun_txt = ax.text(0, 0, "Sun", color=S.SUN, fontsize=9.5, ha="center", va="center", path_effects=[S.HALO], zorder=7)
        self.glow = ax.scatter([0], [0], s=[520], color=[(1, 0.95, 0.75, 0.16)], lw=0, zorder=5.6)
        self.head = ax.scatter([0], [0], s=[70], color="w", edgecolor="#04060a", lw=0.8, zorder=5.8)
        self.head_txt = ax.text(0, 0, "Chang'e 6", color="w", fontsize=9.5, ha="left", va="bottom", path_effects=[S.HALO], zorder=7)
        nb = len(sc["burns"])
        self.bmark = ax.scatter(np.zeros(nb), np.zeros(nb), marker="D", s=46, color=S.WARN, edgecolor="#04060a", lw=0.7, zorder=6)
        self.bring = ax.scatter(np.zeros(nb), np.zeros(nb), s=1, facecolor="none", edgecolor=S.WARN, lw=1.8, zorder=6)
        self.btxt = [ax.text(0, 0, "", color=S.WARN, fontsize=10.5, ha="left", va="center", path_effects=[S.HALO], zorder=7)
                     for _ in range(nb)]
        self.pass_txt = ax.text(0, 0, "", color=S.SUN, fontsize=10, ha="center", va="top", path_effects=[S.HALO], zorder=7)
        # ---- fixed text
        t = self.fig.text
        t(0.018, 0.955, "Chang'e 6 orbiter (2024-083A)", color="#e8eaed", fontsize=17, fontweight="bold", va="center")
        t(0.018, 0.922, "Earth–Moon rotating frame · figure-8 behind the Moon", color=S.FGDIM, fontsize=11.5, va="center")
        self.date = t(0.982, 0.955, "", color="#e8eaed", fontsize=19, fontweight="bold", va="center", ha="right")
        self.cap = t(0.5, 0.252, "", color="#e8eaed", fontsize=13, va="center", ha="center", visible=False)
        self.slow_txt = t(0.982, 0.80, "slow motion", color=S.SUN, fontsize=11, va="center", ha="right", visible=False)
        self.hud = t(0.982, 0.915, "", color=S.FGDIM, fontsize=11, va="top", ha="right", linespacing=1.45)
        t(0.018, 0.212, "white = last 20 d   ·   green = observed arcs   ·   dim = path so far   ·   ◆ burn",
          color=S.FGDIM, fontsize=9.5, va="center")
        t(0.982, 0.212, "Earth and Moon enlarged in wide views", color=(0.6, 0.64, 0.68, 0.7), fontsize=8.5, va="center", ha="right")
        t(0.982, 0.016, "Illustration: Mickey", color=S.FG, fontsize=9.5, va="center", ha="right")
        self._timeline()

    # ---- dv timeline
    def _timeline(self):
        import matplotlib.dates as md
        sc, S = self.sc, self.S
        ax = self.tl = self.fig.add_axes([0.052, 0.058, 0.905, 0.125])
        ax.set_facecolor((0.03, 0.04, 0.055, 0.88))
        n2 = lambda j: md.date2num(V.tt(j).utc.datetime)  # noqa: E731
        self.n2 = n2
        for w in sc["S"]["windows"]:
            ax.axvspan(n2(w["obs0"]) - 0.5, n2(w["obs1"]) + 0.5, color=(0.48, 0.85, 0.48, 0.30), lw=0)
        for p in sc["S"]["passes_final"]:
            ax.plot([n2(p["jd"])] * 2, [0, 0.07], color=(1, 0.84, 0.31, 0.6), lw=1.0, transform=ax.get_xaxis_transform())
        top = max([b["mag_ms"] for b in sc["burns"]] + [0.1]) * 1.7
        self.bars = [ax.bar(n2(b["jd"]), b["mag_ms"], width=2.0, color=S.WARN, zorder=3, visible=False)[0] for b in sc["burns"]]
        self.bar_txt = [ax.text(n2(b["jd"]), b["mag_ms"] + top * 0.04, f"{b['mag_ms']:.2f}", color=S.WARN, fontsize=7.5, ha="center",
                                va="bottom", visible=False) for b in sc["burns"]]
        self.cursor = ax.axvline(n2(sc["tf"][0]), color="w", lw=1.2, zorder=4)
        ax.set_xlim(n2(sc["jd"][0]) - 2, n2(sc["jd"][-1]) + 2); ax.set_ylim(0, top)
        ax.xaxis.set_major_locator(md.MonthLocator()); ax.xaxis.set_major_formatter(md.DateFormatter("%b"))
        ax.tick_params(labelsize=9, colors=S.FGDIM, length=3)
        ax.set_ylabel("burn Δv  [m/s]", fontsize=9, color=S.FGDIM)
        ax.grid(True, axis="y", color=(1, 1, 1, 0.07))
        for s in ax.spines.values():
            s.set_edgecolor("#2a323c")
        self.tl_txt = ax.text(0.008, 0.90, "", transform=ax.transAxes, color=S.FG, fontsize=10, va="top")
        ax.text(0.992, 0.90, "green = observing windows · yellow ticks = lunar passes", transform=ax.transAxes, color=S.FGDIM,
                fontsize=8.5, va="top", ha="right")

    # ---- camera
    def camera(self, i):
        az, el, D, tx = self.sc["cam"][i]
        az, el = np.radians(az), np.radians(el)
        T = np.array([tx, 0, 0.0])
        C = T + D * np.array([np.cos(el) * np.cos(az), np.cos(el) * np.sin(az), np.sin(el)])
        f = (T - C) / np.linalg.norm(T - C)
        r = np.cross(f, [0, 0, 1.0]); r /= np.linalg.norm(r)
        return C, r, np.cross(r, f), f

    def project(self, P, cam):
        C, r, u, f = cam
        q = np.atleast_2d(P) - C
        z = q @ f
        zz = np.where(z > 0.03, z, np.nan)
        return np.column_stack([CX + F * (q @ r) / zz, CY + F * (q @ u) / zz]), z

    def sprite(self, tex, rpx, cam, B, sun, night=None, ambient=0.035):
        _, r, u, f = cam
        n = int(2 * np.ceil(rpx) + 3); c = (n - 1) / 2
        jj, ii = np.meshgrid(np.arange(n), np.arange(n))
        a, b = (jj - c) / rpx, (c - ii) / rpx
        rho = np.sqrt(a * a + b * b)
        w = np.sqrt(np.clip(1 - rho * rho, 0, 1))
        nrm = a[..., None] * r + b[..., None] * u - w[..., None] * f
        nb = nrm @ B.T
        lon, lat = np.arctan2(nb[..., 1], nb[..., 0]), np.arcsin(np.clip(nb[..., 2], -1, 1))
        ht, wt = tex.shape[:2]
        tx = ((lon + np.pi) / (2 * np.pi) * wt).astype(int) % wt
        ty = np.clip(((np.pi / 2 - lat) / np.pi * ht).astype(int), 0, ht - 1)
        mu = nrm @ sun
        day = np.clip((mu + 0.08) / 0.20, 0, 1); day = day * day * (3 - 2 * day)
        lum = ambient + day * (0.30 + 0.95 * np.clip(mu, 0, 1) ** 0.75)
        rgb = tex[ty, tx] * lum[..., None]
        if night is not None:
            rgb += night[ty, tx] * ((1 - day) * 0.35)[..., None]
        out = np.zeros((n, n, 4)); out[..., :3] = np.clip(rgb, 0, 1)
        out[..., 3] = np.clip((1 - rho) * rpx + 0.5, 0, 1)
        return out, n / 2

    def earth_tex(self, spin_deg):
        """Day and night textures averaged over the Earth's rotation during one frame."""
        k = int(round(spin_deg / 360 * self.tex_e.shape[1]))
        if k < 2:
            return self.tex_e, self.tex_n
        if k not in self._blur:
            def box(t):
                c = np.cumsum(np.concatenate([t[:, -k:], t, t[:, :k]], 1), 1)
                return ((c[:, k:] - c[:, :-k]) / k)[:, k // 2: k // 2 + t.shape[1]]
            self._blur = {k: (box(self.tex_e), box(self.tex_n))}
        return self._blur[k]

    # ---- one frame
    def draw(self, i, path):
        sc, S = self.sc, self.S
        cam = self.camera(i)
        t, p, sun = sc["tf"][i], sc["pos"][i], sc["sun"][i]
        # stars
        C, r, u, f = cam
        srot = sc["stars"] @ sc["R"][i].T
        zc = srot @ f
        m = zc > 0.2
        xy = np.column_stack([CX + F * (srot[m] @ r) / zc[m], CY + F * (srot[m] @ u) / zc[m]])
        self.stars.set_offsets(xy); self.stars.set_sizes(0.6 + 5.0 * sc["star_mag"][m] ** 3)
        self.stars.set_alpha(0.55)
        # reference geometry
        self.ref.set_segments([self.project(g, cam)[0] for g in self.ref3d])
        e2, _ = self.project(np.array([[0, 0, 0], [1.1678, 0, 0]]), cam)
        self.eml.set_data(e2[:, 0], e2[:, 1])
        l2, _ = self.project(np.array([[0.8491, 0, 0], [1.1678, 0, 0]]), cam)
        self.lpt.set_offsets(l2)
        apart = np.all(np.isfinite(l2)) and np.hypot(*(l2[1] - l2[0])) > 110
        for tx, q in zip(self.lpt_txt, l2):
            tx.set_visible(bool(apart)); tx.set_position((q[0], q[1] - 10) if apart else (-100, -100))
        self.lpt.set_alpha(0.85 if apart else 0.0)
        # bodies
        pe, ze = self.project([0, 0, 0], cam); pm, zm = self.project([1, 0, 0], cam)
        depth = dict(earth=ze[0], moon=zm[0])
        far, near = (("earth", "moon") if ze[0] > zm[0] else ("moon", "earth"))
        Rz = lambda a: np.array([[np.cos(a), np.sin(a), 0], [-np.sin(a), np.cos(a), 0], [0, 0, 1]])  # noqa: E731
        te, tn = self.earth_tex(sc["spin"][i])
        spec = dict(earth=(te, R_E / sc["dm"][i], pe[0], Rz(sc["gmst"][i]) @ sc["R"][i].T, tn),
                    moon=(self.tex_m, R_M / sc["dm"][i], pm[0], np.diag([-1.0, -1.0, 1.0]), None))
        rpx = {}
        for b, (tex, rad, c2, B, night) in spec.items():
            rpx[b] = max(F * rad / depth[b], MIN_PX[b]) if depth[b] > 0.05 else 0
            vis = depth[b] > 0.05 and np.all(np.isfinite(c2))
            self.img[b].set_visible(vis); self.lab[b].set_visible(vis)
            if vis:
                im, half = self.sprite(tex, rpx[b], cam, B, sun, night, ambient=0.05 if b == "moon" else 0.03)
                self.img[b].set_data(im); self.img[b].set_extent((c2[0] - half, c2[0] + half, c2[1] - half, c2[1] + half))
                self.img[b].set_zorder(2 if b == far else 4)
                self.lab[b].set_position((c2[0], c2[1] - rpx[b] - 6))
        self.ax.set_xlim(0, W); self.ax.set_ylim(0, H)
        # Sun arrows: from each body's limb towards the Sun
        tips = []
        for arrow, b, c3, rad in ((self.sun_ar[0], "earth", np.zeros(3), 0.0), (self.sun_ar[1], "moon", np.array([1.0, 0, 0]), 0.0)):
            L0 = rpx[b] / F * depth[b] * 1.35 if depth[b] > 0.05 else 0.05     # start just outside the drawn disc
            L1 = L0 + (0.17 if b == "earth" else 0.085) * min(1.0, depth[b] / 2.2 + 0.25)
            a2, za = self.project(np.array([c3 + L0 * sun, c3 + L1 * sun]), cam)
            ok = depth[b] > 0.05 and np.all(np.isfinite(a2)) and np.hypot(*(a2[1] - a2[0])) > 14
            arrow.set_visible(bool(ok))
            if ok:
                arrow.xy = a2[1]; arrow.set_position(a2[0]); tips.append(a2[1] + 16 * (a2[1] - a2[0]) / np.hypot(*(a2[1] - a2[0])))
        self.sun_txt.set_visible(bool(tips))
        if tips:
            self.sun_txt.set_position(tips[0])
        # track
        k = int(np.searchsorted(sc["jd"], t, side="right"))
        P = np.vstack([sc["rot"][:k], p]); tt_ = np.concatenate([sc["jd"][:k], [t]]); kd = np.concatenate([sc["kind"][:k], [1]])
        xy, z = self.project(P, cam)
        seg = np.stack([xy[:-1], xy[1:]], 1)
        zmid = 0.5 * (z[:-1] + z[1:])
        ok = np.all(np.isfinite(seg.reshape(len(seg), -1)), 1)
        layer = (zmid < max(ze[0], zm[0])).astype(int) + (zmid < min(ze[0], zm[0])).astype(int)   # 0 far, 1 between, 2 near
        obs = kd[:-1] == 0
        age = t - tt_[1:]
        recent = age < TRAIL_D
        out = float(np.clip((sc["sec"][i] - T_MAIN + 1.0) / 2.5, 0, 1))          # outro: the whole year lights up
        gcol = np.where(obs[:, None], [0.48, 0.85, 0.48, 0.95], [0.31, 0.76, 0.97, 0.40 + 0.40 * out])
        glw = np.where(obs, 2.1, 1.0 + 0.3 * out)
        a_tr = np.clip(1 - age / TRAIL_D, 0, 1) ** 1.3
        tcol = np.column_stack([np.ones(len(seg)), 0.97 * np.ones(len(seg)), 0.86 * np.ones(len(seg)), 0.12 + 0.88 * a_tr])
        for L in range(3):
            mg = ok & (layer == L)
            self.ghost[L].set_segments(seg[mg]); self.ghost[L].set_color(gcol[mg]); self.ghost[L].set_linewidth(glw[mg])
            mt = mg & recent
            self.trail[L].set_segments(seg[mt]); self.trail[L].set_color(tcol[mt]); self.trail[L].set_linewidth(1.0 + 1.8 * a_tr[mt])
        h2, zh = self.project(p, cam)
        hv = bool(np.all(np.isfinite(h2)))
        for a_ in (self.glow, self.head, self.head_txt):
            a_.set_visible(hv)
        if hv:
            self.glow.set_offsets(h2); self.head.set_offsets(h2)
            self.head_txt.set_position((h2[0, 0] + 11, h2[0, 1] + 9))
        # burns
        if sc["burns"]:
            bp, bz = self.project(np.array([b["p"] for b in sc["burns"]]), cam)
            dt = np.array([t - b["jd"] for b in sc["burns"]])
            done = (dt >= 0) & np.isfinite(bp[:, 0])
            self.bmark.set_offsets(np.where(done[:, None], bp, -100))
            fl = np.clip(dt / 7.0, 0, 1)
            self.bring.set_offsets(np.where((done & (dt < 7))[:, None], bp, -100))
            self.bring.set_sizes(200 + 3200 * fl); self.bring.set_alpha(None)
            self.bring.set_edgecolors([(1, 0.72, 0.31, float(1 - x)) for x in fl])
            for b, tx, q, d_, dn, bar, btx in zip(sc["burns"], self.btxt, bp, dt, done, self.bars, self.bar_txt):
                show = bool(dn and d_ < 16)
                tx.set_visible(show)
                if show:
                    tx.set_text(f"burn {b['mag_ms']:.2f} m/s"); tx.set_position((q[0] + 14, q[1] - 16))
                    tx.set_alpha(float(np.clip((16 - d_) / 4, 0, 1)))
                bar.set_visible(bool(d_ >= 0)); btx.set_visible(bool(d_ >= 0))
            tot = sum(b["mag_ms"] for b, d_ in zip(sc["burns"], dt) if d_ >= 0)
            self.tl_txt.set_text(f"Δv history · burns ≥ {sc['S'].get('fit', {}).get('dv_min_ms', 1):g} m/s · {int((dt >= 0).sum())} of "
                                 f"{len(dt)} burns · Σ {tot:.2f} m/s")
        # lunar pass label
        ps = sc["S"]["passes_final"]
        near_p = [(abs(t - q["jd"]), n, q) for n, q in enumerate(ps)]
        dp, n, q = min(near_p)
        show = dp < 1.6 and depth["moon"] > 0.05
        self.pass_txt.set_visible(bool(show))
        if show:
            self.pass_txt.set_text(f"lunar pass {n + 1}/{len(ps)} · {q['d_km']/1e3:.1f}k km behind the Moon")
            self.pass_txt.set_position((pm[0, 0], pm[0, 1] - rpx["moon"] - 44))
            self.pass_txt.set_alpha(float(np.clip((1.6 - dp) / 0.5, 0, 1)))
        # text
        self.date.set_text(V.utc_str(t, "%Y-%m-%d") + " UTC")
        self.slow_txt.set_visible(bool(sc["slow"][i]))
        lit = "full" if sun[0] < -0.94 else "new" if sun[0] > 0.94 else ""
        self.hud.set_text(f"Moon  {sc['dM'][i]/1e3:6.0f}k km\nEarth {sc['dE'][i]/1e3:6.0f}k km\nz  {p[2]:+.2f} Earth–Moon dist"
                          + (f"\n{lit} Moon" if lit else "\n"))
        self.cursor.set_xdata([self.n2(t)] * 2)
        sec = sc["sec"][i] if i >= sc["n_i"] else 0.6
        cap = [(a, b, txt) for a, b, txt in CAPTIONS if a <= sec <= b]
        self.cap.set_visible(bool(cap))
        if cap:
            a, b, txt = cap[0]
            self.cap.set_text(txt); self.cap.set_alpha(float(np.clip(min(sec - a, b - sec) / 0.6, 0, 1)))
        self.fig.savefig(path, dpi=100, facecolor=self.fig.get_facecolor())


_R = None


def _init(sc):
    global _R
    _R = Renderer(sc)


def _frame(job):
    i, path = job
    _R.draw(i, path)
    return i


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="_dv0.1", help="dv_solve.py solution to show: plots/data/year_traj<tag>.npz")
    ap.add_argument("--frames", type=int, nargs="*", help="render only these frame numbers (kept as PNG)")
    ap.add_argument("--procs", type=int, default=8)
    ap.add_argument("--keep", action="store_true", help="keep the PNG frames")
    ap.add_argument("--out", default=str(V.PLOTS / "CE6_figure8_2026.mp4"))
    ap.add_argument("--work", default=str(V.PLOTS / "_frames"))
    a = ap.parse_args()
    sc = build_scene(a.tag)
    work = Path(a.work); work.mkdir(parents=True, exist_ok=True)
    frames = a.frames if a.frames else list(range(sc["n"]))
    jobs = [(i, str(work / f"f{i:05d}.png")) for i in frames]
    print(f"{sc['n']} frames in the video ({sc['n']/FPS:.0f} s), rendering {len(jobs)}; {len(sc['burns'])} burns", flush=True)
    with mp.get_context("spawn").Pool(min(a.procs, len(jobs)), initializer=_init, initargs=(sc,)) as pool:
        for n, _ in enumerate(pool.imap_unordered(_frame, jobs, chunksize=4)):
            if n % 300 == 0:
                print(f"  {n}/{len(jobs)}", flush=True)
    if a.frames:
        print("frames in", work); return
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", str(FPS), "-i", str(work / "f%05d.png"),
                    "-c:v", "libx264", "-preset", "slow", "-crf", "17", "-pix_fmt", "yuv420p", "-movflags", "+faststart", a.out],
                   check=True)
    print("wrote", a.out)
    if not a.keep:
        shutil.rmtree(work)


if __name__ == "__main__":
    main()
