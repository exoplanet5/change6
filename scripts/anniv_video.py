#!/usr/bin/env python
"""Anniversary video: the Chang'e 6 orbiter's year on the figure-8, 2025 Dec 12 -> 2026 Dec 12.

    python scripts/anniv_video.py                   # 4K: plots/CE6_anniversary_2026_4K.mp4 (English subtitles) and
                                                    #     CE6_anniversary_2026_en-zh_4K.mp4 (English + Chinese), 3840x2160,
                                                    #     30 fps, with music; plus 1920x1080 copies without "_4K"
    python scripts/anniv_video.py --res 1080 --langs en       # 1920x1080 only, English only
    python scripts/anniv_video.py --frames 300 2400 # still frames only (PNG in plots/_anniv_frames, one per language)
    python scripts/anniv_video.py --sheet 12        # contact sheet of 12 evenly spaced frames, for checking

Rendering.  The layout is in 1920 x 1080 units and drawn at --res / 1080 times the dpi, so text, lines and markers
scale together; Earth and Moon sprites are computed at the output resolution (Earth 8k texture, Moon 4096 px from
~/ciscluar/cislunar-eye).  Each frame is drawn once without subtitles; the subtitles of every language are then
blitted onto a copy, so all languages come from one pass.  Frames go straight into one ffmpeg (libx264, BT.709)
per language; nothing is written to disk but the encoded video.

Look.  Bebas Neue for the title, header and date (its digits are tabular, so the ticking date does not jitter);
Montserrat for everything else, through "Montserrat TNum", a copy whose default digits are the tabular ones
(made by ensure_fonts() in assets/fonts from ~/Library/Fonts/Montserrat-*.ttf); Hiragino Sans GB for Chinese.

Story (the cut follows the music, see MUSIC and the act times A_*):
  title      inertial frame, the orbiter coming in; where the data come from, what the orbit is
  flyby      2025 Dec 12 19:27 UTC, close-up at the Moon in slow motion
  inertial   two months against the stars: a steep loop round the Earth
  morph      the view starts to turn with the Moon; the whole past track is redrawn in the turning frame
             and folds into the figure-8
  reveal     the figure-8 seen along the Earth-Moon line
  why an 8   (3D scene dimmed, 2D overlays)
             unfold  up and down once per revolution, side to side twice (the CR3BP member)
             sky     the 8 Chang'e 6 draws on the sky around the Moon, seen from the Earth (fitted track)
             night   the same at scale: all-sky view from 40 N, 116 E through the night of 2026 Sep 27-28 (Moon one
                     day past full, Chang'e 6 at the top of its 8; topocentric, Hipparcos stars to mag 4.5)
             three   the Sun (a year), a BeiDou IGSO satellite (a day, circular, 55 deg) and Chang'e 6 (a month) as
                     directions from the Earth's centre: three tilted circles that fold into 8s together when each
                     view turns with its own clock, by the same frame blend as the main film
  family     the CR3BP L2 vertical Lyapunov family grows out of L2 (dyn_cr3bp.py), then Chang'e 6's member
  why        what the orbit offers: out-of-plane reach, the lock to the Moon, the pass behind it
  year       the rest of 2026 at speed, to Dec 12 (the arc after the last observation is drawn like the rest)
  end        one year after the flyby

Frames.  One display frame for the whole film, with a blend s: s = 0 is inertial (axes fixed to the stars, z
along the Moon's orbit normal, lengths in units of 384,400 km), s = 1 is the Earth-Moon rotating frame of the
other figures (x to the Moon, lengths in units of the instantaneous Earth-Moon distance).  A point with rotating
coordinates rho at time t_i is drawn at  Rz((1 - s) (theta_i - theta_ref)) rho (d_i / 384400)^(1 - s),  where
theta is the Moon's angle along its orbit and d its distance.  During the morph s goes 0 -> 1 and every past
point is redrawn, so the loop visibly folds up.

Trajectory.  plots/data/insertion.npz (dyn_insertion.py: 2025 Nov 28 - 2026 Jan 6, three burns and the flyby)
up to the first node of plots/data/year_traj_dv0.1.npz (dv_solve.py), then that solution; one-minute samples
through the flyby are re-propagated with HPOP.  After the last observation (2026 Nov 30) it is a prediction.

Music.  Brahms, Symphony No. 1, 4th movement, Musopen Symphony (public domain, Wikimedia Commons); the file
is not in the repository, see assets/music/SOURCE.md.
"""
import argparse, json, multiprocessing as mp, shutil, subprocess, sys
from collections import deque
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import vis_common as V  # noqa: E402

W, H, FPS = 1920, 1080, 30
FOV = 30.0
F = (H / 2) / np.tan(np.radians(FOV / 2))
CX, CY = W / 2, H * 0.545
A_EM = 384400.0
R_E, R_M = 6378.137, 1737.4
MIN_PX = dict(earth=22.0, moon=12.0)
TRAIL_D = 20.0
TEX = Path.home() / "sda/satobserver/app/assets"
TEX2 = Path.home() / "ciscluar/cislunar-eye/web/assets"            # moon_4096.jpg: same orientation as moon_1024.jpg
FONT_DIR, SYS_FONTS = V.ROOT / "assets/fonts", Path.home() / "Library/Fonts"
BODY, DISPLAY = "Montserrat TNum", "Bebas Neue"
SUFFIX = {"en": "", "zh": "_zh", "both": "_en-zh"}
BG = "#04060a"
T_START = "2025-12-06T00:00:00"

# ------------------------------------------------------------------ music (times in the source recording, s)
MUSIC = dict(
    src=str(V.ROOT / "assets/music/brahms1_iv_musopen.mp3"),      # see assets/music/SOURCE.md
    title="Brahms, Symphony No. 1, finale · Musopen Symphony (public domain)",
    a0=185.0, a1=377.25,     # first part: source seconds [a0, a1): chorale ... end of the tutti after the great tune
    b0=920.15, b1=1016.9,    # second part, crossfaded in: the Piu allegro coda from its loudest entry (attack at 920.39)
    xfade=0.35, fade_in=0.25, fade_out=0.6, lead=1.0)
# ------------------------------------------------------------------ acts (video seconds), set by set_schedule()
ACT = {}


# Marks in video seconds.  The music starts at the brass chorale (source 185.0 s) after LEAD seconds of silence:
# horn theme again 208.0, swell 244.0-247.5, silence 271-273, the great C major tune 273.0, its second statement
# 308.4, tutti 339.75, end of the tutti 377.25; then the coda from 920.15 (loud sustained entry at 920.39, found by
# spectral flux: probably the chorale's return) to the end: the three detached chords at 1004.55, 1006.0, 1007.55 and
# the last one at 1009.75.
LEAD, SRC0 = 1.0, 185.0
_v = lambda src: src - SRC0 + LEAD  # noqa: E731
_w = lambda src: _v(MUSIC["a1"] - MUSIC["xfade"]) + src - MUSIC["b0"]   # coda: source b0 enters as part one ends  # noqa: E731
CHORDS = [_w(1004.55), _w(1006.0), _w(1007.55), _w(1009.75)]      # the three detached chords and the last one
MARKS = dict(flyby=_v(208.0), inertial=_v(230.0), morph=_v(243.0), hymn=_v(273.0), hymn2=_v(308.4), tutti=_v(339.75),
             close=CHORDS[0] - 7.85, end=_w(1016.9) + 0.3)


def set_schedule(m=None):
    """Act boundaries in video seconds, from the music marks."""
    m = m or MARKS
    ACT.clear()
    w8 = m["hymn"] + 0.36 * (m["hymn2"] - m["hymn"])                    # "why an 8" chapter, over the great tune
    ACT.update(title=0.0, flyby=m["flyby"], inertial=m["inertial"], morph=m["morph"], reveal=m["hymn"],
               why8=w8, sky=w8 + 14.5, skyb=w8 + 28.5, three=w8 + 46.5,       # the three-way fold lands on the tutti
               family=w8 + 72.5, member=w8 + 92.0, why=w8 + 104.5, year=w8 + 125.5,   # member = the coda's entry
               end=m["close"], stop=m["end"])
    return ACT


set_schedule()


def captions():
    """(t0, t1, English, Chinese): subtitles, one short line each."""
    a = ACT
    fl, ine, mo, rv, w8, sk, sb, th, fa, me, wh, yr, en, st = (a[k] for k in (
        "flyby", "inertial", "morph", "reveal", "why8", "sky", "skyb", "three", "family", "member", "why", "year", "end", "stop"))

    def split(t0, t1, items, gap=0.5):
        n = len(items); d = (t1 - t0) / n
        return [(t0 + i * d + gap / 2, t0 + (i + 1) * d - gap / 2, e, z) for i, (e, z) in enumerate(items)]
    c = []
    c += split(10.6, fl - 0.4, [
        ("Data: sky positions measured by the asteroid-observing community", "数据:来自小行星观测社区测得的天球位置"),
        ("Orbit: our own fit to those positions, not an official release", "轨道:据此自行拟合,并非官方发布")])
    c += split(fl + 0.5, ine - 0.5, [
        ("2025 Dec 12 · the orbiter falls toward the Moon", "2025年12月12日 · 轨道器飞向月球"),
        ("19:27 UTC · flyby, 1,440 km above the lunar surface", "19:27 UTC · 飞掠月球,距月面 1440 公里"),
        ("No big burn: the Moon's gravity lifts the orbit 54° out of its plane", "无需大推力:月球引力把轨道面抬起 54°")])
    c += split(ine + 0.5, mo - 0.5, [
        ("Against the stars: a steep loop round the Earth, at the Moon's distance", "在恒星背景下:一个月球距离上的大倾角环绕地球轨道"),
        ("Every two weeks it meets the Moon again, and the loop never closes", "每两周与月球相会一次,轨道从不闭合")])
    c += split(mo + 0.5, rv - 0.5, [
        ("Now let the view turn with the Moon…", "现在,让视角随月球一起转动……"),
        ("Same orbit, same data: only the point of view changes", "轨道没变,数据没变,变的只是视角"),
        ("Earth and Moon stand still, and the loop folds up", "地球和月球静止下来,轨道开始折叠")])
    c += split(rv + 0.5, w8 - 0.3, [
        ("A figure-8, seen along the Earth–Moon line", "沿地月连线看去:一个“8”字"),
        ("It crosses 35,000 km behind the Moon every 13.4 days", "每 13.4 天从月球背后 3.5 万公里处穿过")])
    c += split(w8 + 0.6, sk - 0.3, [
        ("Why an 8? It swings up and down once per revolution…", "为什么是“8”字?它每圈上下摆动一次……"),
        ("…and side to side twice: together, they draw the 8", "……左右摆动两次:两者合起来,就是“8”字")])
    c += split(sk + 0.3, sb - 0.3, [
        ("Seen from Earth, it draws the 8 on the sky around the Moon", "从地球看,它在月球周围的天空中画出“8”字"),
        ("Up to 56° above and below the Moon, 19° to either side", "最远在月球上下 56°、左右 19°")])
    c += split(sb + 0.3, th - 0.3, [
        ("At true scale, from 40° north: one night, the Moon crossing the southern sky", "按真实比例,在北纬 40° 看:一夜之间,月亮划过南方天空"),
        ("The 8 stands 112° tall, from near the horizon to beyond the zenith", "这个“8”字高 112°,从地平线附近一直伸过天顶"),
        ("That night Chang'e 6 was at its top, 55° north of the Moon", "这一夜嫦娥六号正在“8”字顶端,位于月球以北 55°")])
    c += split(th + 0.3, fa - 0.3, [
        ("The Sun in a year, a BeiDou satellite in a day, Chang'e 6 in a month: three tilted circles", "太阳一年、北斗卫星一天、嫦娥六号一个月:三个倾斜的圆"),
        ("Turn each view with its own clock, and each folds into an 8", "让每个视角随各自的“时钟”转动,它们都折叠成“8”字"),
        ("Unlike BeiDou, Chang'e 6 is held in step by the Moon's pull", "与北斗不同,让嫦娥六号保持同步的是月球的引力")])
    c += split(fa + 0.3, me - 0.5, [
        ("Theory knows this shape: the L2 vertical Lyapunov family", "理论上早有此形:地月 L2 垂直李雅普诺夫轨道族"),
        ("Born at L2 as a small up-and-down swing…", "它在 L2 点诞生,起初只是小幅上下振荡……"),
        ("…growing into figure-8s that tower over the Moon's orbit plane", "……逐渐长成高耸于月球轨道面之上的“8”字")])
    c += split(me + 0.5, wh - 0.3, [
        ("Chang'e 6 flies the member with a 26.82-day period", "嫦娥六号轨道器飞的是周期 26.82 天的那一条"),
        ("±310,000 km above and below the plane, tilted 55°: theory and fit agree", "上下各 31 万公里,倾角 55°:理论与拟合相符")])
    c += split(wh + 0.3, yr - 0.5, [
        ("Why fly here? A vantage point far outside the Earth–Moon plane", "为什么飞这里?一个远离地月平面的制高点"),
        ("It looks down on both lunar poles, with geometry no in-plane orbit offers", "可俯瞰月球两极,拥有面内轨道没有的几何构型"),
        ("Each pass hides it behind the Moon for over half an hour", "每次穿越都被月球遮挡半小时以上")])
    c += split(yr + 0.5, en - 3.0, [
        ("No purpose is announced: it looks like a test flight of a new cislunar orbit", "任务目的未公布:看起来是对一类新地月空间轨道的飞行验证"),
        ("2026: pass after pass behind the Moon, on the same figure-8", "2026 年:一次次从月球背后穿过,始终是同一个“8”字"),
        ("Green dots: every position the observing community measured", "绿点:观测社区测得的每一个位置"),
        ("And it continues on this orbit", "它仍在这条轨道上继续运行")])
    c += [(en - 2.6, en + 2.6, "2026 Dec 12 · one year since the flyby", "2026年12月12日 · 飞掠月球一周年")]
    import re                                                   # Chinese lines: full-width punctuation (not inside 19:27)
    return [(t0, t1, e, re.sub(r"(?<!\d):|:(?!\d)", "：", z).replace(",", "，").replace("?", "？")) for t0, t1, e, z in c]


# ------------------------------------------------------------------ fonts
def ensure_fonts():
    """Font files to register: Montserrat with tabular digits by default ("Montserrat TNum", made once from the
    installed static Montserrat by mapping the digits to their 'tnum' glyphs) and Bebas Neue."""
    from fontTools.ttLib import TTFont
    FONT_DIR.mkdir(parents=True, exist_ok=True)
    out = []
    for wt in ("Light", "Regular", "Medium", "SemiBold"):
        dst = FONT_DIR / f"MontserratTNum-{wt}.ttf"
        if not dst.exists():
            f = TTFont(SYS_FONTS / f"Montserrat-{wt}.ttf")
            g = f["GSUB"].table
            idx = {k for fr in g.FeatureList.FeatureRecord if fr.FeatureTag == "tnum" for k in fr.Feature.LookupListIndex}
            sub = {}
            for k in idx:
                lk = g.LookupList.Lookup[k]
                for st in lk.SubTable:
                    st = st.ExtSubTable if lk.LookupType == 7 else st
                    sub.update(getattr(st, "mapping", None) or {})
            for cm in f["cmap"].tables:
                for cp, gn in list(cm.cmap.items()):
                    if gn in sub:
                        cm.cmap[cp] = sub[gn]
            for rec in f["name"].names:
                if rec.nameID in (1, 16):
                    rec.string = BODY
                elif rec.nameID == 4:
                    rec.string = f"{BODY} {wt}"
                elif rec.nameID == 6:
                    rec.string = f"MontserratTNum-{wt}"
            f.save(dst)
        out.append(dst)
    out.append(SYS_FONTS / "BebasNeue-Regular.ttf")
    return [q for q in out if q.exists()]


def matplotlib_rgb(col):
    from matplotlib.colors import to_rgb
    return np.array(to_rgb(col))


# ------------------------------------------------------------------ small helpers
def smooth(x):
    x = np.clip(x, 0, 1)
    return x * x * (3 - 2 * x)


def track(sec, keys):
    """Piecewise value with smoothstep easing between (t, v) keys."""
    k = np.asarray(keys, float)
    i = np.clip(np.searchsorted(k[:, 0], sec, side="right") - 1, 0, len(k) - 2)
    u = smooth((sec - k[i, 0]) / np.maximum(k[i + 1, 0] - k[i, 0], 1e-9))
    return k[i, 1] + u * (k[i + 1, 1] - k[i, 1])


def M3(phi):
    c, s = np.cos(phi), np.sin(phi)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1.0]])


def wrap(a):
    return (a + np.pi) % (2 * np.pi) - np.pi


# ------------------------------------------------------------------ trajectory, observations, family
def build_traj():
    """One trajectory 2025 Dec 6 -> 2026 Dec 12 19:27 UTC: jd (TT), rotating coordinates, Moon angle, kind."""
    from vis_common import hpop
    I = np.load(V.DATA / "insertion.npz"); Yr = np.load(V.DATA / "year_traj_dv0.1.npz")
    t_fly = float(I["t_perilune"])
    t0, t_end = V.jd_tt(T_START), t_fly + 365.0
    amr = float(Yr["amr"])
    ji, yi = I["jd"], I["y_joint"]
    ka = int(np.argmin(abs(ji - V.jd_tt("2025-12-11T12:00:00")))); kb = int(np.argmin(abs(ji - V.jd_tt("2025-12-14T00:00:00"))))
    tr = hpop.propagate(yi[ka], float(ji[ka]), scale="tt", start=0.0, end=float(ji[kb] - ji[ka]) + 1e-3,
                        harmonics=True, srp=True, amr=amr, cr=1.0, rtol=1e-11, atol=1e-12)
    tfine = np.arange(ji[ka], ji[kb], 1 / 1440.0)
    yfine = tr.states(V.tt(tfine))
    keep = np.concatenate([np.diff(Yr["jd"]) > 0, [True]])
    jy, yy, ky = Yr["jd"][keep], Yr["y"][keep], Yr["kind"][keep]
    m1 = (ji >= t0) & (ji < ji[ka]); m2 = (ji >= ji[kb]) & (ji < jy[0]); m3 = jy <= t_end + 1e-9
    jd = np.concatenate([ji[m1], tfine, ji[m2], jy[m3]])
    y = np.vstack([yi[m1], yfine, yi[m2], yy[m3]])
    if jd[-1] < t_end - 1e-6:                                    # end exactly one year after the flyby
        ye = np.array([np.interp(t_end, jy, yy[:, c]) for c in range(6)])
        jd = np.append(jd, t_end); y = np.vstack([y, ye])
    kind = np.concatenate([np.ones(m1.sum() + tfine.size + m2.sum(), int), ky[m3], [3] * (jd.size - m1.sum() - tfine.size - m2.sum() - m3.sum())])
    ym = V.moon_state(jd)
    rot = V.rotating(y[:, :3], ym)
    dm = np.linalg.norm(ym[:, :3], axis=1)
    # Moon's angle along its orbit, in the fixed basis of the flyby epoch
    mf = V.moon_state(np.array([t_fly]))[0]
    x0 = mf[:3] / np.linalg.norm(mf[:3]); z0 = np.cross(mf[:3], mf[3:]); z0 /= np.linalg.norm(z0); y0 = np.cross(z0, x0)
    basis = np.array([x0, y0, z0])

    def theta(t):
        m = V.moon_state(np.atleast_1d(t))[:, :3]
        return np.arctan2(m @ y0, m @ x0)
    tg = np.arange(t0 - 1, t_end + 1.01, 0.05)
    thg = np.unwrap(theta(tg))
    th = np.interp(jd, tg, thg)
    passes = [(tp, d) for tp, d, _ in V.lunar_passes(jd, y, ym, 80e3)]
    return dict(jd=jd, rot=rot, th=th, dm=dm, kind=kind, y=y, ym=ym, t_fly=t_fly, t_end=t_end, tg=tg, thg=thg,
                basis=basis, passes=passes, amr=amr)


def build_obs(T):
    """Every position used in the fits from T_START on: time, station; plus the arcs they form."""
    import evo_plots
    obs = [o for o in evo_plots.all_obs() if o["tt"] >= T["jd"][0]]
    tt = np.array([o["tt"] for o in obs]); codes = [o["code"] for o in obs]
    seen, nsta = set(), []
    for c in codes:
        seen.add(c); nsta.append(len(seen))
    kind = T["kind"].copy()
    for key in ("pre", "post"):                                  # 2025 arcs (the 2026 ones are flagged by dv_solve)
        tk = np.array([o["tt"] for o in obs if o["key"] == key])
        if tk.size:
            kind[(T["jd"] >= tk.min()) & (T["jd"] <= tk.max()) & (T["jd"] < V.jd_tt("2025-12-29T00:00:00"))] = 0
    T["kind"] = kind
    nights = sorted({(int(np.floor(o["jd"] + 0.5)), o["code"]) for o in obs})
    return dict(tt=tt, nsta=np.array(nsta), n=len(obs), n_codes=len(seen), n_nights=len({n for n, _ in nights}),
                last=float(tt.max()))


def build_family(nsamp=161):
    """Members of the L2 vertical family as closed curves in the geocentric rotating frame."""
    import dyn_cr3bp as C
    from scipy.integrate import solve_ivp
    Fm = np.load(V.DATA / "dyn_family.npz")
    q, inc, Td = Fm["q"], Fm["inc"], Fm["T"] * float(Fm["TU"])
    sel = np.unique(np.concatenate([np.arange(0, len(q), 3), [len(q) - 1]]))
    curves = np.empty((sel.size, nsamp, 3))
    for n, i in enumerate(sel):
        x0, vy0, vz0, tq = q[i]
        sol = solve_ivp(C.rhs, (0, 4 * tq), [x0, 0, 0, 0, vy0, vz0], method="DOP853", rtol=1e-10, atol=1e-12,
                        t_eval=np.linspace(0, 4 * tq, nsamp), args=(C.MU,))
        curves[n] = sol.y[:3].T + [C.MU, 0, 0]
    A = np.load(V.DATA / "dyn_ce6.npz")
    mem = A["mem_traj"][::6, :3] + [C.MU, 0, 0]
    R = json.load(open(V.DATA / "dyn_ce6.json"))
    inc_ce6 = R["match"]["member"]["inc"]
    return dict(curves=curves, inc=inc[sel], T=Td[sel], zmax=Fm["zmax"][sel], mem=mem, inc_ce6=float(inc_ce6),
                T_ce6=float(R["match"]["period_mean_d"]), i_ce6=float(np.interp(inc_ce6, inc[sel], np.arange(sel.size))),
                x_l2=float(q[0, 0] + C.MU))


# ------------------------------------------------------------------ "why an 8" data
def enu(v, lst, lat):
    """ICRF vectors (..., 3) -> altitude and azimuth (deg, from north through east) at local sidereal angle lst and
    latitude lat (rad)."""
    cl, sl, cp, sp = np.cos(lst), np.sin(lst), np.cos(lat), np.sin(lat)
    e = -sl * v[..., 0] + cl * v[..., 1]
    n = -sp * cl * v[..., 0] - sp * sl * v[..., 1] + cp * v[..., 2]
    u = cp * cl * v[..., 0] + cp * sl * v[..., 1] + sp * v[..., 2]
    return np.degrees(np.arcsin(u / np.linalg.norm(v, axis=-1))), np.degrees(np.arctan2(e, n))


def fish(alt, az):
    """All-sky view looking up (equidistant): zenith at the centre, horizon at radius 1, north up, east left."""
    r = (90.0 - alt) / 90.0
    return -r * np.sin(np.radians(az)), r * np.cos(np.radians(az))


def chapter_data(T, Fa, q_ref=5.65):
    """Data of the "why an 8" chapter.
    lis    the CR3BP member, one period (the 8 and its two motions)
    sky    Chang'e 6 around the Moon as seen from the geocentre (fitted track), one revolution highlighted
    night  one night at a mid-latitude site: Moon, Chang'e 6 and the 8 it traces around the Moon, topocentric
    three  Sun / BeiDou IGSO / Chang'e 6 as unit directions from the Earth's centre in the frame turning with
           the mean Sun / the Earth / the Moon, with that frame's angle, for the fold (q_ref: cycle count at which
           the fold is complete)"""
    mem = Fa["mem"]
    lis = dict(y=mem[:, 1].copy(), z=mem[:, 2].copy(), T=Fa["T_ce6"])
    # ---- sky track: direction of Chang'e 6 from the geocentre in the Moon's frame (x to the Moon, z its orbit pole)
    jd, y, ym = T["jd"], T["y"], T["ym"]
    rm, vm = ym[:, :3], ym[:, 3:]
    xh = rm / np.linalg.norm(rm, axis=1)[:, None]; zh = np.cross(rm, vm); zh /= np.linalg.norm(zh, axis=1)[:, None]
    yh = np.cross(zh, xh)
    rn = np.linalg.norm(y[:, :3], axis=1)
    c = y[:, :3] / rn[:, None]
    cm = np.column_stack([(c * xh).sum(1), (c * yh).sum(1), (c * zh).sum(1)])     # unit direction in the Moon's frame
    beta = np.degrees(np.arcsin(cm[:, 2])); dlam = np.degrees(np.arctan2(cm[:, 1], cm[:, 0]))
    tp = np.array([p[0] for p in T["passes"]])
    k0 = int(np.argmax(tp > V.jd_tt("2026-04-01T00:00:00")))
    t0, t1 = tp[k0], tp[k0 + 2]                                               # one revolution: pass to pass to pass
    rv = (jd >= t0) & (jd <= t1)
    after = jd > T["t_fly"] + 3.0
    t26 = tp[tp > V.jd_tt("2026-01-01T00:00:00")]                          # 2026 revolutions: median reach, as in the subtitles
    reach = np.array([[np.abs(beta[m_]).max(), np.abs(dlam[m_]).max()]
                      for m_ in ((jd >= t26[k]) & (jd <= t26[k + 2]) for k in range(0, len(t26) - 2, 2))])
    d0 = np.floor(t0 - 0.5) + 1.5                                             # daily, about 00 h
    day_t = np.arange(d0, t1, 1.0)
    sky = dict(all_l=dlam[after], all_b=beta[after], t=jd[rv], l=dlam[rv], b=beta[rv], day_t=day_t,
               day_l=np.interp(day_t, jd, dlam), day_b=np.interp(day_t, jd, beta),
               day_lab=[V.utc_str(t, "%b %-d") for t in day_t], bmax=float(np.median(reach[:, 0])), lmax=float(np.median(reach[:, 1])),
               tilt=float(json.load(open(V.DATA / "evo.json"))["precession"]["I_moon_mean"]))   # 55.6 deg to the Moon's plane
    # ---- one night at 40 N, 116 E: 2026 Sep 27-28 (Moon one day past full at Dec +9, Chang'e 6 at the top of its 8)
    lat, lon = 40.0, 116.0
    tn = np.linspace(V.jd_tt("2026-09-27T11:00:00"), V.jd_tt("2026-09-27T21:20:00"), 480)      # Sun below about -10 deg
    lst = np.radians((280.46061837 + 360.98564736629 * (tn - 69.2 / 86400 - 2451545.0) + lon) % 360)
    site = R_E * np.column_stack([np.cos(np.radians(lat)) * np.cos(lst), np.cos(np.radians(lat)) * np.sin(lst),
                                  np.full(tn.size, np.sin(np.radians(lat)))])
    ymn = V.moon_state(tn)
    xn = ymn[:, :3] / np.linalg.norm(ymn[:, :3], axis=1)[:, None]; zn = np.cross(ymn[:, :3], ymn[:, 3:])
    zn /= np.linalg.norm(zn, axis=1)[:, None]; yn = np.cross(zn, xn)
    tk_ = np.arange(tn.mean() - 13.6, tn.mean() + 13.6, 2 / 24.0)             # the revolution around that night
    stars = np.array(json.load(open(TEX2 / "stars.json"))["stars"]) if (TEX2 / "stars.json").exists() else np.zeros((0, 3))
    ra_, de_ = np.radians(stars[:, 0]), np.radians(stars[:, 1])
    night = dict(lat=lat, lon=lon, t=tn, lst=lst, site=site, moon=ymn[:, :3],
                 ce6=np.column_stack([np.interp(tn, jd, y[:, k]) for k in range(3)]), R=np.stack([xn, yn, zn], 1),
                 loc_c=np.column_stack([np.interp(tk_, jd, cm[:, k]) for k in range(3)]), loc_r=np.interp(tk_, jd, rn),
                 stars=np.column_stack([np.cos(de_) * np.cos(ra_), np.cos(de_) * np.sin(ra_), np.sin(de_)]), smag=stars[:, 2],
                 clock=[V.utc_str(t + 8 / 24.0, "%H:%M") for t in tn])
    # ---- three tilted circles: cycles elapsed, frame angle, unit direction in the turning frame
    ncyc = 12
    dd = np.arange(0, ncyc * 365.2422, 1.5) + (V.jd_tt("2026-03-20T12:00:00") - 2451545.0)      # the Sun, from an equinox
    Lm = 280.460 + 0.9856474 * dd; g = np.radians((357.528 + 0.9856003 * dd) % 360)
    lam = np.radians(Lm + 1.915 * np.sin(g) + 0.020 * np.sin(2 * g)); eps = np.radians(23.439 - 4e-7 * dd)
    ra = np.arctan2(np.cos(eps) * np.sin(lam), np.cos(lam)); de = np.arcsin(np.sin(eps) * np.sin(lam))
    lo = ra - np.radians(Lm)                                                  # = minus the equation of time
    sun = dict(cyc=(dd - dd[0]) / 365.2422, th=np.radians(Lm),
               rho=np.column_stack([np.cos(de) * np.cos(lo), np.cos(de) * np.sin(lo), np.sin(de)]))
    u = np.linspace(0, ncyc * 2 * np.pi, ncyc * 240 + 1); ib = np.radians(55.0)                  # circular, 55 deg, 1 : 1
    bd = dict(cyc=u / (2 * np.pi), th=u,
              rho=np.column_stack([np.cos(u) ** 2 + np.cos(ib) * np.sin(u) ** 2, -(1 - np.cos(ib)) / 2 * np.sin(2 * u),
                                   np.sin(ib) * np.sin(u)]))
    m3 = (jd >= t26[0]) & (jd <= T["t_end"])                                # Chang'e 6: the fitted 2026 track
    j3 = np.where(m3)[0][::3]
    per = (t26[-1] - t26[0]) / (len(t26) - 1) * 2
    ce = dict(cyc=(jd[j3] - t26[0]) / per, th=np.interp(jd[j3], T["tg"], T["thg"]), rho=cm[j3])
    # start each panel at the phase where its star-fixed ring leans sideways to the first camera (az 40, el 27 deg):
    # the tilt then reads as a slant, not as the sphere's outline
    az_, el_ = np.radians(40.0), np.radians(27.0)
    c0 = np.array([np.cos(el_) * np.cos(az_), np.cos(el_) * np.sin(az_), np.sin(el_)])
    r0 = np.cross(-c0, [0, 0, 1.0]); r0 /= np.linalg.norm(r0)
    for d_ in (sun, bd, ce):
        best = (-1.0, 0.0)
        for off in np.arange(0, 1, 1 / 72.0):
            thr = np.interp(q_ref + off, d_["cyc"], d_["th"])
            k = np.searchsorted(d_["cyc"], [1.0 + off, 1.25 + off])
            Pn = []
            for kk in k:
                ph = d_["th"][kk] - thr; r_ = d_["rho"][kk]
                Pn.append([np.cos(ph) * r_[0] - np.sin(ph) * r_[1], np.sin(ph) * r_[0] + np.cos(ph) * r_[1], r_[2]])
            nrm = np.cross(Pn[0], Pn[1]); nrm /= np.linalg.norm(nrm)
            best = max(best, (abs(nrm @ r0), off))
        d_["cyc"] = d_["cyc"] - best[1]
        d_["th_ref"] = float(np.interp(q_ref, d_["cyc"], d_["th"]))
    return dict(lis=lis, sky=sky, night=night, three=[sun, bd, ce])


# ------------------------------------------------------------------ scene (built once, sent to the workers)
def build_scene(langs=("en",), ss=2):
    from scipy.interpolate import PchipInterpolator
    from jplephem.spk import SPK
    T = build_traj(); O = build_obs(T); Fa = build_family()
    a = ACT
    n = int(round(a["stop"] * FPS))
    sec = np.arange(n) / FPS
    jd, rot, th, dm = T["jd"], T["rot"], T["th"], T["dm"]
    t_fly, t_end = T["t_fly"], T["t_end"]
    D = V.jd_tt
    tp = np.array([p[0] for p in T["passes"]])
    t_pass = tp[np.argmin(abs(tp - D("2026-05-07T00:00:00")))]            # the pass shown close up in "why"
    wspan = a["year"] - a["why"]
    # ---- orbit time against video time
    tk = [(0.0, jd[0]),
          (a["flyby"] - 1.0, t_fly - 0.55),
          (a["flyby"] + 0.30 * (a["inertial"] - a["flyby"]), t_fly - 0.10),
          (a["flyby"] + 0.62 * (a["inertial"] - a["flyby"]), t_fly + 0.07),
          (a["flyby"] + 0.80 * (a["inertial"] - a["flyby"]), t_fly + 0.45),
          (a["inertial"] + 1.0, t_fly + 2.2),
          (a["morph"], D("2026-02-07T00:00:00")),
          (a["reveal"], D("2026-03-16T00:00:00")),
          (a["why8"] - 0.5, D("2026-04-08T00:00:00")),
          (a["why8"] + 1.5, D("2026-04-09T00:00:00")),
          (a["why"] - 1.5, D("2026-04-09T00:00:00") + 0.3),
          (a["why"] + 0.50 * wspan, t_pass - 1.3),
          (a["why"] + 0.63 * wspan, t_pass - 0.12),
          (a["why"] + 0.88 * wspan, t_pass + 0.12),
          (a["year"], t_pass + 2.0),
          (a["end"] - 5.5, O["last"] - 0.5),
          (a["end"] - 0.5, t_end - 0.02),
          (a["end"] + 0.5, t_end), (a["stop"], t_end)]
    tk = np.array(tk)
    tf = np.minimum(PchipInterpolator(tk[:, 0], tk[:, 1])(sec), t_end)
    # ---- blend inertial -> rotating
    m_end = a["morph"] + 0.60 * (a["reveal"] - a["morph"])
    s = track(sec, [(0, 0), (a["morph"] + 1.5, 0), (m_end, 1), (a["stop"], 1)])
    th_ref = float(np.interp(np.interp(m_end, sec, tf), T["tg"], T["thg"]))
    thf = np.interp(tf, T["tg"], T["thg"])
    phi_fly = float(np.interp(t_fly, T["tg"], T["thg"])) - th_ref
    # ---- camera: az, el (deg), distance, target weight (target = tw * Moon position)
    pf = np.degrees(wrap(phi_fly))
    mk = (jd > t_fly + 4) & (jd < t_fly + 45)                              # the loop after the flyby, in the star-fixed frame
    ph_, k_ = th[mk] - th_ref, dm[mk] / A_EM
    Pin = np.column_stack([(np.cos(ph_) * rot[mk, 0] - np.sin(ph_) * rot[mk, 1]) * k_,
                           (np.sin(ph_) * rot[mk, 0] + np.cos(ph_) * rot[mk, 1]) * k_, rot[mk, 2] * k_])
    nrm = np.linalg.svd(Pin, full_matrices=False)[2][-1]; nrm *= np.sign(nrm[2])
    az0 = float(np.degrees(np.arctan2(nrm[1], nrm[0])))                    # wide inertial view: looking down on the loop
    near = lambda a_, ref: a_ + 360.0 * np.round((ref - a_) / 360.0)       # noqa: E731
    pf = near(pf + 165, az0) - 165
    b8 = near(356.0, az0 + 40) - 356.0                                     # offset of the rotating-frame keys
    f0, f1 = a["flyby"], a["inertial"]
    ck = [(0.0, az0 - 14, 34, 7.4, 0.0),
          (f0 - 5.0, az0 - 8, 32, 5.6, 0.0),
          (f0 + 0.24 * (f1 - f0), pf + 152, 16, 0.115, 1.0),               # at the Moon, from the Earth side
          (f0 + 0.62 * (f1 - f0), pf + 168, 13, 0.085, 1.0),
          (f0 + 0.82 * (f1 - f0), pf + 176, 20, 0.80, 0.80),              # step back fast enough to keep the orbiter in view
          (f1 + 3.5, az0, 31, 5.3, 0.0),                                   # back to the stars, looking down on the loop
          (a["morph"], az0 + 10, 32, 5.1, 0.0),
          (m_end, az0 + 22, 27, 4.9, 0.55),
          (a["reveal"] - 0.8, 356, 7, 4.5, 0.80),                          # along the Earth-Moon line, from behind the Moon
          (a["reveal"] + 0.55 * (a["why8"] - a["reveal"]), 365, 6, 4.5, 0.80),
          (a["why8"] + 1.0, 368, 6, 4.5, 0.80),                            # "why an 8": scene dimmed, slow drift
          (a["family"] - 1.0, 376, 8, 4.4, 0.80),
          (a["family"] + 2.5, 392, 15, 1.9, 1.10),                         # near L2, where the family starts
          (a["family"] + 0.45 * (a["member"] - a["family"]), 385, 14, 3.6, 0.90),
          (a["member"], 380, 12, 4.4, 0.75),
          (a["why"] - 1.0, 352, 8, 4.4, 0.78),
          (a["why"] + 0.22 * wspan, 450, 4, 4.7, 0.60),                    # side view: the reach out of the plane
          (a["why"] + 0.42 * wspan, 462, 8, 4.7, 0.60),
          (a["why"] + 0.60 * wspan, 540, 1.0, 0.16, 1.0),                  # one pass, seen from the Earth side along the Earth-Moon line
          (a["why"] + 0.92 * wspan, 540, 1.0, 0.14, 1.0),
          (a["year"] + 5.0, 652, 24, 4.9, 0.65),
          (a["year"] + 0.6 * (a["end"] - a["year"]), 690, 40, 4.8, 0.65),
          (a["end"] - 1.0, 712, 9, 4.5, 0.80),                             # ... and end on the figure-8
          (CHORDS[0] - 0.5, 717, 8, 6.3, 0.72),                            # step back for the end card
          (a["stop"], 722, 7, 6.4, 0.72)]
    ck = np.array(ck)
    ck[8:, 1] += b8
    cam = PchipInterpolator(ck[:, 0], ck[:, 1:])(sec)
    # ---- per-frame geometry
    ymf = V.moon_state(tf)
    rm, vm = ymf[:, :3], ymf[:, 3:]
    dmf = np.linalg.norm(rm, axis=1)
    xh = rm / dmf[:, None]; zh = np.cross(rm, vm); zh /= np.linalg.norm(zh, axis=1)[:, None]; yh = np.cross(zh, xh)
    R = np.stack([xh, yh, zh], 1)
    k = SPK.open(str(Path.home() / "JPLDE/de440s.bsp"))
    sun = (k[0, 10].compute(tf) - k[0, 3].compute(tf) - k[3, 399].compute(tf)).T
    sun_rot = np.einsum("nij,nj->ni", R, sun / np.linalg.norm(sun, axis=1)[:, None])
    pos = np.column_stack([np.interp(tf, jd, rot[:, c]) for c in range(3)])
    yf = np.column_stack([np.interp(tf, jd, T["y"][:, c]) for c in range(3)])
    gmst = np.radians((280.46061837 + 360.98564736629 * (tf - 69.2 / 86400 - 2451545.0)) % 360)
    spin = np.abs(np.gradient(tf)) * 360.98564736629
    rate = np.gradient(tf) * FPS                                           # orbit days per video second
    rng = np.random.default_rng(7)
    st = rng.normal(size=(6000, 3)); st /= np.linalg.norm(st, axis=1)[:, None]
    # ---- overlays against video time
    fam_p = track(sec, [(0, 0), (a["family"] + 1.0, 0), (a["family"] + 0.62 * (a["member"] - a["family"]), Fa["i_ce6"]),
                        (a["member"] - 1.5, len(Fa["inc"]) - 1), (a["stop"], len(Fa["inc"]) - 1)])
    fam_a = track(sec, [(0, 0), (a["family"] + 0.3, 0), (a["family"] + 1.5, 1), (a["member"] - 0.5, 1), (a["member"] + 2.5, 0),
                        (a["stop"], 0)])
    mem_a = track(sec, [(0, 0), (a["family"] + 0.55 * (a["member"] - a["family"]), 0), (a["family"] + 0.66 * (a["member"] - a["family"]), 1),
                        (a["why"] + 0.10 * wspan, 1), (a["why"] + 0.30 * wspan, 0), (a["stop"], 0)])
    trk_a = track(sec, [(0, 1), (a["family"] - 0.5, 1), (a["family"] + 1.5, 0.16), (a["member"] + 0.5, 0.16), (a["member"] + 4.0, 1),
                        (a["stop"], 1)])
    reach_a = track(sec, [(0, 0), (a["member"] + 5.0, 0), (a["member"] + 6.5, 1), (a["why"] + 0.40 * wspan, 1),
                          (a["why"] + 0.50 * wspan, 0), (a["stop"], 0)])
    title_a = track(sec, [(0, 0), (0.8, 0), (2.6, 1), (8.2, 1), (10.2, 0), (a["stop"], 0)])
    w8, sk, th3, fa = a["why8"], a["sky"], a["three"], a["family"]
    hud_a = track(sec, [(0, 0), (9.5, 0), (11.5, 1), (w8 - 0.3, 1), (w8 + 0.9, 0), (fa - 1.0, 0), (fa + 0.6, 1),
                        (CHORDS[0] - 2.2, 1), (CHORDS[0] - 0.6, 0.0), (a["stop"], 0.0)])
    # ---- "why an 8" chapter
    dim_a = track(sec, [(0, 0), (w8 - 0.3, 0), (w8 + 0.9, 0.97), (fa - 1.0, 0.97), (fa + 0.6, 0), (a["stop"], 0)])
    s1_a = track(sec, [(0, 0), (w8 + 0.1, 0), (w8 + 1.1, 1), (sk - 0.7, 1), (sk + 0.1, 0), (a["stop"], 0)])
    sb = a["skyb"]
    s2_a = track(sec, [(0, 0), (sk - 0.3, 0), (sk + 0.7, 1), (sb - 0.7, 1), (sb + 0.1, 0), (a["stop"], 0)])
    s4_a = track(sec, [(0, 0), (sb - 0.3, 0), (sb + 0.7, 1), (th3 - 0.7, 1), (th3 + 0.1, 0), (a["stop"], 0)])
    s3_a = track(sec, [(0, 0), (th3 - 0.3, 0), (th3 + 0.7, 1), (fa - 1.0, 1), (fa + 0.4, 0), (a["stop"], 0)])
    s1_p = np.interp(sec, [w8 + 0.8, sk - 1.0], [0.0, 1.6])                 # revolutions of the member drawn
    s2_p = np.interp(sec, [sk + 0.9, sb - 2.0], [0.0, 1.0])                # fraction of one revolution on the sky
    s4_p = np.interp(sec, [sb + 1.0, th3 - 1.5], [0.0, 1.0])               # dusk to dawn
    s3_s = track(sec, [(0, 0), (th3 + 6.5, 0), (th3 + 15.0, 1), (a["stop"], 1)])        # the three views start to turn
    s3_q = 1.6 + 0.27 * (sec - th3)                                          # cycles elapsed in the three panels
    s3_cam = np.column_stack([track(sec, [(0, 40), (th3 + 13.0, 40), (th3 + 19.5, 0), (a["stop"], -4)]),
                              track(sec, [(0, 27), (th3 + 13.0, 27), (th3 + 19.5, 9), (a["stop"], 9)])])
    s3_f = track(sec, [(0, 0), (th3 + 18.0, 0), (th3 + 20.0, 1), (a["stop"], 1)])       # the closing labels
    ch = chapter_data(T, Fa, q_ref=1.6 + 0.27 * 15.0)
    end_a = np.array([track(sec, [(0, 0), (c_ - 0.12, 0), (c_ + 0.45, 1), (a["stop"], 1)]) for c_ in CHORDS[:3]]).T   # one line per chord
    lit = track(sec, [(0, 0), (a["end"] - 1.0, 0), (a["end"] + 1.5, 1), (a["stop"], 1)])
    fade = track(sec, [(0, 0), (1.2, 1), (a["stop"] - 2.4, 1), (a["stop"] - 0.3, 0), (a["stop"], 0)]) if n > 60 else np.ones(n)
    nobs = np.searchsorted(O["tt"], tf, side="right")
    npass = np.array([sum(1 for p in tp if t_fly + 1 < p <= t) for t in tf])
    kind = np.where(T["kind"] == 3, 1, T["kind"])                          # after the last observation: drawn like the rest
    return dict(langs=list(langs), ss=ss, jd=jd, rot=rot, th=th, dm=dm, kind=kind, tf=tf, sec=sec, s=s, th_ref=th_ref, thf=thf, cam=cam, R=R,
                dmf=dmf, sun=sun_rot, pos=pos, dE=np.linalg.norm(yf, axis=1), dM=np.linalg.norm(yf - rm, axis=1), gmst=gmst,
                spin=spin, rate=rate, stars=st, star_mag=rng.power(0.35, 6000), n=n, t_fly=t_fly, t_end=t_end,
                obs_tt=O["tt"], obs_nsta=O["nsta"], obs_last=O["last"], n_obs=O["n"], n_codes=O["n_codes"], n_nights=O["n_nights"],
                passes=tp, pass_d=np.array([p[1] for p in T["passes"]]), fam=Fa, fam_p=fam_p, fam_a=fam_a, mem_a=mem_a, trk_a=trk_a,
                reach_a=reach_a, title_a=title_a, hud_a=hud_a, end_a=end_a, lit=lit, fade=fade, nobs=nobs, npass=npass,
                caps=captions(), act=dict(ACT), music=MUSIC["title"],
                ch=ch, dim_a=dim_a, s1_a=s1_a, s2_a=s2_a, s3_a=s3_a, s4_a=s4_a, s1_p=s1_p, s2_p=s2_p, s4_p=s4_p,
                s3_s=s3_s, s3_q=s3_q, s3_cam=s3_cam, s3_f=s3_f)


# ------------------------------------------------------------------ renderer (one per process)
class Renderer:
    def __init__(self, sc):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib import font_manager
        from matplotlib.collections import LineCollection
        from PIL import Image
        self.plt, self.sc = plt, sc
        S = self.S = V.style()
        plt.rcParams["axes.grid"] = False
        for fp in ensure_fonts():
            font_manager.fontManager.addfont(str(fp))
        have = {f.name for f in font_manager.fontManager.ttflist}
        self.zh = next((f for f in ("PingFang SC", "Hiragino Sans GB", "Heiti SC", "Heiti TC", "STHeiti", "Songti SC", "Arial Unicode MS")
                        if f in have), None)
        plt.rcParams["font.family"] = [BODY] + ([self.zh] if self.zh else [])   # CJK glyphs fall back to the Chinese font
        self.ss = ss = sc["ss"]
        self.fig = plt.figure(figsize=(W / 100, H / 100), dpi=100 * ss)        # layout in 1920 x 1080 units, drawn at ss x
        ax = self.ax = self.fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
        self.fig.patch.set_facecolor(BG); ax.set_facecolor(BG)

        def tex(path, w):
            return np.asarray(Image.open(path).convert("RGB").resize((w, w // 2), Image.LANCZOS), np.float32) / 255
        big = ss > 1
        self.tex_e = tex(TEX / ("earth_day_8k.webp" if big else "earth_day.jpg"), int(1440 * ss))
        self.tex_n = tex(TEX / ("earth_night_8k.webp" if big else "earth_night.jpg"), int(1440 * ss))
        moon = TEX2 / "moon_4096.jpg"
        self.tex_m = tex(moon if big and moon.exists() else TEX / "moon_1024.jpg", int(1024 * ss))
        self._blur = {}
        self.stars = ax.scatter([], [], s=[], c="w", lw=0, zorder=0)
        th = np.linspace(0, 2 * np.pi, 241)
        self.ring3d = [np.column_stack([r * np.cos(th), r * np.sin(th), 0 * th]) for r in (0.5, 1.0, 1.5)]
        self.spoke3d = [np.array([[0, 0, 0], [1.5 * np.cos(a_), 1.5 * np.sin(a_), 0]]) for a_ in np.radians(np.arange(0, 360, 30))]
        self.ring = LineCollection([], lw=0.8, zorder=0.5); ax.add_collection(self.ring)
        self.spoke = LineCollection([], lw=0.8, zorder=0.5); ax.add_collection(self.spoke)
        self.eml, = ax.plot([], [], color=(1, 1, 1, 0.22), lw=0.9, zorder=0.6)
        self.lpt = ax.scatter([], [], marker="+", s=90, lw=1.5, color=S.WARN, zorder=6.5)
        self.lpt_txt = [ax.text(0, 0, n_, color=S.WARN, fontsize=10, fontweight="semibold", ha="center", va="top", path_effects=[S.HALO], zorder=6.5)
                        for n_ in ("L1", "L2")]
        self.ghost = [LineCollection([], zorder=z) for z in (1, 3, 5)]
        self.pred = [LineCollection([], zorder=z + 0.1, linestyles=[(0, (3.2, 2.6))]) for z in (1, 3, 5)]
        self.trail = [LineCollection([], zorder=z + 0.2, capstyle="round") for z in (1, 3, 5)]
        for c in self.ghost + self.pred + self.trail:
            ax.add_collection(c)
        self.obs = ax.scatter([], [], s=[], lw=0, zorder=5.4)
        self.fam = LineCollection([], zorder=5.5, capstyle="round"); ax.add_collection(self.fam)
        self.mem, = ax.plot([], [], color=S.SUN, lw=2.6, zorder=5.6, solid_capstyle="round")
        self.fam_txt = ax.text(0, 0, "", color="#e8eaed", fontsize=12, fontweight="medium", ha="left", va="center", path_effects=[S.HALO], zorder=7)
        self.reach, = ax.plot([], [], color="#e8eaed", lw=1.3, zorder=6.2)
        self.reach_cap = ax.scatter([], [], marker="_", s=120, lw=1.4, color="#e8eaed", zorder=6.2)
        self.reach_txt = [ax.text(0, 0, "", color="#e8eaed", fontsize=12, fontweight="medium", ha="left", va="center", path_effects=[S.HALO], zorder=7)
                          for _ in range(2)]
        blank = np.zeros((4, 4, 4))
        self.img = {b: ax.imshow(blank, extent=(0, 1, 0, 1), interpolation="bilinear", zorder=2) for b in ("earth", "moon")}
        ax.set_xlim(0, W); ax.set_ylim(0, H)
        self.lab = {b: ax.text(0, 0, b.capitalize(), color=c, fontsize=11, fontweight="medium", ha="center", va="top", path_effects=[S.HALO], zorder=7)
                    for b, c in (("earth", S.ACCENT), ("moon", "#cfd6dd"))}
        self.sun_ar = ax.annotate("", xy=(0, 0), xytext=(0, 0), zorder=7,
                                  arrowprops=dict(arrowstyle="-|>", color=S.SUN, lw=1.6, mutation_scale=14))
        self.sun_txt = ax.text(0, 0, "Sun", color=S.SUN, fontsize=10, fontweight="medium", ha="center", va="center", path_effects=[S.HALO], zorder=7)
        self.glow = ax.scatter([0], [0], s=[520], color=[(1, 0.95, 0.75, 0.16)], lw=0, zorder=5.8)
        self.head = ax.scatter([0], [0], s=[70], color="w", edgecolor=BG, lw=0.8, zorder=5.9)
        self.head_txt = ax.text(0, 0, "Chang'e 6", color="w", fontsize=11.5, fontweight="semibold", ha="left", va="bottom", path_effects=[S.HALO], zorder=7)
        # ---- fixed text
        t = self.fig.text
        self.hdr = [t(0.018, 0.950, "CHANG'E 6 ORBITER  ·  2024-083A", color="#e8eaed", fontsize=30, fontfamily=DISPLAY, va="center"),
                    t(0.018, 0.909, "", color=S.FGDIM, fontsize=12.5, va="center")]
        self.date = t(0.982, 0.950, "", color="#e8eaed", fontsize=34, fontfamily=DISPLAY, va="center", ha="right")
        self.hud_l = t(0.918, 0.905, "Moon\nEarth\npositions measured\npasses behind the Moon", color=S.FGDIM, fontsize=11.5,
                       va="top", ha="right", linespacing=1.55)
        self.hud = t(0.982, 0.905, "", color="#d6dbe0", fontsize=11.5, fontweight="medium", va="top", ha="right", linespacing=1.55)
        self.note = t(0.982, 0.765, "", color=S.SUN, fontsize=12, fontweight="medium", va="center", ha="right")
        box = dict(boxstyle="round,pad=0.5", facecolor=(0.02, 0.03, 0.045, 0.62), edgecolor="none")
        self.cap = t(0.5, 0.165, "", color="#f4f5f7", fontsize=19, fontweight="medium", va="center", ha="center", bbox=box,
                     visible=False)
        self.cap_zh = t(0.5, 0.112, "", color="#e6e9ec", fontsize=18.5, va="center", ha="center", visible=False,
                        bbox=box, **({"fontfamily": self.zh} if self.zh else {}))
        self.foot = [t(0.018, 0.018, "Astrometry: asteroid-observing community (MPC) · orbit: independent fit, not official data",
                       color=(0.62, 0.66, 0.70, 0.85), fontsize=9, va="center"),
                     t(0.982, 0.018, "Illustration: Mickey", color=S.FG, fontsize=10, fontweight="medium", va="center", ha="right")]
        # title and end cards
        self.title = [t(0.5, 0.815, "CHANG'E 6 ORBITER", color="#f4f5f7", fontsize=100, fontfamily=DISPLAY, va="center", ha="center"),
                      t(0.5, 0.712, "one year on the figure-8", color="#e8eaed", fontsize=30, fontweight="light", va="center",
                        ha="center"),
                      t(0.5, 0.660, "2025 Dec 12 – 2026 Dec 12", color=S.SUN, fontsize=18, fontweight="medium", va="center",
                        ha="center")]
        self.end = [t(0.5, 0.905, "ONE YEAR ON THE FIGURE-8", color="#f4f5f7", fontsize=64, fontfamily=DISPLAY, va="center",
                      ha="center"),
                    t(0.5, 0.832, "", color=S.SUN, fontsize=16, fontweight="medium", va="center", ha="center"),
                    t(0.5, 0.185, "", color="#cfd6dd", fontsize=12.5, fontweight="light", va="center", ha="center", linespacing=1.7)]
        for o in self.title + self.end:
            o.set_path_effects([S.HALO])
        self._timeline()
        self._chapter()

    # ---- thin timeline: months, observing nights, passes behind the Moon
    def _timeline(self):
        import matplotlib.dates as md
        sc, S = self.sc, self.S
        ax = self.tl = self.fig.add_axes([0.06, 0.048, 0.88, 0.026])
        ax.set_facecolor((0.03, 0.04, 0.055, 0.88))
        n2 = self.n2 = lambda j: md.date2num(V.tt(j).utc.datetime)  # noqa: E731
        ax.set_xlim(n2(sc["jd"][0]), n2(sc["t_end"]) + 0.5); ax.set_ylim(0, 1)
        self.tl_obs = ax.vlines([n2(x) for x in sc["obs_tt"]], 0.42, 1.0, color=(0.48, 0.85, 0.48, 0.9), lw=1.6)
        self.tl_pass = ax.vlines([n2(x) for x in sc["passes"][1:]], 0.0, 0.36, color=(1, 0.84, 0.31, 0.75), lw=1.0)
        ax.vlines([n2(sc["t_fly"])], 0, 1, color=S.WARN, lw=2.0)
        self.cursor = ax.axvline(n2(sc["tf"][0]), color="w", lw=1.4, zorder=4)
        ax.xaxis.set_major_locator(md.MonthLocator()); ax.xaxis.set_major_formatter(md.DateFormatter("%b"))
        ax.tick_params(labelsize=9, colors=S.FGDIM, length=2.5, pad=2); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_edgecolor("#2a323c")
        self.tl_txt = self.fig.text(0.94, 0.089, "green = nights with observations · yellow = passes behind the Moon · orange = flyby",
                                    color=self.S.FGDIM, fontsize=8.8, va="center", ha="right")

    # ---- "why an 8": 2D overlays above a dimmed 3D scene
    def _chapter(self):
        from matplotlib.patches import Rectangle
        S, sc, fig = self.S, self.sc, self.fig
        CR, ZC, YC, MOONC = (1.0, 0.97, 0.86), "#ce93d8", S.OK, "#cfd6dd"
        self.tl.set_zorder(3)                                              # the timeline stays above the dimming layer
        self.dim = fig.add_axes([0, 0, 1, 1], zorder=1); self.dim.axis("off"); self.dim.set_xlim(0, 1); self.dim.set_ylim(0, 1)
        self.dim_rect = self.dim.add_patch(Rectangle((0, 0), 1, 1, color=BG, alpha=0.0))
        self.dim.set_visible(False)
        reg = {1: [], 2: [], 3: [], 4: [], 0: []}                          # (artist, base alpha) per scene; 0 = whole chapter
        axs = {1: [], 2: [], 3: [], 4: []}

        def R(k, art, base=1.0):
            reg[k].append((art, base)); return art

        def panel(k, rect, xl, yl):
            ax = fig.add_axes(rect, zorder=2); ax.set_xlim(*xl); ax.set_ylim(*yl); ax.axis("off"); ax.set_visible(False)
            axs[k].append(ax); return ax

        def ftext(k, x, y, txt, base=1.0, **kw):
            return R(k, fig.text(x, y, txt, visible=False, **kw), base)
        R(0, ftext(0, 0.5, 0.937, "WHY A FIGURE-8?", fontsize=40, fontfamily=DISPLAY, color="#f4f5f7", ha="center", va="center"))
        # -- scene 1: the 8 and its two motions (the CR3BP member, one period)
        L = sc["ch"]["lis"]; nT = len(L["y"]); tt = np.linspace(0, 1, nT)
        self.r8 = (0.25, 0.40, 0.10, 0.46); self.rz = (0.39, 0.40, 0.36, 0.46); self.ry = (0.25, 0.215, 0.10, 0.165)
        a8 = panel(1, self.r8, (-0.36, 0.36), (-0.92, 0.92))
        az = panel(1, self.rz, (-0.02, 1.02), (-0.92, 0.92))
        ay = panel(1, self.ry, (-0.36, 0.36), (1.02, -0.02))
        for ax_ in (a8, az):
            R(1, ax_.axhline(0, color="w", lw=0.8), 0.10)
        R(1, a8.axvline(0, color="w", lw=0.8), 0.10); R(1, ay.axvline(0, color="w", lw=0.8), 0.10)
        R(1, a8.plot(L["y"], L["z"], color=CR, lw=1.0)[0], 0.22)
        R(1, az.plot(tt, L["z"], color=ZC, lw=1.0)[0], 0.30)
        R(1, ay.plot(L["y"], tt, color=YC, lw=1.0)[0], 0.30)
        self.l8 = R(1, a8.plot([], [], color=CR, lw=2.8, solid_capstyle="round")[0])
        self.lz = R(1, az.plot([], [], color=ZC, lw=2.6, solid_capstyle="round")[0])
        self.ly = R(1, ay.plot([], [], color=YC, lw=2.6, solid_capstyle="round")[0])
        R(1, a8.scatter([0], [0], s=70, color=MOONC, zorder=4))
        R(1, a8.text(0.03, -0.07, "Moon", color=MOONC, fontsize=11, fontweight="medium", va="top"))
        self.d8 = R(1, a8.scatter([0], [0], s=110, color="w", edgecolor=BG, lw=1.0, zorder=6))
        self.dz = R(1, az.scatter([0], [0], s=90, color=ZC, edgecolor=BG, lw=1.0, zorder=6))
        self.dy = R(1, ay.scatter([0], [0], s=90, color=YC, edgecolor=BG, lw=1.0, zorder=6))
        R(1, az.text(0.0, 0.98, "up and down · once per revolution", transform=az.transAxes, color=ZC, fontsize=15,
                     fontweight="medium", va="top"))
        for f_, lab in ((0, "0"), (0.5, "13.4 d"), (1.0, "26.8 d")):
            R(1, az.text(f_, -0.90, lab, color=S.FGDIM, fontsize=11, ha="center", va="bottom"))
        ftext(1, self.ry[0] + self.ry[2] + 0.02, self.ry[1] + 0.5 * self.ry[3], "side to side · twice per revolution", color=YC,
              fontsize=15, fontweight="medium", va="center")
        ftext(1, self.r8[0] + 0.5 * self.r8[2], self.r8[1] + self.r8[3] + 0.012, "seen along the Earth–Moon line",
              color=S.FGDIM, fontsize=12, ha="center", va="bottom")
        self.ov = fig.add_axes([0, 0, 1, 1], zorder=2.5); self.ov.axis("off"); self.ov.set_xlim(0, 1); self.ov.set_ylim(0, 1)
        self.ov.set_visible(False); axs[1].append(self.ov)
        self.cz = R(1, self.ov.plot([], [], color=ZC, lw=1.1, ls=(0, (3, 3)))[0], 0.8)
        self.cy = R(1, self.ov.plot([], [], color=YC, lw=1.1, ls=(0, (3, 3)))[0], 0.8)
        # -- scene 2: the sky around the Moon, from the geocentre (fitted track)
        K = sc["ch"]["sky"]
        ak = panel(2, (0.4058, 0.18, 0.1884, 0.67), (-32, 32), (-64, 64))
        for b_ in (-45, -30, -15, 15, 30, 45):
            R(2, ak.axhline(b_, color="w", lw=0.6), 0.05)
        for l_ in (-30, -15, 15, 30):
            R(2, ak.axvline(l_, color="w", lw=0.6), 0.05)
        R(2, ak.axhline(0, color="w", lw=1.0), 0.28); R(2, ak.axvline(0, color="w", lw=0.6), 0.10)
        R(2, ak.plot(K["all_l"], K["all_b"], color=S.ACCENT, lw=0.7)[0], 0.20)
        self.kl = R(2, ak.plot([], [], color=CR, lw=2.6, solid_capstyle="round")[0])
        self.kd = R(2, ak.scatter([], [], s=34, color="w", edgecolor=BG, lw=0.6, zorder=5))
        self.kh = R(2, ak.scatter([0], [0], s=130, color="w", edgecolor=BG, lw=1.0, zorder=7))
        R(2, ak.scatter([0], [0], s=520, color=MOONC, zorder=6), 0.18)
        R(2, ak.scatter([0], [0], s=170, color=MOONC, zorder=6))
        R(2, ak.text(2.2, -2.5, "Moon", color=MOONC, fontsize=12, fontweight="medium", va="top"))
        R(2, ak.text(31, 1.2, "the Moon's path", color=S.FGDIM, fontsize=11, ha="right", va="bottom"))
        bm, lm = K["bmax"], K["lmax"]
        R(2, ak.plot([27, 27], [0, bm], color="w", lw=1.1)[0], 0.7); R(2, ak.plot([25.5, 28.5], [bm, bm], color="w", lw=1.1)[0], 0.7)
        R(2, ak.text(28.5, 0.5 * bm, f"{bm:.0f}°", color="w", fontsize=13, fontweight="medium", va="center"))
        R(2, ak.plot([-lm, lm], [60, 60], color="w", lw=1.1)[0], 0.7)
        R(2, ak.text(0, 61.5, f"±{lm:.0f}°", color="w", fontsize=13, fontweight="medium", ha="center", va="bottom"))
        self.klab = [R(2, ak.text(l_ + 2.0, b_, lab, color=S.FGDIM, fontsize=10.5, va="center"))
                     for k_, (l_, b_, lab) in enumerate(zip(K["day_l"], K["day_b"], K["day_lab"])) if k_ % 7 == 0]
        self.klab_t = [K["day_t"][k_] for k_ in range(len(K["day_t"])) if k_ % 7 == 0]
        ftext(2, 0.5, 0.875, "the sky around the Moon, seen from the Earth · one revolution, one dot per day", color=S.FGDIM,
              fontsize=13, ha="center", va="bottom")
        # -- scene 4: the night sky at scale, all-sky view from a mid-latitude site
        N = sc["ch"]["night"]
        an = panel(4, (0.3031, 0.17, 0.3938, 0.70), (-1.30, 1.30), (-1.30, 1.30))
        tha = np.linspace(0, 2 * np.pi, 361)
        R(4, an.fill(np.cos(tha), np.sin(tha), color="#0a1222", zorder=0)[0], 1.0)
        R(4, an.plot(np.cos(tha), np.sin(tha), color="w", lw=1.4)[0], 0.55)
        for r_ in (1 / 3, 2 / 3):
            R(4, an.plot(r_ * np.cos(tha), r_ * np.sin(tha), color="w", lw=0.6)[0], 0.07)
        R(4, an.plot([0], [0], "+", color="w", ms=9, mew=1.0)[0], 0.5)
        R(4, an.text(0.03, 0.035, "zenith", color=S.FGDIM, fontsize=10, va="bottom"))
        for lab, (x_, y_) in (("N", (0, 1.08)), ("S", (0, -1.08)), ("E", (-1.08, 0)), ("W", (1.08, 0))):
            R(4, an.text(x_, y_, lab, color="#e8eaed", fontsize=14, fontweight="semibold", ha="center", va="center"))
        self.n_st = R(4, an.scatter([], [], s=[], color="w", lw=0, zorder=1), 0.75)
        self.n_lo = R(4, an.plot([], [], color=CR, lw=2.4, solid_capstyle="round", zorder=4)[0])
        self.n_lob = R(4, an.plot([], [], color=CR, lw=1.2, ls=(0, (3, 3)), zorder=2)[0], 0.38)
        self.n_pm = R(4, an.plot([], [], color=MOONC, lw=1.0, zorder=3)[0], 0.45)
        self.n_pc = R(4, an.plot([], [], color="w", lw=1.0, zorder=3)[0], 0.45)
        self.n_mg = R(4, an.scatter([0], [0], s=420, color=MOONC, zorder=5), 0.22)
        self.n_m = R(4, an.scatter([0], [0], s=46, color="#f2f4f6", zorder=6))
        self.n_c = R(4, an.scatter([0], [0], s=110, color="w", edgecolor=BG, lw=1.0, zorder=7))
        self.n_mt = R(4, an.text(0, 0, "Moon", color=MOONC, fontsize=12, fontweight="medium", ha="center", va="top", path_effects=[S.HALO], zorder=8))
        self.n_ct = R(4, an.text(0, 0, "Chang'e 6", color="w", fontsize=12, fontweight="semibold", ha="left", va="center", path_effects=[S.HALO], zorder=8))
        ftext(4, 0.5, 0.875, "the night sky at true scale · all-sky view looking up from 40° N · circle = horizon", color=S.FGDIM,
              fontsize=13, ha="center", va="bottom")
        self.n_clock = ftext(4, 0.722, 0.70, "", color="#f4f5f7", fontsize=34, fontfamily=DISPLAY, ha="left", va="center")
        ftext(4, 0.722, 0.655, "local time · night of 2026 Sep 27–28", color=S.FGDIM, fontsize=12.5, ha="left", va="center")
        ftext(4, 0.722, 0.50, "the 8: 112° tall, 38° wide\nthe Moon's disc: 0.5° (drawn larger)\ndashed: below the horizon", color="#cfd6dd",
              fontsize=12.5, ha="left", va="center", linespacing=1.7)
        ftext(4, 0.278, 0.50, "stars to magnitude 4.5\nthin lines: paths of the Moon\nand of Chang'e 6 that night", color=S.FGDIM,
              fontsize=12, ha="right", va="center", linespacing=1.7)
        # -- scene 3: three tilted circles that fold into 8s together (directions from the Earth's centre, unit sphere)
        from matplotlib.collections import LineCollection
        self.three = []
        ring = np.column_stack([np.cos(tha), np.sin(tha), 0 * tha])
        for xc, col, ttl, subs, foot, refn, eqn in zip(
                (0.215, 0.50, 0.785), (S.SUN, S.ACCENT, CR), ("SUN", "BEIDOU IGSO", "CHANG'E 6"),
                (("on the sky · tilted 23.4° to the equator", "view turning with the mean Sun · once a year"),
                 ("round the Earth · orbit tilted 55°", "view turning with the Earth · once a day"),
                 (f"on the sky · orbit tilted {sc['ch']['sky']['tilt']:.0f}° to the Moon's", "view turning with the Moon · once a month")),
                ("the analemma · lopsided loops", "its ground track · equal loops", "around the Moon · equal loops"),
                ("mean Sun", "a point on the equator", "Moon"), ("equator", "equator", "the Moon's orbit plane")):
            ax = panel(3, (xc - 0.135, 0.235, 0.27, 0.56), (-1.2, 1.2), (-1.4, 1.4))
            R(3, ax.fill(np.cos(tha), np.sin(tha), color="#0a1222", zorder=0)[0], 0.9)
            R(3, ax.plot(np.cos(tha), np.sin(tha), color="w", lw=0.9)[0], 0.30)
            eqf = R(3, ax.plot([], [], color="w", lw=0.9, zorder=2)[0], 0.45); eqb = R(3, ax.plot([], [], color="w", lw=0.9, zorder=1)[0], 0.12)
            R(3, ax.scatter([0], [0], s=40, color=S.ACCENT, zorder=3), 0.9)
            lcb = ax.add_collection(LineCollection([], zorder=2, capstyle="round")); lcf = ax.add_collection(LineCollection([], zorder=5, capstyle="round"))
            reg[3].append((lcb, None)); reg[3].append((lcf, None))
            dot = R(3, ax.scatter([0], [0], s=120, color=col, edgecolor=BG, lw=1.0, zorder=7))
            refd = R(3, ax.scatter([0], [0], s=90, facecolor=MOONC if refn == "Moon" else "none", edgecolor=MOONC, lw=1.6, zorder=6))
            reft = R(3, ax.text(0, 0, refn, color=MOONC, fontsize=11, ha="center", va="top", path_effects=[S.HALO], zorder=8))
            R(3, ax.text(0, -1.30, eqn, color=S.FGDIM, fontsize=10.5, ha="center", va="center"), 0.9)
            ftext(3, xc, 0.865, ttl, fontsize=30, fontfamily=DISPLAY, color="#f4f5f7", ha="center", va="bottom")
            sub = ftext(3, xc, 0.84, subs[0], color=S.FGDIM, fontsize=12.5, ha="center", va="center")
            ft = fig.text(xc, 0.212, foot, color=col, fontsize=13, fontweight="medium", ha="center", va="center", visible=False)
            self.three.append(dict(ax=ax, eqf=eqf, eqb=eqb, lcb=lcb, lcf=lcf, dot=dot, refd=refd, reft=reft, sub=sub, subs=subs, foot=ft,
                                   col=matplotlib_rgb(col)))
        self.ring3 = ring
        self.ch_reg, self.ch_axs = reg, axs

    def _draw_chapter(self, i):
        sc = self.sc
        da = float(sc["dim_a"][i])
        self.dim.set_visible(da > 0.003); self.dim_rect.set_alpha(da)
        al = {0: min(1.0, da / 0.97), 1: float(sc["s1_a"][i]), 2: float(sc["s2_a"][i]), 3: float(sc["s3_a"][i]),
              4: float(sc["s4_a"][i])}
        for k, lst in self.ch_reg.items():
            vis = al[k] > 0.003
            for ax_ in self.ch_axs.get(k, []):
                ax_.set_visible(vis)
            for art, base in lst:
                art.set_visible(vis)
                if vis and base is not None:
                    art.set_alpha(base * al[k])
        if al[1] > 0.003:                                                  # the 8 and its two motions
            L = sc["ch"]["lis"]; nT = len(L["y"]); tt = np.linspace(0, 1, nT)
            p = float(sc["s1_p"][i]); f = p % 1.0
            k = nT if p >= 1.0 else max(int(f * (nT - 1)) + 1, 1)
            self.l8.set_data(L["y"][:k], L["z"][:k]); self.lz.set_data(tt[:k], L["z"][:k]); self.ly.set_data(L["y"][:k], tt[:k])
            yd, zd = np.interp(f, tt, L["y"]), np.interp(f, tt, L["z"])
            self.d8.set_offsets([[yd, zd]]); self.dz.set_offsets([[f, zd]]); self.dy.set_offsets([[yd, f]])
            x8 = self.r8[0] + (yd + 0.36) / 0.72 * self.r8[2]; y8 = self.r8[1] + (zd + 0.92) / 1.84 * self.r8[3]
            xz = self.rz[0] + (f + 0.02) / 1.04 * self.rz[2]
            yy = self.ry[1] + (1.02 - f) / 1.04 * self.ry[3]
            self.cz.set_data([x8, xz], [y8, y8]); self.cy.set_data([x8, x8], [y8, yy])
        if al[2] > 0.003:                                                  # the sky around the Moon
            K = sc["ch"]["sky"]; p = float(sc["s2_p"][i])
            tc = K["t"][0] + p * (K["t"][-1] - K["t"][0])
            m = K["t"] <= tc
            self.kl.set_data(K["l"][m], K["b"][m])
            self.kh.set_offsets([[np.interp(tc, K["t"], K["l"]), np.interp(tc, K["t"], K["b"])]])
            md = K["day_t"] <= tc
            self.kd.set_offsets(np.column_stack([K["day_l"][md], K["day_b"][md]]) if md.any() else np.empty((0, 2)))
            for txt, t_ in zip(self.klab, self.klab_t):
                txt.set_visible(bool(t_ <= tc))
        if al[4] > 0.003:                                                  # one night at 40 N, all-sky
            N = sc["ch"]["night"]; j = int(round(float(sc["s4_p"][i]) * (len(N["t"]) - 1)))
            lat = np.radians(N["lat"]); lst, site = N["lst"][j], N["site"][j]
            xs, ys = fish(*enu(N["stars"], lst, lat))
            up = xs * xs + ys * ys < 1.0
            self.n_st.set_offsets(np.column_stack([xs[up], ys[up]])); self.n_st.set_sizes(1.5 + 2.6 * (4.6 - N["smag"][up]) ** 1.6)
            alt, az = enu((N["loc_c"] @ N["R"][j]) * N["loc_r"][:, None] - site, lst, lat)
            lx, ly = fish(alt, az)
            self.n_lo.set_data(np.where(alt >= 0, lx, np.nan), np.where(alt >= 0, ly, np.nan))
            self.n_lob.set_data(np.where((alt < 0.5) & (alt > -25), lx, np.nan), np.where((alt < 0.5) & (alt > -25), ly, np.nan))
            sl_ = slice(0, j + 1)
            pmx, pmy = fish(*enu(N["moon"][sl_] - N["site"][sl_], N["lst"][sl_], lat))
            pcx, pcy = fish(*enu(N["ce6"][sl_] - N["site"][sl_], N["lst"][sl_], lat))
            self.n_pm.set_data(pmx, pmy); self.n_pc.set_data(pcx, pcy)
            self.n_mg.set_offsets([[pmx[-1], pmy[-1]]]); self.n_m.set_offsets([[pmx[-1], pmy[-1]]]); self.n_c.set_offsets([[pcx[-1], pcy[-1]]])
            self.n_mt.set_position((pmx[-1], pmy[-1] - 0.06)); self.n_ct.set_position((pcx[-1] + 0.06, pcy[-1]))
            self.n_clock.set_text(N["clock"][j])
        if al[3] > 0.003:                                                  # three tilted circles fold into 8s
            q, s3 = float(sc["s3_q"][i]), float(sc["s3_s"][i])
            az, el = np.radians(sc["s3_cam"][i]); fa3 = float(sc["s3_f"][i])
            cdir = np.array([np.cos(el) * np.cos(az), np.cos(el) * np.sin(az), np.sin(el)])
            rr = np.cross(-cdir, [0, 0, 1.0]); rr /= np.linalg.norm(rr); uu = np.cross(rr, -cdir)
            eq = self.ring3; ed = eq @ cdir
            for pn, d in zip(self.three, sc["ch"]["three"]):
                k1 = int(np.searchsorted(d["cyc"], q)); k0 = int(np.searchsorted(d["cyc"], q - 1.45))
                cyc = np.append(d["cyc"][k0:k1], q)
                thn = np.interp(q, d["cyc"], d["th"])
                rho = np.vstack([d["rho"][k0:k1], [np.interp(q, d["cyc"], d["rho"][:, c_]) for c_ in range(3)]])
                ph = (1 - s3) * (np.append(d["th"][k0:k1], thn) - d["th_ref"])
                P = np.column_stack([np.cos(ph) * rho[:, 0] - np.sin(ph) * rho[:, 1], np.sin(ph) * rho[:, 0] + np.cos(ph) * rho[:, 1], rho[:, 2]])
                xy = np.column_stack([P @ rr, P @ uu]); dep = P @ cdir
                seg = np.stack([xy[:-1], xy[1:]], 1); front = 0.5 * (dep[:-1] + dep[1:]) >= 0
                age = np.clip((q - 0.5 * (cyc[:-1] + cyc[1:])) / 1.45, 0, 1)
                a_ = (0.12 + 0.88 * (1 - age) ** 0.7) * al[3]
                colf = np.column_stack([np.tile(pn["col"], (len(seg), 1)), a_])
                pn["lcf"].set_segments(seg[front]); pn["lcf"].set_color(colf[front]); pn["lcf"].set_linewidth(1.2 + 1.8 * (1 - age[front]))
                colb = colf.copy(); colb[:, 3] *= 0.55          # the far side shows through the sphere
                pn["lcb"].set_segments(seg[~front]); pn["lcb"].set_color(colb[~front]); pn["lcb"].set_linewidth(1.2)
                for lc_ in (pn["lcf"], pn["lcb"]):
                    lc_.set_visible(True)
                pn["dot"].set_offsets([xy[-1]]); pn["dot"].set_alpha(al[3] * (1.0 if dep[-1] >= 0 else 0.6))
                pr = (1 - s3) * (thn - d["th_ref"]); ref = np.array([np.cos(pr), np.sin(pr), 0.0])
                rx, ry = ref @ rr, ref @ uu
                pn["refd"].set_offsets([[rx, ry]]); pn["refd"].set_alpha(al[3] * (1.0 if ref @ cdir >= 0 else 0.55))
                pn["reft"].set_position((rx, ry - 0.09)); pn["reft"].set_alpha(al[3] * (0.9 if ref @ cdir >= 0 else 0.5))
                ex, ey = eq @ rr, eq @ uu
                pn["eqf"].set_data(np.where(ed >= 0, ex, np.nan), np.where(ed >= 0, ey, np.nan))
                pn["eqb"].set_data(np.where(ed < 0, ex, np.nan), np.where(ed < 0, ey, np.nan))
                pn["sub"].set_text(pn["subs"][0] if s3 < 0.03 else pn["subs"][1])
                pn["foot"].set_visible(fa3 > 0.003); pn["foot"].set_alpha(fa3 * al[3])
        else:
            for pn in self.three:
                pn["foot"].set_visible(False); pn["lcf"].set_visible(False); pn["lcb"].set_visible(False)

    # ---- display frame
    def to_disp(self, rot, th, dm, i):
        sc = self.sc; s = sc["s"][i]
        if s >= 1.0:
            return rot
        phi = (1 - s) * (th - sc["th_ref"])
        c, sn = np.cos(phi), np.sin(phi)
        k = (dm / A_EM) ** (1 - s)
        return np.column_stack([(c * rot[:, 0] - sn * rot[:, 1]) * k, (sn * rot[:, 0] + c * rot[:, 1]) * k, rot[:, 2] * k])

    def camera(self, i, moon):
        az, el, D, tw = self.sc["cam"][i]
        az, el = np.radians(az), np.radians(el)
        T = tw * moon
        C = T + D * np.array([np.cos(el) * np.cos(az), np.cos(el) * np.sin(az), np.sin(el)])
        f = (T - C) / np.linalg.norm(T - C)
        r = np.cross(f, [0, 0, 1.0]); r /= np.linalg.norm(r)
        return C, r, np.cross(r, f), f

    def project(self, P, cam):
        C, r, u, f = cam
        q = np.atleast_2d(P) - C
        z = q @ f
        zz = np.where(z > 0.004, z, np.nan)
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
        k = int(round(min(spin_deg, 360.0) / 360 * self.tex_e.shape[1]))
        if k < 2:
            return self.tex_e, self.tex_n
        if k not in self._blur:
            def box(t):
                c = np.cumsum(np.concatenate([t[:, -k:], t, t[:, :k]], 1), 1)
                return ((c[:, k:] - c[:, :-k]) / k)[:, k // 2: k // 2 + t.shape[1]]
            self._blur = {k: (box(self.tex_e), box(self.tex_n))}
        return self._blur[k]

    # ---- one frame
    def draw(self, i):
        """Frame i -> {language: uint8 RGB array at the output resolution}."""
        sc, S = self.sc, self.S
        s, t, sec = sc["s"][i], sc["tf"][i], sc["sec"][i]
        phi = (1 - s) * (sc["thf"][i] - sc["th_ref"])
        Mp = M3(phi)
        kf = (sc["dmf"][i] / A_EM) ** (1 - s)
        moon = Mp @ np.array([1.0, 0, 0]) * kf
        cam = self.camera(i, moon)
        C, r, u, f = cam
        sun = Mp @ sc["sun"][i]
        p = (Mp @ sc["pos"][i]) * kf
        # stars (fixed to the stars: they stand still while s = 0 and drift once the frame turns)
        srot = sc["stars"] @ sc["R"][i].T @ Mp.T
        zc = srot @ f
        m = zc > 0.2
        xy = np.column_stack([CX + F * (srot[m] @ r) / zc[m], CY + F * (srot[m] @ u) / zc[m]])
        self.stars.set_offsets(xy); self.stars.set_sizes(0.6 + 5.0 * sc["star_mag"][m] ** 3); self.stars.set_alpha(0.55)
        # reference geometry: the Moon's orbit; spokes and libration points belong to the rotating frame
        self.ring.set_segments([self.project(g, cam)[0] for g in self.ring3d])
        self.ring.set_color([(1, 1, 1, 0.05 + 0.02 * s), (1, 1, 1, 0.13 - 0.06 * s), (1, 1, 1, 0.05 + 0.02 * s)])
        self.spoke.set_segments([self.project(g, cam)[0] for g in self.spoke3d]); self.spoke.set_color((1, 1, 1, 0.045 * s * s))
        e2, _ = self.project(np.array([[0, 0, 0], [1.1678, 0, 0]]), cam)
        self.eml.set_data(e2[:, 0], e2[:, 1]); self.eml.set_alpha(0.22 * s * s)
        l2, _ = self.project(np.array([[0.8491, 0, 0], [1.1678, 0, 0]]), cam)
        apart = bool(np.all(np.isfinite(l2)) and np.hypot(*(l2[1] - l2[0])) > 110 and s > 0.98)
        self.lpt.set_offsets(l2 if apart else np.full((2, 2), -100.0))
        for tx, q in zip(self.lpt_txt, l2):
            tx.set_visible(apart); tx.set_position((q[0], q[1] - 10) if apart else (-100, -100))
        # bodies
        pe, ze = self.project([0, 0, 0], cam); pm, zm = self.project(moon, cam)
        depth = dict(earth=ze[0], moon=zm[0])
        far = "earth" if ze[0] > zm[0] else "moon"
        g = sc["gmst"][i]
        Rz = np.array([[np.cos(g), np.sin(g), 0], [-np.sin(g), np.cos(g), 0], [0, 0, 1]])
        te, tn = self.earth_tex(sc["spin"][i])
        scale = 1.0 / (A_EM ** (1 - s) * sc["dmf"][i] ** s)               # km -> display units
        spec = dict(earth=(te, R_E * scale, pe[0], Rz @ sc["R"][i].T @ Mp.T, tn),
                    moon=(self.tex_m, R_M * scale, pm[0], np.diag([-1.0, -1.0, 1.0]) @ Mp.T, None))
        rpx, ctr = {}, {}
        for b, (tex, rad, c2, B, night) in spec.items():
            vis = bool(depth[b] > 0.004 and np.all(np.isfinite(c2)))
            rpx[b] = max(F * rad / depth[b], MIN_PX[b]) if vis else 0.0
            vis = vis and rpx[b] < 700 and -rpx[b] < c2[0] < W + rpx[b] and -rpx[b] < c2[1] < H + rpx[b]
            ctr[b] = c2
            self.img[b].set_visible(vis); self.lab[b].set_visible(vis)
            if vis:
                im, half = self.sprite(tex, rpx[b] * self.ss, cam, B, sun, night, ambient=0.05 if b == "moon" else 0.03)
                half /= self.ss                                            # sprite pixels -> layout units
                self.img[b].set_data(im); self.img[b].set_extent((c2[0] - half, c2[0] + half, c2[1] - half, c2[1] + half))
                self.img[b].set_zorder(2 if b == far else 4)
                self.lab[b].set_position((c2[0], c2[1] - rpx[b] - 6))
        self.ax.set_xlim(0, W); self.ax.set_ylim(0, H)
        # Sun arrow at the Earth
        ok = False
        if depth["earth"] > 0.05 and rpx["earth"] > 0:
            L0 = rpx["earth"] / F * depth["earth"] * 1.35
            L1 = L0 + 0.17 * min(1.0, depth["earth"] / 2.2 + 0.25)
            a2, _ = self.project(np.array([L0 * sun, L1 * sun]), cam)
            ok = bool(np.all(np.isfinite(a2)) and np.hypot(*(a2[1] - a2[0])) > 14)
            if ok:
                self.sun_ar.xy = a2[1]; self.sun_ar.set_position(a2[0])
                self.sun_txt.set_position(a2[1] + 16 * (a2[1] - a2[0]) / np.hypot(*(a2[1] - a2[0])))
        self.sun_ar.set_visible(ok); self.sun_txt.set_visible(ok)
        # track
        k = int(np.searchsorted(sc["jd"], t, side="right"))
        P = np.vstack([self.to_disp(sc["rot"][:k], sc["th"][:k], sc["dm"][:k], i), p])
        tt_ = np.concatenate([sc["jd"][:k], [t]]); kd = np.concatenate([sc["kind"][:k], [sc["kind"][min(k, len(sc["kind"]) - 1)]]])
        xy, z = self.project(P, cam)
        seg = np.stack([xy[:-1], xy[1:]], 1)
        zmid = 0.5 * (z[:-1] + z[1:])
        okk = np.all(np.isfinite(seg.reshape(len(seg), -1)), 1) & (np.abs(seg[:, 0, 0] - seg[:, 1, 0]) < 600)
        layer = (zmid < max(ze[0], zm[0])).astype(int) + (zmid < min(ze[0], zm[0])).astype(int)       # 0 far, 1 between, 2 near
        obs = kd[:-1] == 0; prd = kd[:-1] == 3
        age = t - tt_[1:]
        recent = age < TRAIL_D
        lit, ta = sc["lit"][i], sc["trk_a"][i]
        gcol = np.where(obs[:, None], [0.48, 0.85, 0.48, 0.95 * ta], [0.31, 0.76, 0.97, (0.42 + 0.40 * lit) * ta])
        gcol[tt_[1:] < sc["t_fly"], 3] *= 1 - 0.78 * s                      # the way in, before the flyby, steps back
        glw = np.where(obs, 2.1, 1.05 + 0.35 * lit)
        a_tr = np.clip(1 - age / TRAIL_D, 0, 1) ** 1.3
        tcol = np.column_stack([np.ones(len(seg)), 0.97 * np.ones(len(seg)), 0.86 * np.ones(len(seg)), (0.12 + 0.88 * a_tr) * ta])
        for L in range(3):
            mg = okk & (layer == L)
            self.ghost[L].set_segments(seg[mg & ~prd]); self.ghost[L].set_color(gcol[mg & ~prd]); self.ghost[L].set_linewidth(glw[mg & ~prd])
            self.pred[L].set_segments(seg[mg & prd][::2]); self.pred[L].set_color((1.0, 0.72, 0.30, 0.95 * ta)); self.pred[L].set_linewidth(1.7)
            mt = mg & recent & ~prd
            self.trail[L].set_segments(seg[mt]); self.trail[L].set_color(tcol[mt]); self.trail[L].set_linewidth(1.0 + 1.8 * a_tr[mt])
        # observations: a green dot where each position was measured
        no = int(sc["nobs"][i])
        if no:
            to = sc["obs_tt"][:no]
            Po = self.to_disp(np.column_stack([np.interp(to, sc["jd"], sc["rot"][:, c]) for c in range(3)]),
                              np.interp(to, sc["jd"], sc["th"]), np.interp(to, sc["jd"], sc["dm"]), i)
            xo, zo = self.project(Po, cam)
            new = np.clip(1 - (t - to) / max(1.5, 1.2 * abs(sc["rate"][i])), 0, 1)
            self.obs.set_offsets(np.where(np.isfinite(xo), xo, -100)); self.obs.set_sizes(13 + 150 * new ** 2)
            self.obs.set_color(np.column_stack([0.62 + 0.38 * new, np.ones(no), 0.62 + 0.38 * new,
                                                (0.85 + 0.15 * new) * ta * np.where(to < sc["t_fly"], 1 - 0.78 * s, 1.0)]))
        else:
            self.obs.set_offsets(np.empty((0, 2)))
        # head; hidden while a body is in front of it
        h2, zh_ = self.project(p, cam)
        hv = bool(np.all(np.isfinite(h2)))
        for b in ("earth", "moon"):
            if hv and rpx[b] > 0 and zh_[0] > depth[b] and np.hypot(*(h2[0] - ctr[b])) < rpx[b]:
                hv = False
        hidden = hv is False and bool(np.all(np.isfinite(h2)))
        for a_ in (self.glow, self.head, self.head_txt):
            a_.set_visible(hv)
        if hv:
            self.glow.set_offsets(h2); self.head.set_offsets(h2)
            self.head_txt.set_position((h2[0, 0] + 11, h2[0, 1] + 9))
        # the family, growing from L2; then Chang'e 6's member
        Fa = sc["fam"]; fa, fp = sc["fam_a"][i], sc["fam_p"][i]
        if fa > 0.01:
            import matplotlib.cm as cm
            n_m = len(Fa["inc"]); j = int(np.clip(np.floor(fp), 0, n_m - 2)); w = fp - j
            cur = (1 - w) * Fa["curves"][j] + w * Fa["curves"][j + 1]
            inc = (1 - w) * Fa["inc"][j] + w * Fa["inc"][j + 1]; Tm = (1 - w) * Fa["T"][j] + w * Fa["T"][j + 1]
            ghosts = [g_ for g_ in np.interp(np.arange(8, 180, 12.0), Fa["inc"], np.arange(n_m)) if g_ < fp]
            segs = [self.project(Fa["curves"][int(round(g_))], cam)[0] for g_ in ghosts] + [self.project(cur, cam)[0]]
            cols = [cm.turbo(0.08 + 0.84 * Fa["inc"][int(round(g_))] / 180.0)[:3] + (0.50 * fa,) for g_ in ghosts] \
                + [cm.turbo(0.08 + 0.84 * inc / 180.0)[:3] + (fa,)]
            self.fam.set_segments(segs); self.fam.set_color(cols); self.fam.set_linewidth([1.1] * len(ghosts) + [2.4])
            top = cur[np.argmax(cur[:, 2])]
            q2, _ = self.project(top, cam)
            self.fam_txt.set_visible(bool(np.all(np.isfinite(q2))))
            self.fam_txt.set_position((q2[0, 0] + 22, min(q2[0, 1] + 30, H * 0.84)))   # keep clear of the header
            self.fam_txt.set_text(f"tilt {inc:3.0f}° · period {Tm:4.1f} d"); self.fam_txt.set_alpha(float(fa))
        else:
            self.fam.set_segments([]); self.fam_txt.set_visible(False)
        ma = sc["mem_a"][i]
        if ma > 0.01:
            q2, _ = self.project(Fa["mem"], cam)
            self.mem.set_data(q2[:, 0], q2[:, 1]); self.mem.set_alpha(float(0.95 * ma)); self.mem.set_visible(True)
        else:
            self.mem.set_visible(False)
        # the reach out of the Moon's orbit plane
        ra = sc["reach_a"][i]
        if ra > 0.01:
            ap = Fa["mem"][np.argmax(Fa["mem"][:, 2])]
            q3, _ = self.project(np.array([[ap[0], 0, -abs(ap[2])], [ap[0], 0, abs(ap[2])], [ap[0], 0, 0]]), cam)
            self.reach.set_data(q3[:2, 0], q3[:2, 1]); self.reach.set_alpha(float(0.8 * ra)); self.reach.set_visible(True)
            self.reach_cap.set_offsets(q3[:2]); self.reach_cap.set_alpha(float(0.8 * ra))
            for tx, qq, lab in zip(self.reach_txt, (0.5 * (q3[1] + q3[2]), 0.5 * (q3[0] + q3[2])), ("310,000 km above", "310,000 km below")):
                tx.set_visible(True); tx.set_position((qq[0] + 12, qq[1])); tx.set_text(lab); tx.set_alpha(float(ra))
        else:
            self.reach.set_visible(False); self.reach_cap.set_offsets(np.full((2, 2), -100.0))
            for tx in self.reach_txt:
                tx.set_visible(False)
        self._draw_chapter(i)
        # ---- text
        a = sc["act"]; ha = float(sc["hud_a"][i])
        frame = ("geocentric inertial frame · axes fixed to the stars" if s < 0.02 else
                 "the view turns with the Moon…" if s < 0.999 else "Earth–Moon rotating frame · Earth and Moon stay put")
        self.hdr[1].set_text(frame)
        for o in self.hdr + [self.date, self.hud, self.hud_l, self.tl_txt] + self.foot[:1]:
            o.set_alpha(ha)
        self.tl.set_visible(ha > 0.02)
        slow = abs(sc["rate"][i]) < 0.12 and a["flyby"] < sec < a["year"] and not (a["why8"] - 1 < sec < a["why"])
        self.date.set_text(V.utc_str(t, "%Y-%m-%d %H:%M" if slow else "%Y-%m-%d") + " UTC")
        self.hud.set_text(f"{sc['dM'][i]/1e3:,.1f}k km\n{sc['dE'][i]/1e3:,.1f}k km\n{no:d}\n{int(sc['npass'][i]):d}")
        note = "behind the Moon · hidden from Earth" if hidden and s > 0.99 and slow else ("slow motion" if slow else "")
        self.note.set_text(note); self.note.set_alpha(ha)
        self.cursor.set_xdata([self.n2(t)] * 2)
        cap = [(c0, c1, e_, z_) for c0, c1, e_, z_ in sc["caps"] if c0 <= sec <= c1]
        cd = None
        if cap:
            c0, c1, e_, z_ = cap[0]
            cd = (float(np.clip(min(sec - c0, c1 - sec) / 0.45, 0, 1)), e_, z_)
        for o in self.title:
            o.set_alpha(float(sc["title_a"][i]))
        ea = sc["end_a"][i]
        self.end[1].set_text(f"{int(sc['npass'][-1])} passes behind the Moon · {sc['n_obs']} positions from {sc['n_codes']} observatories")
        self.end[2].set_text("Astrometry: the asteroid-observing community, reported through the Minor Planet Center (NEOCP),\n"
                             "and ATLAS archive frames (CATCH / SBN)\n"
                             "Orbit: independent fit (Find_Orb, HPOP, JPL DE440) · not an official trajectory\n"
                             f"Music: {sc['music']}")
        for o, al_ in zip(self.end, ea):
            o.set_alpha(float(al_))
        # ---- draw once without subtitles, then blit each language's subtitles onto a copy
        fd = float(sc["fade"][i])
        self.cap.set_visible(False); self.cap_zh.set_visible(False)
        cv = self.fig.canvas
        cv.draw()
        base = cv.copy_from_bbox(self.fig.bbox)
        rnd = cv.get_renderer()
        out = {}
        for lang in sc["langs"]:
            cv.restore_region(base)
            for o in self._put_caps(lang, cd):
                o.draw(rnd)
            img = np.asarray(cv.buffer_rgba())[..., :3]
            out[lang] = (img.astype(np.float32) * fd).astype(np.uint8) if fd < 0.999 else img.copy()   # fade from / to black
            self.cap.set_visible(False); self.cap_zh.set_visible(False)
        return out

    def _put_caps(self, lang, cd):
        """Set up the subtitle artists of one language (en, zh, both); return those to draw."""
        if not cd:
            return []
        al, e_, z_ = cd
        items = {"en": [(self.cap, e_, (0.5, 0.140))], "zh": [(self.cap_zh, z_, (0.5, 0.140))],
                 "both": [(self.cap, e_, (0.5, 0.165)), (self.cap_zh, z_, (0.5, 0.112))]}[lang]
        for o, txt, pos in items:
            o.set_text(txt); o.set_position(pos); o.set_alpha(al); o.get_bbox_patch().set_alpha(0.62 * al); o.set_visible(True)
        return [o for o, _, _ in items]


_R = None


def _init(sc):
    global _R
    _R = Renderer(sc)


def _frame(i):
    return i, _R.draw(i)


# ------------------------------------------------------------------ audio
def build_audio(out, dur):
    """The music cut: LEAD seconds of silence, [a0, a1) of the source, then [b0, b1) crossfaded in.  One fixed gain
    (peak at -1 dBFS), so the quiet opening stays quiet."""
    import re
    m = MUSIC
    cut = (f"[0:a]atrim={m['a0']}:{m['a1']},asetpts=PTS-STARTPTS,afade=t=in:d={m['fade_in']}[a];"
           f"[0:a]atrim={m['b0']}:{m['b1']},asetpts=PTS-STARTPTS[b];"
           f"[a][b]acrossfade=d={m['xfade']}:c1=tri:c2=tri[c]") if m["b1"] > m["b0"] else \
          f"[0:a]atrim={m['a0']}:{m['a0'] + dur},asetpts=PTS-STARTPTS,afade=t=in:d={m['fade_in']}[c]"
    r = subprocess.run(["ffmpeg", "-hide_banner", "-i", m["src"], "-filter_complex", cut + ";[c]volumedetect[o]", "-map", "[o]",
                        "-f", "null", "-"], capture_output=True, text=True)
    peak = float(re.search(r"max_volume: (-?[0-9.]+) dB", r.stderr).group(1))
    fc = (cut + f";[c]volume={-1.0 - peak:.2f}dB,adelay={int(m['lead'] * 1000)}:all=1,apad=whole_dur={dur},atrim=0:{dur},"
          f"afade=t=out:st={dur - m['fade_out']}:d={m['fade_out']}[o]")
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-i", m["src"], "-filter_complex", fc, "-map", "[o]",
                    "-ar", "48000", "-c:a", "pcm_s16le", str(out)], check=True)
    return peak


def out_name(lang, res):
    return V.PLOTS / f"CE6_anniversary_2026{SUFFIX[lang]}{'_4K' if res == 2160 else ''}.mp4"


COLOR = ["-colorspace", "bt709", "-color_primaries", "bt709", "-color_trc", "bt709"]


def encoder(path, w, h, res):
    """ffmpeg reading raw RGB frames on stdin -> H.264, BT.709."""
    q = ["-preset", "medium", "-crf", "16"] if res == 2160 else ["-preset", "slow", "-crf", "19"]
    return subprocess.Popen(["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{w}x{h}",
                             "-framerate", str(FPS), "-i", "-", "-vf", "scale=out_color_matrix=bt709:out_range=tv,format=yuv420p",
                             "-c:v", "libx264", *q, *COLOR, "-movflags", "+faststart", str(path)], stdin=subprocess.PIPE)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--langs", nargs="+", default=["en", "both"], choices=["en", "zh", "both"],
                    help="subtitle versions, all from one rendering pass")
    ap.add_argument("--res", type=int, default=2160, choices=[1080, 2160], help="output height")
    ap.add_argument("--no-1080", action="store_true", help="with --res 2160, do not also write 1920x1080 copies")
    ap.add_argument("--frames", type=int, nargs="*", help="render only these frame numbers (PNG)")
    ap.add_argument("--sheet", type=int, help="render N evenly spaced frames and tile them into one image")
    ap.add_argument("--procs", type=int, default=8)
    ap.add_argument("--no-audio", action="store_true")
    ap.add_argument("--audio-only", action="store_true", help="write only the music cut (plots/_anniv_frames/music.wav)")
    ap.add_argument("--work", default=str(V.PLOTS / "_anniv_frames"))
    a = ap.parse_args()
    work = Path(a.work); work.mkdir(parents=True, exist_ok=True)
    if a.audio_only:
        print("peak of the cut %.1f dBFS ->" % build_audio(work / "music.wav", ACT["stop"]), work / "music.wav"); return
    ensure_fonts()                                                  # once, before the workers start
    ss = a.res / H
    sc = build_scene(a.langs, ss)
    n = sc["n"]; w_, h_ = int(round(W * ss)), int(round(H * ss))
    print(f"{n} frames ({n/FPS:.1f} s) at {w_}x{h_}, languages {a.langs}; {sc['n_obs']} positions, {sc['n_codes']} stations, "
          f"{len(sc['passes'])} lunar passes; acts {json.dumps({k: round(v, 1) for k, v in ACT.items()})}", flush=True)
    if a.frames or a.sheet:
        from PIL import Image
        frames = a.frames if a.frames else list(np.linspace(0, n - 1, a.sheet).astype(int))
        with mp.get_context("spawn").Pool(min(a.procs, len(frames)), initializer=_init, initargs=(sc,)) as pool:
            for i, imgs in pool.imap_unordered(_frame, [int(i) for i in frames]):
                for lang, img in imgs.items():
                    Image.fromarray(img).save(work / f"f{i:05d}_{lang}.png")
        if a.sheet:
            cols = 3; rows = int(np.ceil(len(frames) / cols)); tw, th_ = 960, 540
            sheet = Image.new("RGB", (cols * tw, rows * th_))
            for k, i in enumerate(frames):
                sheet.paste(Image.open(work / f"f{int(i):05d}_{a.langs[0]}.png").convert("RGB").resize((tw, th_), Image.LANCZOS),
                            ((k % cols) * tw, (k // cols) * th_))
            sp = work / "sheet.jpg"; sheet.save(sp, quality=88); print("sheet", sp)
        else:
            print("frames in", work)
        return
    # ---- full render: frames in order, straight into one encoder per language (bounded queue)
    silent = {lang: work / f"silent{SUFFIX[lang]}.mp4" for lang in a.langs}
    enc = {lang: encoder(silent[lang], w_, h_, a.res) for lang in a.langs}
    with mp.get_context("spawn").Pool(a.procs, initializer=_init, initargs=(sc,)) as pool:
        q, nxt = deque(), 0
        for done in range(n):
            while nxt < n and len(q) < 3 * a.procs:
                q.append(pool.apply_async(_frame, (nxt,))); nxt += 1
            i, imgs = q.popleft().get()
            assert i == done
            for lang in a.langs:
                enc[lang].stdin.write(imgs[lang].data)
            if done % 300 == 0:
                print(f"  {done}/{n}", flush=True)
    for e in enc.values():
        e.stdin.close()
        assert e.wait() == 0, "ffmpeg failed"
    music = not a.no_audio and Path(MUSIC["src"]).exists()
    if music:
        wav = work / "music.wav"
        build_audio(wav, n / FPS)
    for lang in a.langs:
        out = out_name(lang, a.res)
        if music:
            subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-i", str(silent[lang]), "-i", str(wav), "-c:v", "copy", "-c:a", "aac",
                            "-b:a", "320k", "-shortest", "-movflags", "+faststart", str(out)], check=True)
        else:
            shutil.copy2(silent[lang], out)
        print("wrote", out, "" if music else "(no audio)", flush=True)
        if a.res == 2160 and not a.no_1080:                              # 1920x1080 copy, scaled from the 4K master
            small = out_name(lang, 1080)
            subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-i", str(out), "-vf", "scale=1920:1080:flags=lanczos",
                            "-c:v", "libx264", "-preset", "slow", "-crf", "19", "-pix_fmt", "yuv420p", *COLOR, "-c:a", "copy",
                            "-movflags", "+faststart", str(small)], check=True)
            print("wrote", small, flush=True)
    shutil.rmtree(work)


if __name__ == "__main__":
    main()
