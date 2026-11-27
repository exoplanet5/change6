#!/usr/bin/env python
"""Cold-start initial guess for dv_solve.py: a connected 2026 trajectory of CE6.

This was the first solution of the orbit plots (pinned window fits, minimum-norm impulses: 52
impulses, 9 m/s).  It was superseded by dv_solve.py (20 burns >= 0.1 m/s, 4.65 m/s) and its
figures and data were removed on 2026-11-26.  It is kept only to start dv_solve.py --cold.

The window orbits do not link by plain propagation (a lunar pass every ~13.5 d amplifies any
error or burn), so the year is assembled from two kinds of arc:

  fit      the fitted orbit of each multi-day window (Jan, Feb, Mar, Nov) over its own
           observed arc; for Nov also the prediction to Dec 1.
  bridge   between two such windows: a multiple-shooting trajectory that leaves window A's
           fitted state at its last observation and arrives on window B's fitted state at its
           first observation.  Impulses are allowed at both ends and at two nodes per
           pass-to-pass interval (far from the Moon); the sum of |dv|^2 is minimised.  The
           short-arc windows in between (May, Jul, Aug: 9-32 h; Apr 23 and Oct 1: one
           tracklet each) enter through their astrometry, not through their fitted states.

A bridge is a reconstruction consistent with every observation, not a measured orbit, and its
impulses are not measured burns.  See README, "Orbit visual plots".

    python scripts/vis_build.py                       # all bridges -> plots/data/init_traj.npz, init_summary.json
    python scripts/vis_build.py --only mar-nov        # redo one bridge, reuse the others
    python scripts/vis_build.py --only mar-nov --warm # ... starting from its stored solution
"""
import argparse, json, subprocess, sys, time
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, least_squares

sys.path.insert(0, str(Path(__file__).resolve().parent))
import vis_common as V  # noqa: E402
from vis_common import hpop  # noqa: E402

SIG_V, SIG_O = 1e-3, 0.5                      # km/s (1 m/s), arcsec (fo's default weight): residual scales
# Continuation stages: (position-continuity scale in km, family prior on/off).  A 1 m/s impulse
# costs as much as a sig_p position gap.  Starting wide lets the optimiser move along the family;
# a tight scale from the start leaves it crawling in a narrow curved valley.
STAGES = ((3000.0, True), (300.0, True), (30.0, True), (3.0, True), (3.0, False), (0.3, False))
# Family prior, used only to select the topology and switched off for the last stages: at each
# predicted pass time the orbiter is behind the Moon on the Earth-Moon line, as in every fitted
# orbit (33-37k km, within a few hundred km of the line, within ~3 h of the predicted time).
PASS_X = 35.5e3                               # km behind the Moon
SIG_FAM = np.array([4e3, 4e3, 1e4])           # km, rotating frame x, y, z at the predicted time
NODE_U = (0.3, 0.7)                           # impulse nodes, as fractions of each pass-to-pass interval
AMR_BRIDGE = 0.018                            # m^2/kg (Cr = 1): the Jan 30 - Feb 6 fit, the only clean SRP value
T_START, T_END = V.jd_tt("2025-12-29T10:41:00"), V.jd_tt("2026-12-01T00:00:00")
STEP = 1 / 24.0
FORCE = dict(harmonics=False, rtol=1e-10, atol=1e-12)


def bridge_force(amr):
    return dict(FORCE, srp=amr > 0, amr=amr if amr > 0 else 0.02, cr=1.0)


# ---------------------------------------------------------------- inputs
def read_obs(path):
    """80-column obs -> list of (jd_utc, ra_deg, dec_deg, code)."""
    out = []
    for l in open(V.ROOT / path):
        if len(l) < 80 or not l[15:19].strip().isdigit():
            continue
        y, m, d = int(l[15:19]), int(l[20:22]), float(l[23:32])
        jd = V.Time(f"{y}-{m:02d}-01", scale="utc").jd + d - 1
        h, mi, s = l[32:44].split(); dd, dm, ds = l[44:56].split()
        ra = 15 * (float(h) + float(mi) / 60 + float(s) / 3600)
        sg = -1 if dd.startswith("-") else 1
        dec = sg * (abs(float(dd)) + float(dm) / 60 + float(ds) / 3600)
        out.append((jd, ra, dec, l[77:80]))
    return out


def natural(w, back=45, fwd=45):
    t0, t1 = w["epoch"] - back, w["epoch"] + fwd
    tr = V.propagate(w["state"], w["epoch"], t0, t1, w["amr"])
    jd = np.arange(t0, t1, STEP)
    y, ym = V.sample(tr, jd)
    return dict(traj=tr, jd=jd, y=y, ym=ym, passes=V.lunar_passes(jd, y, ym, 70e3))


# ---------------------------------------------------------------- lunar-pass sequence
def plane_crossings(W, t0, t1):
    """Times the Moon crosses CE6's orbit plane.  The plane (i, node) is interpolated in time
    between the window fits and the two single-tracklet planes.  Every pass of a fitted orbit
    falls within a few hours of such a crossing, so the crossings give the pass times inside
    the gaps as well."""
    pts = [(w["epoch"], w["el"]["i"], w["el"]["asc_node"]) for w in W]
    for t in V.TRACKLETS:
        el = next(iter(json.load(open(V.ROOT / t["fit"] / "fo_out/elements.json"))["objects"].values()))["elements"]
        pts.append((el["epoch"], el["i"], el["asc_node"]))
    pts.sort()
    T = np.array([p[0] for p in pts]); inc = np.array([p[1] for p in pts])
    node = np.unwrap(np.radians([p[2] for p in pts]))

    def f(t):
        i, o = np.radians(np.interp(t, T, inc)), np.interp(t, T, node)
        return V.moon_state(t)[0, :3] @ np.array([np.sin(i) * np.sin(o), -np.sin(i) * np.cos(o), np.cos(i)])
    ts = np.arange(t0, t1, 0.5)
    fv = np.array([f(t) for t in ts])
    return [brentq(f, ts[k], ts[k + 1]) for k in range(len(ts) - 1) if fv[k] * fv[k + 1] < 0]


def in_family(d):
    return 25e3 < d < 50e3


def master_passes(W):
    """One pass list for the year: plane-crossing times, replaced by the pass of a fitted orbit
    (the window whose observed arc is nearest) wherever one exists within 25 d of its arc."""
    out = []
    for c in plane_crossings(W, T_START - 4, T_END + 12):
        best = None
        for w in W:
            for (t, d, _) in w["nat"]["passes"]:
                gap = max(w["obs0"] - t, t - w["obs1"], 0.0)
                if abs(t - c) < 0.5 and gap < 25 and (best is None or gap < best[2]):
                    best = (t, d, gap, w["key"])
        out.append(dict(jd=best[0], d=best[1], src=best[3]) if best else dict(jd=c, d=np.nan, src="plane crossing"))
    return out


def natural_reach(w, P):
    """[t_lo, t_hi]: how far the window's ballistic orbit stays in the figure-8 family, i.e.
    has an in-family pass at every master pass time (at most two passes beyond its arc)."""
    tp = np.array([p[0] for p in w["nat"]["passes"]]); dp = np.array([p[1] for p in w["nat"]["passes"]])
    tm = np.array([p["jd"] for p in P])
    ok = lambda t: len(tp) and abs(tp - t).min() < 0.6 and in_family(dp[np.argmin(abs(tp - t))])  # noqa: E731
    hi, n = w["obs1"], 0
    for k in np.where(tm > w["obs1"])[0]:
        if not ok(tm[k]) or n == 2:
            hi = tm[k] - 3.0; break
        n += 1; hi = tm[k] + 3.0
    lo, n = w["obs0"], 0
    for k in np.where(tm < w["obs0"])[0][::-1]:
        if not ok(tm[k]) or n == 2:
            lo = tm[k] + 3.0; break
        n += 1; lo = tm[k] - 3.0
    return lo, hi


# ---------------------------------------------------------------- rotating-frame template (initial guess)
def lobe_templates(W, P):
    """For every master interval that a window's ballistic orbit covers: the pulsating
    rotating-frame track rho(u), u in [0,1] across the interval."""
    u = np.linspace(0, 1, 41)
    tmpl = []
    for n in range(len(P) - 1):
        a, b = P[n]["jd"], P[n + 1]["jd"]
        best = None
        for w in W:
            nat = w["nat"]
            tp = np.array([p[0] for p in nat["passes"]])
            if len(tp) < 2:
                continue
            ia, ib = np.argmin(abs(tp - a)), np.argmin(abs(tp - b))
            if abs(tp[ia] - a) < 1.0 and abs(tp[ib] - b) < 1.0 and ib == ia + 1:
                gap = max(w["obs0"] - b, a - w["obs1"], 0.0)
                if best is None or gap < best[0]:
                    jd = tp[ia] + u * (tp[ib] - tp[ia])
                    y, ym = V.sample(nat["traj"], jd)
                    best = (gap, V.rotating(y[:, :3], ym), w["key"])
        tmpl.append(best)
    return u, tmpl


def guess_state(t, P, u, tmpl):
    """Inertial state at JD TT t from the rotating-frame template, interpolated in time between
    the nearest intervals of the same lobe (north / south) that have one."""
    tp = np.array([p["jd"] for p in P])

    def rho(tt_):
        n = int(np.clip(np.searchsorted(tp, tt_) - 1, 0, len(tp) - 2))
        uu = (tt_ - tp[n]) / (tp[n + 1] - tp[n])
        lo = next((k for k in range(n, -1, -2) if tmpl[k] is not None), None)
        hi = next((k for k in range(n, len(tmpl), 2) if tmpl[k] is not None), None)
        f = lambda k: np.array([np.interp(uu, u, tmpl[k][1][:, c]) for c in range(3)])  # noqa: E731
        if lo is None:
            return f(hi)
        if hi is None or hi == lo:
            return f(lo)
        lam = (n - lo) / (hi - lo)
        return (1 - lam) * f(lo) + lam * f(hi)

    def inertial(tt_):
        ym = V.moon_state(tt_)[0]
        rm, vm = ym[:3], ym[3:]
        d = np.linalg.norm(rm)
        xh = rm / d; zh = np.cross(rm, vm); zh /= np.linalg.norm(zh); yh = np.cross(zh, xh)
        return d * (np.stack([xh, yh, zh]).T @ rho(tt_))

    h = 120.0 / 86400
    return np.concatenate([inertial(t), (inertial(t + h) - inertial(t - h)) / (2 * h * 86400)])


# ---------------------------------------------------------------- multiple shooting
class Bridge:
    def __init__(self, ta, xa, tb, xb, nodes, obs, passes, amr):
        self.t = np.concatenate([[ta], nodes, [tb]])
        self.xa, self.xb = np.asarray(xa), np.asarray(xb)
        self.J = len(self.t) - 1
        self.force = bridge_force(amr)
        in_seg = lambda t, j: self.t[j] <= t < self.t[j + 1]  # noqa: E731
        self.obs = [[o for o in obs if in_seg(V.Time(o[0], format="jd", scale="utc").tt.jd, j)] for j in range(self.J)]
        # family prior: per segment, the pass times inside it and the Moon-centred rotating basis there
        self.fam = []
        for j in range(self.J):
            fj = []
            for tp in passes:
                if in_seg(tp, j):
                    ym = V.moon_state(tp)[0]
                    xh = ym[:3] / np.linalg.norm(ym[:3]); zh = np.cross(ym[:3], ym[3:]); zh /= np.linalg.norm(zh)
                    fj.append((tp, ym[:3], np.stack([xh, np.cross(zh, xh), zh])))
            self.fam.append(fj)
        self.nfev = 0
        self.sig_p, self.sig_o, self.w_fam = STAGES[-1][0], SIG_O, 0.0

    def shoot(self, x0, j):
        """Propagate segment j from x0.  Returns arrival state, tracklet O-C (arcsec, RA*cos dec
        and Dec per obs), family offsets (km/sigma) and the Trajectory."""
        t0, t1 = self.t[j], self.t[j + 1]
        tr = hpop.propagate(x0, t0, scale="tt", end=float(t1 - t0), **self.force)
        xe = tr.states_sec(np.array([(t1 - t0) * 86400.0]))[0]
        pred = []
        for code in sorted({o[3] for o in self.obs[j]}):
            oo = [o for o in self.obs[j] if o[3] == code]
            e = tr.radec(V.Time([o[0] for o in oo], format="jd", scale="utc"), code)
            for o, ra, dec in zip(oo, np.atleast_1d(e["ra_deg"]), np.atleast_1d(e["dec_deg"])):
                dra = ((ra - o[1] + 180) % 360 - 180) * np.cos(np.radians(o[2]))
                pred += [dra * 3600, (dec - o[2]) * 3600]
        fam = []
        for tp, rm, R in self.fam[j]:
            r = tr.states_sec(np.array([(tp - t0) * 86400.0]))[0, :3]
            fam += list((R @ (r - rm) - [PASS_X, 0, 0]) / SIG_FAM)
        return xe, np.array(pred), np.array(fam), tr

    def starts(self, z):
        X = [np.concatenate([self.xa[:3], z[:3]])]
        for j in range(1, self.J):
            X.append(z[3 + 6 * (j - 1): 3 + 6 * j])
        return X

    def _assemble(self, z, res):
        X = self.starts(z)
        r = [(z[:3] - self.xa[3:]) / SIG_V]
        for j in range(self.J):
            nxt = X[j + 1] if j + 1 < self.J else self.xb
            xe, pred, fam, _ = res[j]
            r += [(xe[:3] - nxt[:3]) / self.sig_p, (nxt[3:] - xe[3:]) / SIG_V, pred / self.sig_o, fam * self.w_fam]
        return np.concatenate(r)

    def fun(self, z):
        X = self.starts(z)
        self.nfev += self.J
        return self._assemble(z, [self.shoot(X[j], j) for j in range(self.J)])

    def jac(self, z):
        X = self.starts(z)
        base = [self.shoot(X[j], j) for j in range(self.J)]
        r0 = self._assemble(z, base)
        Jm = np.zeros((r0.size, z.size))
        hp, hv = 0.2, 2e-7
        for j in range(self.J):
            for c in range(6):
                if j == 0 and c < 3:
                    continue
                col = (c - 3) if j == 0 else 3 + 6 * (j - 1) + c
                h = hp if c < 3 else hv
                xp = X[j].copy(); xp[c] += h
                zz = z.copy(); zz[col] += h
                res = list(base); res[j] = self.shoot(xp, j)
                Jm[:, col] = (self._assemble(zz, res) - r0) / h
        self.nfev += self.J * 7
        return Jm

    def solve(self, z0, stages=STAGES, verbose=True):
        xs = np.concatenate([[1e-3] * 3] + [[100.0] * 3 + [1e-3] * 3] * (self.J - 1))
        z = z0
        for sp, fam in stages:
            self.sig_p, self.sig_o, self.w_fam = sp, max(SIG_O, sp / 2.0), 1.0 if fam else 0.0
            sol = least_squares(self.fun, z, jac=self.jac, x_scale=xs, method="trf", max_nfev=80,
                                xtol=1e-9, ftol=1e-7, gtol=1e-10)
            z = sol.x
            if verbose:
                rep = self.report(z)
                dv = [np.linalg.norm(i[1]) for i in rep["impulses"]]
                print(f"    sig_p {sp:6.1f} km, family prior {'on ' if fam else 'off'}: nfev {sol.nfev:3d}, cost {sol.cost:10.4g}, "
                      f"sum|dv| {sum(dv):7.2f} m/s, max {max(dv):6.2f}, max seam {max(rep['gaps_km']):8.2f} km, "
                      f"family max {max(rep['fam_sigma'], default=0):.1f} sigma", flush=True)
        self.z = z
        return self.report(z)

    def report(self, z):
        X = self.starts(z)
        segs, imp, gaps, ocs, fams = [], [], [], [], []
        v_in = self.xa[3:]
        for j in range(self.J):
            imp.append((self.t[j], (X[j][3:] - v_in) * 1e3))
            xe, pred, fam, tr = self.shoot(X[j], j)
            segs.append((self.t[j], self.t[j + 1], tr))
            nxt = X[j + 1] if j + 1 < self.J else self.xb
            gaps.append(float(np.linalg.norm(xe[:3] - nxt[:3])))
            ocs.append(pred); fams += list(np.abs(fam))
            v_in = xe[3:]
        imp.append((self.t[-1], (self.xb[3:] - v_in) * 1e3))
        return dict(segs=segs, impulses=imp, gaps_km=gaps, oc=ocs, fam_sigma=fams)


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="", help="comma list of bridges to recompute, e.g. mar-nov; others come from plots/data")
    ap.add_argument("--warm", action="store_true", help="start the recomputed bridges from their stored solution")
    ap.add_argument("--amr", type=float, default=AMR_BRIDGE, help="SRP area/mass of the bridges, m^2/kg (0 = gravity only)")
    ap.add_argument("--tag", default="", help="suffix of the output files (for variants; the plots read the untagged ones)")
    a = ap.parse_args()
    only = [s for s in a.only.split(",") if s]
    t_run = time.time()
    V.DATA.mkdir(parents=True, exist_ok=True)
    W = [V.load_window(w) for w in V.WINDOWS]
    for w in W:
        w["nat"] = natural(w)
    P = master_passes(W)
    print("lunar passes (master list):")
    for n, p in enumerate(P):
        print(f"  {n:2d} {V.utc_str(p['jd'])}  {p['d']/1e3:6.1f}k km  {p['src']}")
    reach = {w["key"]: natural_reach(w, P) for w in W}
    for w in W:
        print(f"  {w['key']}: ballistic orbit in family {V.utc_str(reach[w['key']][0], '%m-%d')} -> {V.utc_str(reach[w['key']][1], '%m-%d')}")
    u, tmpl = lobe_templates(W, P)
    zs = [np.sign(np.mean(t[1][10:31, 2])) if t else 0 for t in tmpl]
    assert len({z * (-1) ** n for n, z in enumerate(zs) if z}) == 1, f"lobe parity not consistent along the pass list: {zs}"
    tpass = np.array([p["jd"] for p in P])
    nodes_all = np.concatenate([[x["jd"] + f * (y["jd"] - x["jd"]) for f in NODE_U] for x, y in zip(P[:-1], P[1:])])
    soft = [dict(key=w["key"], obs=read_obs(w["obs"])) for w in W if not w["anchor"]] \
        + [dict(key=t["key"], obs=read_obs(t["obs"])) for t in V.TRACKLETS]
    for g in soft:
        tj = V.Time([o[0] for o in g["obs"]], format="jd", scale="utc").tt.jd
        g["t0"], g["t1"] = tj.min(), tj.max()

    arcs = []                                   # fit arcs of the anchor windows: (t0, t1, window)
    for w in W:
        if w["anchor"]:
            t0, t1 = (w["obs0"], T_END) if w["key"] == "nov" else (w["obs0"], w["obs1"])   # Nov: plus the prediction
            arcs.append((max(t0, T_START), t1, w))

    pieces, summary = [], dict(bridges=[], passes=P, windows=[], tracklets=[])
    for w in W:
        summary["windows"].append(dict(key=w["key"], label=w["label"], anchor=w["anchor"], obs0=w["obs0"], obs1=w["obs1"],
                                       epoch=w["epoch"], nobs=w["nobs"]))
    for g in soft[-len(V.TRACKLETS):]:
        summary["tracklets"].append(dict(key=g["key"], t0=g["t0"], t1=g["t1"], nobs=len(g["obs"])))
    for k, (t0, t1, w) in enumerate(arcs):
        pieces.append(dict(t0=t0, t1=t1, traj=w["nat"]["traj"], kind="fit", win=w["key"]))
        if k + 1 == len(arcs):
            break
        ta, (tb, _, wb) = t1, arcs[k + 1]
        name = f"{w['key']}-{wb['key']}"
        cache = V.DATA / f"init_bridge_{name}{a.tag}.npz"
        xa = w["nat"]["traj"].states(V.tt(ta))
        xb = wb["nat"]["traj"].states(V.tt(tb))
        grp = [g for g in soft if ta < g["t0"] and g["t1"] < tb]
        obs = sum([g["obs"] for g in grp], [])
        # impulse nodes: two per pass-to-pass interval, one a day after each observed group,
        # none inside an observed group
        nodes = np.unique(np.concatenate([nodes_all, [g["t1"] + 1.0 for g in grp]]))
        nodes = nodes[(nodes > ta + 1.5) & (nodes < tb - 1.5)]
        for g in grp:
            nodes = nodes[(nodes < g["t0"] - 0.3) | (nodes > g["t1"] + 0.3)]
        nodes = nodes[np.concatenate([[True], np.diff(nodes) > 1.5])]
        B = Bridge(ta, xa, tb, xb, nodes, obs, tpass, a.amr)
        print(f"\nbridge {name}: {V.utc_str(ta)} -> {V.utc_str(tb)}, {len(nodes)} nodes, "
              f"{len(obs)} obs ({' '.join(g['key'] for g in grp)})", flush=True)
        redo = not only or name in only
        have = cache.exists() and np.load(cache)["nodes"].shape == nodes.shape
        src = []
        if redo and not (a.warm and have):
            # initial guess per node: the ballistic orbit of the nearest window while it stays in
            # the figure-8 family, else the rotating-frame template
            g0 = []
            for t in nodes:
                c = [(max(x["obs0"] - t, t - x["obs1"]), x) for x in W if reach[x["key"]][0] <= t <= reach[x["key"]][1]]
                if c:
                    x = min(c, key=lambda q: q[0])[1]
                    g0.append(x["nat"]["traj"].states(V.tt(t))); src.append(x["key"])
                else:
                    g0.append(guess_state(t, P, u, tmpl)); src.append("tmpl")
            print("  guess: " + " ".join(V.utc_str(t, "%m-%d") + ":" + s_ for t, s_ in zip(nodes, src)), flush=True)
            z0 = np.concatenate([xa[3:]] + g0)
        else:
            assert have, f"no stored solution {cache}"
            z0 = np.load(cache)["z"]
        t1_ = time.time()
        if redo:
            rep = B.solve(z0, STAGES[3:] if (a.warm and have) else STAGES)
            np.savez(cache, nodes=nodes, z=B.z, amr=a.amr)
        else:
            B.z = z0; rep = B.report(z0)
            print("  from " + cache.name)
        dv = np.array([np.linalg.norm(i[1]) for i in rep["impulses"]])
        ocg = {}
        for j in range(B.J):                                   # O-C per observed group
            n0 = 0
            for code in sorted({o[3] for o in B.obs[j]}):
                for o in [o for o in B.obs[j] if o[3] == code]:
                    key = next(g["key"] for g in grp if o in g["obs"])
                    ocg.setdefault(key, []).extend(rep["oc"][j][n0:n0 + 2]); n0 += 2
        print(f"  {time.time()-t1_:.0f} s, {B.nfev} propagations;  max seam {max(rep['gaps_km']):.3f} km;  "
              f"sum|dv| {dv.sum():.2f} m/s, largest {dv.max():.2f} m/s", flush=True)
        for key, v in ocg.items():
            print(f"    {key}: {len(v)//2} obs, O-C rms {np.sqrt(np.mean(np.square(v))):.2f}\"", flush=True)
        for (s0, s1, tr) in rep["segs"]:
            pieces.append(dict(t0=s0, t1=s1, traj=tr, kind="bridge", win=name))
        summary["bridges"].append(dict(a=w["key"], b=wb["key"], name=name, t0=ta, t1=tb, nodes=list(nodes),
                                       impulses=[dict(jd=float(t), utc=V.utc_str(t), dv_ms=list(map(float, d)),
                                                      mag_ms=float(np.linalg.norm(d))) for t, d in rep["impulses"]],
                                       sum_dv_ms=float(dv.sum()), max_dv_ms=float(dv.max()),
                                       max_seam_km=float(max(rep["gaps_km"])),
                                       oc_rms_arcsec={k_: float(np.sqrt(np.mean(np.square(v)))) for k_, v in ocg.items()},
                                       n_obs=len(obs), groups=[g["key"] for g in grp]))

    # ---- sample everything on one hourly grid
    JD, Y, KIND, PIECE = [], [], [], []
    for i, p in enumerate(pieces):
        jd = np.arange(np.ceil(p["t0"] / STEP) * STEP, p["t1"], STEP)
        jd = np.unique(np.concatenate([[p["t0"]], jd, [p["t1"]]]))
        JD.append(jd); Y.append(p["traj"].states(V.tt(jd)))
        KIND.append(np.full(jd.size, 0 if p["kind"] == "fit" else 1)); PIECE.append(np.full(jd.size, i))
    jd, y = np.concatenate(JD), np.vstack(Y)
    kind, piece = np.concatenate(KIND), np.concatenate(PIECE)
    ym = V.moon_state(jd)
    rot = V.rotating(y[:, :3], ym)
    # kind: 0 fit inside the observed arc, 1 bridge, 3 prediction after the last observation
    wn = W[-1]
    nov = np.array([pieces[i]["win"] == "nov" for i in piece])
    kind[nov & (jd > wn["obs1"])] = 3
    summary["passes_final"] = [dict(jd=float(t), utc=V.utc_str(t), d_km=float(d), kind=int(kind[i]), behind=bool(rot[i, 0] > 1))
                               for t, d, i in V.lunar_passes(jd, y, ym, 80e3)]
    summary["built"] = dict(hpop_commit=subprocess.run(["git", "-C", str(Path.home() / "ciscluar/hpop"), "rev-parse", "--short", "HEAD"],
                                                       capture_output=True, text=True).stdout.strip(),
                            ephemeris=hpop.EPHEMERIS_NAME, stages=STAGES, node_u=NODE_U, sig_v_kms=SIG_V, sig_obs_arcsec=SIG_O,
                            bridge_force=bridge_force(a.amr), pass_x_km=PASS_X, sig_family_km=list(SIG_FAM))
    np.savez_compressed(V.DATA / f"init_traj{a.tag}.npz", jd=jd, y=y, ym=ym, rot=rot, kind=kind, piece=piece,
                        piece_win=np.array([p["win"] for p in pieces]), piece_kind=np.array([p["kind"] for p in pieces]))
    json.dump(summary, open(V.DATA / f"init_summary{a.tag}.json", "w"), indent=1, default=float)
    print("\nlunar passes along the connected trajectory:")
    for p in summary["passes_final"]:
        print(f"  {p['utc']}  {p['d_km']/1e3:5.1f}k km  {'behind the Moon' if p['behind'] else 'IN FRONT'}  "
              f"{['fit', 'bridge', '', 'prediction'][p['kind']]}")
    print(f"\nwrote {V.DATA / ('init_traj' + a.tag + '.npz')}  ({jd.size} samples), {time.time()-t_run:.0f} s")


if __name__ == "__main__":
    main()
