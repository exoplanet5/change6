#!/usr/bin/env python
"""CE6 2026: one trajectory through all the astrometry with as few burns as possible, each
burn at least DV_MIN (default 0.1 m/s).

Why.  vis_build.py (the first solution, now only a cold-start guess) pins the four multi-day
window fits and minimises sum |dv|^2 at every node; that spreads the correction over ~50
impulses of ~0.1 m/s.  A spacecraft does not burn like that.  With a minimum burn size, corrections below the threshold must be absorbed by the
observations instead, so here nothing is pinned:

  unknowns   the state at the start of every segment (multiple shooting, same node layout as
             vis_build.py) and one SRP area/mass for the year
  data       all 2026 astrometry used by the window fits (find_orb's own inclusion flags and
             sigmas, read from each fit's elements.json), Dec 29 -> Nov 30
  burns      allowed only at the nodes; a node is off (velocity continuous), free, or held at
             >= DV_MIN.  Start with all nodes free (L1 cost, which already empties many of them),
             then take the smallest burn below DV_MIN and decide:
               - switch it off and re-fit.  If the total cost rises by less than DCHI2 (12: three
                 parameters at about the BIC price) the burn was not needed: it stays off.
               - otherwise the data need a correction there, and since a burn cannot be smaller
                 than DV_MIN it is held at >= DV_MIN and the rest re-fitted.
             Repeat until every burn is off or >= DV_MIN.

Start.  By default the run starts from a saved solution (plots/data/year_traj_dv0.1.npz: its
nodes, states and AMR, with every node freed again), so no other file is needed.  --cold starts
instead from vis_build.py's trajectory (plots/data/init_traj.npz; run vis_build.py first).

    python scripts/dv_solve.py                 # dv_min 0.1 m/s -> plots/data/year_traj_dv0.1.npz, year_summary_dv0.1.json
    python scripts/dv_solve.py --dv-min 1      # another threshold -> ..._dv1...
    python scripts/dv_solve.py --dry-run       # load the start, print its fit, stop
    python scripts/dv_solve.py --polish        # keep the saved burn set (on / off / held), re-fit states, burns and AMR
    python scripts/dv_solve.py --extend        # new observing window after the saved solution: add nodes, test burns there

New observations after the saved solution's last node (2026-12-09: the four Z84 positions of Nov 30)
extend its last segment; no node is added, since the node layout is 30 % / 70 % of each pass-to-pass
interval plus the ends of the multi-day windows, and the window is now Nov 22 - 30.  --polish is the
update for such a case: the new data bear only on the last segment, so the burn set is not searched again.

--extend (2026-12-26: the Dec 19 - 25 window, 19 d and one lunar pass after the saved end) is the update when
the new positions lie beyond the saved solution.  The saved end becomes a node, nodes are added with the same
layout up to the new last observation (30 % / 70 % of each pass-to-pass interval, taken from the saved last
piece carried on with no burn, and the start of each new multi-day window; a 30 / 70 node within 1.5 d of a
window edge is dropped), and their states start on that no-burn piece.  The saved burn set is kept as in
--polish; the new nodes start free and go through the same off / held test.

The prediction runs to pred_end(): PRED_DAYS past the last observation, to the next first of a month
(--t-end sets another date).
"""
import argparse, json, multiprocessing as mp, subprocess, sys, time
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parent))
import vis_common as V  # noqa: E402
from vis_common import hpop  # noqa: E402

SIG_V = 1e-3                       # km/s: scale of the burn cost (1 m/s)
EPS_V = 2e-5                       # km/s: IRLS floor (0.02 m/s)
DCHI2 = 12.0                       # a burn is dropped if that raises the total cost by less than this
CLAMP_FRAC = 0.03                  # stiffness of the ">= DV_MIN" condition, as a fraction of DV_MIN
AMR0, SIG_AMR = 0.018, 0.03        # m^2/kg: weak prior on the SRP area/mass
V0_PER_KM = 2.5e-6                 # 1/s: velocity-continuity scale of an off node = sig_p * this (0.3 km -> 0.75 mm/s)
PRED_DAYS = 31                     # the prediction covers at least this many days after the last observation
NODE_SEP = 1.5                     # d: a 30 % / 70 % node this close to a window edge is dropped (--extend)
T_RUN = time.time()
STEP = 1 / 24.0
# Force model, written out since 2026-12-26.  HPOP 3a16d07 (2026-12-20) added Earth harmonics (GGM03C, here 8x8) and
# the planets and switched both on by default, so the solution saved on 2026-12-09 (Earth and Moon point masses,
# Sun, SRP) re-integrates 1 km off per segment (Earth J2 is ~1e-12 km/s^2 at 400,000 km, Venus' tide as much).
# Both are kept on: every node state is re-fitted by --polish / --extend, which absorbs the change.
FORCE = dict(harmonics=False, earth_harmonics=True, earth_degree=8, planets=True, rtol=1e-10, atol=1e-12, cr=1.0, srp=True)
SOURCES = [(w["key"], w["fit"] + "/elements.json", w["label"]) for w in V.WINDOWS] + \
          [(t["key"], t["fit"] + "/fo_out/elements.json", t["label"]) for t in V.TRACKLETS]


# ---------------------------------------------------------------- data
def load_obs():
    """All positions find_orb used in the window fits -> list of dicts (jd utc/tt, ra, dec, code,
    sigma arcsec, window key).  sigma: fo's positional sigma (floor 0.3") plus the along-track
    share of a timing error (1 s; 0.3 s for P13), spread over both coordinates."""
    out = []
    for key, path, label in SOURCES:
        o = next(iter(json.load(open(V.ROOT / path))["objects"].values()))
        for r in o["observations"]["residuals"]:
            if not r.get("incl", 1):
                continue
            st = 0.3 if r["obscode"] == "P13" else 1.0
            rate = r.get("TotalMotion", 30.0) / 60.0                    # arcsec / s
            sig = np.sqrt(max(r.get("sigma_1", 0.5), 0.3) ** 2 + 0.5 * (rate * st) ** 2)
            out.append(dict(jd=r["JD"], tt=V.Time(r["JD"], format="jd", scale="utc").tt.jd, ra=r["RA"], dec=r["Dec"],
                            code=r["obscode"], sig=float(sig), key=key))
    out.sort(key=lambda q: q["jd"])
    return out


def pred_end(last_obs_tt, days=PRED_DAYS):
    """End of the prediction (JD TT): `days` after the last observation, rounded up to 0 h UTC on the 1st of a month.
    (Until 2026-12-26 this was a fixed date, 2026 Dec 13.0 TT.)"""
    d = (V.tt(last_obs_tt + days)).utc.datetime
    y, m = (d.year, d.month) if (d.day, d.hour, d.minute, d.second) == (1, 0, 0, 0) else (d.year + d.month // 12, d.month % 12 + 1)
    return V.jd_tt(f"{y:04d}-{m:02d}-01T00:00:00")


def extend_nodes(Z, t1, amr):
    """Nodes and start states that carry a saved solution on to t1 (JD TT): -> (t, X0, first new node index)."""
    t_old, X_old = Z["nodes"], Z["X"]
    tr = hpop.propagate(X_old[-1], float(t_old[-2]), scale="tt", end=float(t1 - t_old[-2]) + 16.0, amr=max(amr, 1e-6), **FORCE)
    jd = np.arange(t_old[-2], t1 + 16.0, 600.0 / 86400.0)
    y = tr.states(V.tt(jd))
    tp = [p[0] for p in V.lunar_passes(jd, y, V.moon_state(jd), 80e3)]
    lo, hi = t_old[-1] + NODE_SEP, t1 - NODE_SEP
    edges = [float(t_old[-1])]                                   # the saved end was the end of a multi-day window
    for w in (V.load_window(w) for w in V.WINDOWS if w["anchor"]):
        edges += [x for x in (w["obs0"] - 0.01, w["obs1"] + 0.01) if lo < x < hi]
    frac = [a + f * (b - a) for a, b in zip(tp[:-1], tp[1:]) for f in (0.3, 0.7)]
    frac = [x for x in frac if lo < x < hi and all(abs(x - e) > NODE_SEP for e in edges)]
    new = np.array(sorted(edges + frac))
    print(f"extend: passes of the no-burn piece {' '.join(V.utc_str(x, '%m-%d %H:%M') for x in tp)}", flush=True)
    print(f"extend: new nodes {' | '.join(V.utc_str(x, '%m-%d %H:%M') for x in new)}  (end {V.utc_str(t1)})", flush=True)
    return np.concatenate([t_old[:-1], new, [t1]]), np.vstack([X_old, tr.states(V.tt(new))]), len(t_old) - 1


# ---------------------------------------------------------------- worker side
_CFG = None


def _init(cfg):
    global _CFG
    _CFG = cfg


def _shoot(task):
    """(segment index, start state, amr) -> arrival state (6,), O-C / sigma for the segment's obs."""
    j, x0, amr = task
    t0, t1, obs = _CFG["t"][j], _CFG["t"][j + 1], _CFG["obs"][j]
    tr = hpop.propagate(x0, t0, scale="tt", end=float(t1 - t0), amr=max(amr, 1e-6), **FORCE)
    xe = tr.states_sec(np.array([(t1 - t0) * 86400.0]))[0]
    res = np.zeros(2 * len(obs))
    for code in sorted({o["code"] for o in obs}):
        idx = [i for i, o in enumerate(obs) if o["code"] == code]
        e = tr.radec(V.Time([obs[i]["jd"] for i in idx], format="jd", scale="utc"), code)
        for i, ra, dec in zip(idx, np.atleast_1d(e["ra_deg"]), np.atleast_1d(e["dec_deg"])):
            o = obs[i]
            dra = ((ra - o["ra"] + 180) % 360 - 180) * np.cos(np.radians(o["dec"])) * 3600
            res[2 * i: 2 * i + 2] = [dra / o["sig"], (dec - o["dec"]) * 3600 / o["sig"]]
    return xe, res


# ---------------------------------------------------------------- chain
class Chain:
    """z = [amr / 0.01, X_0 ... X_{J-1}]; segment j runs t[j] -> t[j+1] from X_j.
    Node k (1..J-1) joins segment k-1 to segment k and is a burn candidate if cand[k]."""

    def __init__(self, t, obs, cand, pool):
        self.t, self.J, self.pool = np.asarray(t), len(t) - 1, pool
        self.obs = [[o for o in obs if self.t[j] <= o["tt"] < self.t[j + 1]] for j in range(self.J)]
        self.cand = np.asarray(cand, bool)                # length J+1; entries 0 and J unused
        self.active = self.cand.copy()
        self.clamp = np.zeros(self.J + 1, bool)           # burns held at >= dv_min
        self.dv_min = 0.0                                 # km/s
        self.w = np.ones(self.J + 1)                      # IRLS: burn sigma = SIG_V * w
        self.sig_p = 0.3
        self.nfev = 0

    def split(self, z):
        return z[0] * 0.01, z[1:].reshape(self.J, 6)

    def run(self, tasks):
        self.nfev += len(tasks)
        return self.pool.map(_shoot, tasks, chunksize=max(1, len(tasks) // 32))

    def assemble(self, z, res):
        amr, X = self.split(z)
        r = [np.array([(amr - AMR0) / SIG_AMR])]
        for j in range(self.J):
            xe, oc = res[j]
            if j + 1 < self.J:
                k = j + 1
                sv = SIG_V * self.w[k] if self.active[k] else self.sig_p * V0_PER_KM
                d = X[k][3:] - xe[3:]
                r += [(xe[:3] - X[k][:3]) / self.sig_p, d / sv]
                if self.clamp[k]:
                    r.append(np.array([max(0.0, self.dv_min - np.linalg.norm(d)) / (CLAMP_FRAC * self.dv_min)]))
            r.append(oc)
        return np.concatenate(r)

    def fun(self, z):
        amr, X = self.split(z)
        return self.assemble(z, self.run([(j, X[j], amr) for j in range(self.J)]))

    def jac(self, z):
        amr, X = self.split(z)
        hp, hv, ha = 0.2, 2e-7, 1e-3
        tasks = [(j, X[j], amr) for j in range(self.J)] + [(j, X[j], amr + ha) for j in range(self.J)]
        for j in range(self.J):
            for c in range(6):
                xp = X[j].copy(); xp[c] += hp if c < 3 else hv
                tasks.append((j, xp, amr))
        out = self.run(tasks)
        base = out[:self.J]
        r0 = self.assemble(z, base)
        Jm = np.zeros((r0.size, z.size))
        zz = z.copy(); zz[0] += ha / 0.01
        Jm[:, 0] = (self.assemble(zz, out[self.J:2 * self.J]) - r0) / (ha / 0.01)
        n = 2 * self.J
        for j in range(self.J):
            for c in range(6):
                h = hp if c < 3 else hv
                res = list(base); res[j] = out[n]; n += 1
                zz = z.copy(); zz[1 + 6 * j + c] += h
                Jm[:, 1 + 6 * j + c] = (self.assemble(zz, res) - r0) / h
        return Jm

    def dv(self, z, res=None):
        """Velocity jump at every node, m/s (J+1, 3); rows 0 and J are zero."""
        amr, X = self.split(z)
        res = res or self.run([(j, X[j], amr) for j in range(self.J)])
        d = np.zeros((self.J + 1, 3))
        for j in range(self.J - 1):
            d[j + 1] = (X[j + 1][3:] - res[j][0][3:]) * 1e3
        return d, res

    def stats(self, z):
        amr, X = self.split(z)
        d, res = self.dv(z)
        mag = np.linalg.norm(d, axis=1)
        oc = {}
        for j in range(self.J):
            for i, o in enumerate(self.obs[j]):
                oc.setdefault(o["key"], []).append(res[j][1][2 * i: 2 * i + 2] * o["sig"])
        chi2 = float(sum((r[1] ** 2).sum() for r in res))
        seam = max(float(np.linalg.norm(res[j][0][:3] - X[j + 1][:3])) for j in range(self.J - 1))
        gap = sum(float(((res[j][0][:3] - X[j + 1][:3]) ** 2).sum()) for j in range(self.J - 1)) / 0.3 ** 2
        off = self.cand & ~self.active
        cost = chi2 + mag[self.active].sum() / (SIG_V * 1e3) + gap + float(((mag[off] * 1e-3) / (0.3 * V0_PER_KM)) ** 2 @ np.ones(off.sum())) \
            + ((amr - AMR0) / SIG_AMR) ** 2
        return dict(amr=float(amr), dv=d, mag=mag, chi2=chi2, seam_km=seam, cost=float(cost),
                    rms={k: float(np.sqrt(np.mean(np.square(v)))) for k, v in oc.items()},
                    nobs={k: len(v) for k, v in oc.items()},
                    sum_active=float(mag[self.active].sum()), leak=float(mag[~self.active].max(initial=0.0)))

    def solve(self, z, stages=(3.0, 0.3), irls=1, max_nfev=30):
        """Least squares at each position-continuity scale; after each, refresh the L1 weights
        (w = sqrt(|dv| + eps) / sqrt(SIG_V), so that 0.5 r^2 ~ |dv| / (2 SIG_V))."""
        xs = np.concatenate([[1.0], np.tile([100.0] * 3 + [1e-3] * 3, self.J)])
        lo = np.full(z.size, -np.inf); lo[0] = 0.0
        for sp in stages:
            for _ in range(irls):
                self.sig_p = sp
                z = least_squares(self.fun, z, jac=self.jac, x_scale=xs, method="trf", bounds=(lo, np.inf),
                                  max_nfev=max_nfev, xtol=1e-9, ftol=1e-7, gtol=1e-10).x
                mag = np.linalg.norm(self.dv(z)[0], axis=1) * 1e-3
                self.w = np.sqrt((mag + EPS_V) / SIG_V)
        return z


def line(tag, c, s):
    a = c.active & c.cand
    rms = " ".join(f"{k}:{v:.2f}" for k, v in s["rms"].items())
    print(f"[{time.time()-T_RUN:5.0f}s] {tag:<18s} burns {a.sum():2d}  sum|dv| {s['sum_active']:6.2f} m/s  min {s['mag'][a].min() if a.any() else 0:5.2f}  "
          f"max {s['mag'][a].max() if a.any() else 0:5.2f}  held {int(c.clamp.sum()):2d}  chi2 {s['chi2']:7.1f}  cost {s['cost']:7.1f}  AMR {s['amr']:.3f}  seam {s['seam_km']:.3f} km  "
          f"leak {s['leak']*1e3:.1f} mm/s  | rms\" {rms}", flush=True)


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dv-min", type=float, default=0.1, help="minimum burn size, m/s")
    ap.add_argument("--procs", type=int, default=8)
    ap.add_argument("--start", default=str(V.DATA / "year_traj_dv0.1.npz"), help="saved dv_solve.py solution to start from")
    ap.add_argument("--cold", action="store_true", help="start from vis_build.py's plots/data/init_traj.npz instead")
    ap.add_argument("--dry-run", action="store_true", help="print the fit of the start and stop")
    ap.add_argument("--polish", action="store_true", help="keep the burn set of the saved solution; only re-fit")
    ap.add_argument("--extend", action="store_true", help="add nodes after the saved solution up to the last observation; keep its burn set")
    ap.add_argument("--t-end", default=None, help="end of the prediction, UTC (default: pred_end of the last observation)")
    a = ap.parse_args()
    assert not (a.polish and a.extend), "--polish and --extend exclude each other"
    tag = f"_dv{a.dv_min:g}"
    t_run = time.time()
    obs = load_obs()
    t0, t1 = obs[0]["tt"] - 0.01, obs[-1]["tt"] + 0.01
    if not a.cold:                                              # warm: nodes, states and AMR of a saved solution
        Z = np.load(a.start)
        t = Z["nodes"].copy()
        assert abs(t[0] - t0) < 1e-6 and t[-1] <= t1 + 1e-6 and t[-2] < t1, "the saved solution spans different observations; use --cold"
        n_old = len(t)
        if a.extend:
            assert t1 - t[-1] > 2 * NODE_SEP, "the new observations end too close to the saved solution; use --polish"
            t, X0, k_new = extend_nodes(Z, t1, float(Z["amr"]))
        elif t1 - t[-1] > 1e-6:
            print(f"new observations after the saved solution: last segment extended {V.utc_str(t[-1])} -> {V.utc_str(t1)}", flush=True)
            t[-1] = t1
        z0 = np.concatenate([[float(Z["amr"]) / 0.01], (X0 if a.extend else Z["X"]).ravel()])
        src = Path(a.start).name
    else:                                                       # cold: node layout and states of vis_build.py
        assert (V.DATA / "init_traj.npz").exists(), "run scripts/vis_build.py first (writes plots/data/init_traj.npz)"
        S0 = json.load(open(V.DATA / "init_summary.json"))
        D0 = np.load(V.DATA / "init_traj.npz")
        nodes = sorted({round(x, 6) for b in S0["bridges"] for x in [b["t0"]] + b["nodes"] + [b["t1"]]})
        nodes = [x for x in nodes if t0 + 0.5 < x < t1 - 0.5]
        t = np.array([t0] + nodes + [t1])

        def start_state(tt_):                                   # outgoing state of the vis_build trajectory
            k = np.where(np.abs(D0["jd"] - tt_) < 1e-6)[0]
            if len(k):
                return D0["y"][k[-1]]
            k = np.searchsorted(D0["jd"], tt_)
            tr = hpop.propagate(D0["y"][k], D0["jd"][k], scale="tt", start=float(tt_ - D0["jd"][k]) - 1e-6, end=1e-6,
                                amr=AMR0, **FORCE)
            return tr.states(V.tt(tt_))
        z0 = np.concatenate([[AMR0 / 0.01]] + [start_state(x) for x in t[:-1]])
        src = "init_traj.npz (vis_build.py)"
    cand = np.ones(len(t), bool); cand[[0, -1]] = False
    print(f"{len(obs)} obs in {len(SOURCES)} groups, {len(t)-1} segments, {cand.sum()} burn candidates, dv_min {a.dv_min} m/s, "
          f"start {src}", flush=True)

    with mp.get_context("spawn").Pool(a.procs, initializer=_init,
                                      initargs=(dict(t=t, obs=[[o for o in obs if t[j] <= o["tt"] < t[j + 1]]
                                                                for j in range(len(t) - 1)]),)) as pool:
        c = Chain(t, obs, cand, pool)
        hist = []

        def log(tag_, z):
            s = c.stats(z); line(tag_, c, s)
            hist.append(dict(step=tag_, n_burns=int((c.active & c.cand).sum()), sum_dv_ms=s["sum_active"], chi2=s["chi2"],
                             amr=s["amr"], rms=s["rms"], min_dv=float(s["mag"][c.active].min()) if c.active.any() else 0.0))
            return s
        if a.polish or a.extend:                                # burn set of the saved solution
            assert not a.cold
            mag0 = np.zeros(len(t)); mag0[:n_old] = np.linalg.norm(Z["dv"], axis=1)
            old = np.zeros(len(t), bool); old[:n_old] = Z["active"].astype(bool)
            c.active = old & cand
            c.clamp = c.active & (mag0 < a.dv_min * 1.02)       # burns that sit at the minimum were held there
            c.dv_min = a.dv_min * 1e-3
            c.w = np.sqrt((mag0 * 1e-3 + EPS_V) / SIG_V)
            if a.extend:                                        # the saved end and the nodes after it start free
                c.active[k_new:-1] = True
                c.w[k_new:-1] = 1.0
        s = log("start", z0)
        if a.dry_run:
            return
        if a.extend:
            z = c.solve(z0, stages=(30.0, 3.0, 0.3), irls=1)
            log("new nodes, L2->L1", z)
            z = c.solve(z, stages=(0.3,), irls=3)
            s = log("new nodes, L1", z)
        elif not a.polish:
            z = c.solve(z0, stages=(30.0, 3.0, 0.3), irls=1)
            log("all nodes, L2->L1", z)
            z = c.solve(z, stages=(0.3,), irls=3)
            s = log("all nodes, L1", z)
        else:
            z = z0
        # ---- every burn below dv_min: off if the data allow it, else held at >= dv_min
        c.dv_min = a.dv_min * 1e-3
        ck = V.DATA / f"dv_solve{tag}_ckpt.npz"
        while not a.polish:
            free = c.active & ~c.clamp & (s["mag"] < a.dv_min)
            if not free.any():
                break
            order = [int(k) for k in np.argsort(np.where(free, s["mag"], np.inf))[:free.sum()]]
            zero = [k for k in order if s["mag"][k] < 0.02]
            trial = zero if zero else order[:(3 if free.sum() > 14 else 1)]       # several at a time while there are many
            keep = (z.copy(), c.active.copy(), c.w.copy(), s)
            c.active[trial] = False
            z = c.solve(z, stages=(30.0, 3.0, 0.3), irls=2, max_nfev=40)
            s1 = c.stats(z)
            if s1["cost"] - keep[3]["cost"] < DCHI2 * len(trial) ** 0.5 or zero:
                s = log(f"off {len(trial)} ({V.utc_str(t[trial[0]], '%m-%d')}{'..' if len(trial) > 1 else ''})", z)
            else:
                z, c.active, c.w, s = keep[0], keep[1], keep[2], keep[3]
                if len(trial) > 1:                                               # judge them one by one instead
                    trial = trial[:1]
                    keep = (z.copy(), c.active.copy(), c.w.copy(), s)
                    c.active[trial] = False
                    z = c.solve(z, stages=(30.0, 3.0, 0.3), irls=2, max_nfev=40)
                    s1 = c.stats(z)
                    if s1["cost"] - keep[3]["cost"] < DCHI2:
                        s = log(f"off 1 ({V.utc_str(t[trial[0]], '%m-%d')})", z)
                        np.savez(ck, z=z, active=c.active, clamp=c.clamp, w=c.w)
                        continue
                    z, c.active, c.w, s = keep[0], keep[1], keep[2], keep[3]
                k = trial[0]
                print(f"         needed: {V.utc_str(t[k], '%m-%d')} ({s['mag'][k]:.2f} m/s; off costs +{s1['cost'] - s['cost']:.0f})", flush=True)
                c.clamp[k] = True
                z = c.solve(z, stages=(3.0, 0.3), irls=2, max_nfev=40)
                s = log(f"hold {V.utc_str(t[k], '%m-%d')} >= {a.dv_min:g}", z)
            np.savez(ck, z=z, active=c.active, clamp=c.clamp, w=c.w)
        z = c.solve(z, stages=(0.3,), irls=3, max_nfev=40)
        s = log("final", z)
        ck.unlink(missing_ok=True)                                     # the checkpoint is only for an interrupted run
        amr, X = c.split(z)
        dv = s["dv"]

    # ---- assemble the trajectory (main process), same file layout as vis_build.py
    W = [V.load_window(w) for w in V.WINDOWS]
    T_END = V.jd_tt(a.t_end) if a.t_end else pred_end(obs[-1]["tt"])
    print(f"prediction to {V.utc_str(T_END)} UTC", flush=True)
    JD, Y, PIECE, segs = [], [], [], []
    for j in range(len(t) - 1):
        end = t[j + 1] if j + 2 < len(t) else T_END              # last segment carries the prediction
        tr = hpop.propagate(X[j], t[j], scale="tt", end=float(end - t[j]), amr=max(amr, 1e-6), **FORCE)
        jd = np.unique(np.concatenate([[t[j]], np.arange(np.ceil(t[j] / STEP) * STEP, end, STEP), [end]]))
        JD.append(jd); Y.append(tr.states(V.tt(jd))); PIECE.append(np.full(jd.size, j)); segs.append(tr)
    jd, y, piece = np.concatenate(JD), np.vstack(Y), np.concatenate(PIECE)
    ym = V.moon_state(jd); rot = V.rotating(y[:, :3], ym)
    kind = np.ones(jd.size, int)                                 # 0 inside a multi-day observed arc, 1 between, 3 prediction
    for w in W:
        if w["anchor"]:
            kind[(jd >= w["obs0"]) & (jd <= w["obs1"])] = 0
    kind[jd > obs[-1]["tt"]] = 3
    burns = [dict(jd=float(t[k]), utc=V.utc_str(t[k]), dv_ms=list(map(float, dv[k])), mag_ms=float(np.linalg.norm(dv[k])))
             for k in range(len(t)) if c.active[k]]
    # each burn in the rotating frame and relative to the velocity (along-track / out-of-plane)
    for b in burns:
        k = np.where(np.abs(jd - b["jd"]) < 1e-6)[0][-1]
        r, v = y[k, :3], y[k, 3:]
        vh = v / np.linalg.norm(v); nh = np.cross(r, v); nh /= np.linalg.norm(nh); ch = np.cross(nh, vh)
        d = np.array(b["dv_ms"])
        b.update(along=float(d @ vh), cross=float(d @ ch), normal=float(d @ nh), rot=list(map(float, rot[k])),
                 moon_km=float(np.linalg.norm(r - ym[k, :3])))
    summary = dict(
        windows=[dict(key=w["key"], label=w["label"], anchor=w["anchor"], obs0=w["obs0"], obs1=w["obs1"], epoch=w["epoch"],
                      nobs=w["nobs"]) for w in W],
        bridges=[dict(name="year", a="jan", b=W[-1]["key"], t0=float(t[0]), t1=float(t[-1]), nodes=list(map(float, t[1:-1])),
                      impulses=burns, sum_dv_ms=float(sum(b["mag_ms"] for b in burns)),
                      max_dv_ms=float(max([b["mag_ms"] for b in burns], default=0.0)), max_seam_km=s["seam_km"],
                      oc_rms_arcsec=s["rms"], n_obs=len(obs))],
        held=[V.utc_str(t[k]) for k in np.where(c.clamp)[0]],
        fit=dict(dv_min_ms=a.dv_min, n_obs=len(obs), nobs=s["nobs"], rms_arcsec=s["rms"], chi2=s["chi2"], amr=float(amr),
                 n_candidates=int(cand.sum()), leak_mm_s=s["leak"] * 1e3, history=hist),
        passes_final=[dict(jd=float(tp), utc=V.utc_str(tp), d_km=float(d), kind=int(kind[i]), behind=bool(rot[i, 0] > 1))
                      for tp, d, i in V.lunar_passes(jd, y, ym, 80e3)],
        built=dict(hpop_commit=subprocess.run(["git", "-C", str(Path.home() / "ciscluar/hpop"), "rev-parse", "--short", "HEAD"],
                                              capture_output=True, text=True).stdout.strip(), ephemeris=hpop.EPHEMERIS_NAME,
                   force=dict(FORCE, amr=float(amr)), sig_v_kms=SIG_V, script="dv_solve.py"))
    np.savez_compressed(V.DATA / f"year_traj{tag}.npz", jd=jd, y=y, ym=ym, rot=rot, kind=kind, piece=piece,
                        nodes=t, X=X, active=c.active, dv=dv, amr=amr)
    json.dump(summary, open(V.DATA / f"year_summary{tag}.json", "w"), indent=1, default=float)
    print("\nburns:")
    for b in burns:
        print(f"  {b['utc']}  {b['mag_ms']:5.2f} m/s   along {b['along']:+5.2f}  cross {b['cross']:+5.2f}  normal {b['normal']:+5.2f}"
              f"   Moon {b['moon_km']/1e3:5.0f}k km")
    print("lunar passes:", " ".join(f"{p['d_km']/1e3:.1f}" for p in summary["passes_final"]))
    print(f"wrote {V.DATA / ('year_traj' + tag + '.npz')}, {time.time()-t_run:.0f} s, {c.nfev} propagations")


if __name__ == "__main__":
    main()
