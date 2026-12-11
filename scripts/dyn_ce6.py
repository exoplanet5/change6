"""Stability of the Chang'e 6 orbiter's 2026 orbit in the real (ephemeris) model.

    python scripts/dyn_ce6.py            # all steps -> plots/data/dyn_ce6.npz, dyn_ce6.json
    python scripts/dyn_ce6.py ref sk     # only some steps (others are read back from the files)

Steps
  match   the CR3BP L2 vertical member with CE6's period; CE6 in the pulsating synodic frame
  mono    one-revolution state-transition matrix along the flown track -> multipliers
  life    how long the orbit lasts with no further burns, from each apex and from the Nov fit
  ref     a burn-free reference: one ballistic trajectory through the whole year (multiple shooting)
  sk      linear station-keeping Monte Carlo about that reference: dv/year against navigation error
  fate    long-term fate of the Nov 2026 orbit with no control (clones)

Input: plots/data/year_traj_dv0.1.npz (dv_solve.py), plots/data/dyn_family.npz (dyn_cr3bp.py).
"""
import json, sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import vis_common as V  # noqa: E402
import dyn_cr3bp as C  # noqa: E402
from dyn_eph import Eph, MU_EM  # noqa: E402

OUT_NPZ, OUT_JSON = V.DATA / "dyn_ce6.npz", V.DATA / "dyn_ce6.json"
D = np.load(V.DATA / "year_traj_dv0.1.npz")
JD, Y, YM, AMR = D["jd"], D["y"], D["ym"], float(D["amr"])
NODES, DV, ACTIVE = D["nodes"], D["dv"], D["active"]
T_END_OBS = V.jd_tt("2026-11-30T05:12:00")          # last observation (Z84, Nov 30)
R_MOON, R_EARTH = 1737.4, 6378.14
_E = None


def eph():
    global _E
    if _E is None:
        _E = Eph(JD[0], JD[-1] + 1500, amr=AMR)
    return _E


def jsyn(t):
    """6x6 linear map, inertial geocentric (km, km/s) -> pulsating synodic state, at JD t."""
    E = eph()
    return np.array([E.to_synodic(t, e)[0] + [MU_EM, 0, 0, 0, 0, 0] for e in np.eye(6)]).T


def apexes(jd, syn, zmin=0.6):
    """Indices of the |z| maxima (sign change of the synodic vz far from the plane)."""
    vz = syn[:, 5]
    return np.where((vz[:-1] * vz[1:] < 0) & (np.abs(syn[:-1, 2]) > zmin))[0]


def passes(jd, syn, y=None, ym=None):
    """Plane crossings behind the Moon: (jd, x - x_moon, y) at z = 0, by linear interpolation."""
    z = syn[:, 2]
    k = np.where(z[:-1] * z[1:] < 0)[0]
    out = []
    for i in k:
        w = z[i] / (z[i] - z[i + 1])
        s = syn[i] + w * (syn[i + 1] - syn[i])
        out.append((jd[i] + w * (jd[i + 1] - jd[i]), s[0] - (1 - MU_EM), s[1]))
    return np.array(out).reshape(-1, 3)


# ------------------------------------------------------------------ match
def step_match():
    E = eph()
    syn = E.to_synodic(JD, Y)
    P = passes(JD, syn)
    period = 2 * np.polyfit(np.arange(len(P)), P[:, 0], 1)[0]
    period_mean = 2 * np.diff(P[:, 0]).mean()
    fam = np.load(V.DATA / "dyn_family.npz")
    Tn = 2 * np.pi * period_mean / C.T_SID
    q = C.find_member(fam["q"], Tn)[0]
    m = C.member(q, nsamp=1441)
    cj = C.jacobi(syn, MU_EM)
    dm = np.linalg.norm(YM[:, :3], axis=1)
    res = dict(period_fit_d=period, period_mean_d=period_mean, T_nondim=Tn,
               member=dict(x0=q[0], vy0=q[1], vz0=q[2], C=m["C"], zmax=m["zmax"], ymax=m["ymax"], xmin=m["xmin"],
                           xmax=m["xmax"], inc=m["inc"], dmoon_km=m["dmoon"] * C.A_EM, dmoon=m["dmoon"],
                           nu1=m["nu"][0].real, nu2=m["nu"][1].real,
                           lam1=float(m["nu"][0].real + np.sqrt(m["nu"][0].real ** 2 - 1)),
                           lam2=float(m["nu"][1].real + np.sqrt(m["nu"][1].real ** 2 - 1)),
                           vpass_kms=m["vpass"] * C.VU),
               ce6=dict(C_mean=cj.mean(), C_std=cj.std(), C_min=cj.min(), C_max=cj.max(),
                        zmax=np.abs(syn[:, 2]).max(), ymax=np.abs(syn[:, 1]).max(),
                        xmin=syn[:, 0].min(), xmax=syn[:, 0].max(),
                        pass_ratio_mean=P[:, 1].mean(), pass_ratio_std=P[:, 1].std(),
                        pass_ratio_min=P[:, 1].min(), pass_ratio_max=P[:, 1].max(),
                        pass_y_rms=np.sqrt((P[:, 2] ** 2).mean()), n_pass=len(P)))
    lam1, lam2 = res["member"]["lam1"], res["member"]["lam2"]
    res["member"]["efold1_d"] = period_mean / np.log(lam1)
    res["member"]["efold2_d"] = period_mean / np.log(lam2)
    arr = dict(syn=syn, cj=cj, pass_jd=P[:, 0], pass_dx=P[:, 1], pass_y=P[:, 2],
               pass_dem=np.interp(P[:, 0], JD, dm), mem_traj=m["traj"], mem_t=m["t"], mem_M=m["M"])
    return res, arr


# ------------------------------------------------------------------ mono
def step_mono(arr):
    E = eph()
    syn = arr["syn"]
    k = apexes(JD, syn)
    rows = []
    for a in range(len(k) - 2):
        i0, i1 = k[a], k[a + 2]
        yf, phi = E.flow(Y[i0], JD[i0], JD[i1], stm=True)
        M = jsyn(JD[i1]) @ phi @ np.linalg.inv(jsyn(JD[i0]))
        lam = np.linalg.eigvals(M); lam = lam[np.argsort(-np.abs(lam))]
        # half-revolution growth, for the cadence argument
        ih = k[a + 1]
        _, ph = E.flow(Y[i0], JD[i0], JD[ih], stm=True)
        rows.append([JD[i0], JD[i1] - JD[i0], abs(lam[0]), abs(lam[1]), abs(lam[2]), abs(lam[3]),
                     np.linalg.svd(phi[:3, 3:], compute_uv=False)[0],
                     np.linalg.svd(ph[:3, 3:], compute_uv=False)[0]])
    R = np.array(rows)
    res = dict(lam1_median=np.median(R[:, 2]), lam1_min=R[:, 2].min(), lam1_max=R[:, 2].max(),
               lam2_median=np.median(R[:, 3]), lam2_min=R[:, 3].min(), lam2_max=R[:, 3].max(),
               efold1_d=float(np.median(R[:, 1] / np.log(R[:, 2]))), efold2_d=float(np.median(R[:, 1] / np.log(R[:, 3]))),
               km_per_mms_one_rev=float(np.median(R[:, 6]) * 1e-6), km_per_mms_half_rev=float(np.median(R[:, 7]) * 1e-6))
    return res, dict(mono=R, apex_idx=k)


# ------------------------------------------------------------------ life
def _survive(args):
    """Ballistic run from (y0, t0): days until the orbit stops making its passes behind the Moon."""
    y0, t0, span = args
    E = Eph(t0, t0 + span + 2, amr=AMR)
    t = t0 + np.arange(0, span, 1 / 24.0)
    sol = E.flow(np.asarray(y0), t0, t0 + span, t_eval=t)
    yy = sol.y.T; tt = t0 + sol.t
    syn = E.to_synodic(tt, yy)
    P = passes(tt, syn)
    rm = np.linalg.norm(yy[:, :3] - E.moon(tt), axis=1)
    re = np.linalg.norm(yy[:, :3], axis=1)
    last, n = t0, 0
    for tp, dx, yv in P:
        ok = (0.05 < dx < 0.14) and abs(yv) < 0.04 and (tp - last) < 17.5
        if not ok:
            break
        last, n = tp, n + 1
    hit = "moon" if rm.min() < R_MOON else ("earth" if re.min() < R_EARTH + 120 else "")
    return last - t0, n, rm.min(), re.max(), hit


def step_life(arr, pool):
    k = arr["apex_idx"]
    jobs = [(Y[i], JD[i], 240.0) for i in k if JD[i] < T_END_OBS]
    out = list(pool.map(_survive, jobs))
    L = np.array([[j[1], o[0], o[1]] for j, o in zip(jobs, out)])
    # the Nov fit: nominal and 300 clones of its covariance (x4, the conservative cloud)
    st = json.load(open(V.ROOT / "orbits/2026-11-22_to_11-30/CE6_state_epoch2026-11-24.0TT.json"))
    x0, cov, ep = _state_cov(st)
    rng = np.random.default_rng(6)
    cl = rng.multivariate_normal(x0, 4 * cov, 300)
    oc = list(pool.map(_survive, [(c, ep, 240.0) for c in np.vstack([x0, cl])], chunksize=8))
    days = np.array([o[0] for o in oc]); npass = np.array([o[1] for o in oc])
    res = dict(apex_survival_days_median=float(np.median(L[:, 1])), apex_survival_days_min=float(L[:, 1].min()),
               apex_survival_days_max=float(L[:, 1].max()), apex_survival_passes_median=float(np.median(L[:, 2])),
               nov_nominal_days=float(days[0]), nov_nominal_passes=int(npass[0]),
               nov_clone_days_pct=[float(v) for v in np.percentile(days[1:], [5, 50, 95])],
               nov_clone_passes_pct=[float(v) for v in np.percentile(npass[1:], [5, 50, 95])], nov_epoch=ep)
    return res, dict(life=L, nov_clone_days=days, nov_clone_passes=npass)


def _state_cov(st):
    """Best state, formal covariance and epoch (JD TT) of the Nov fit."""
    return np.array(st["state_fo"], float), np.array(st["covariance_hpop_formal"], float), float(st["epoch_jd_tt"])


# ------------------------------------------------------------------ ref
def _seg(args):
    y0, t0, t1 = args
    E = Eph(t0, t1 + 1, amr=AMR)
    return E.flow(np.asarray(y0), t0, t1, stm=True)


def shoot_nodes(arr, per_half=4):
    """Node times: `per_half` equal steps between successive apexes, over the observed year."""
    k = arr["apex_idx"]
    ta = JD[k]
    t = np.concatenate([np.linspace(ta[i], ta[i + 1], per_half, endpoint=False) for i in range(len(ta) - 1)] + [[ta[-1]]])
    return t


def step_ref(arr, pool, per_half=4, itmax=40):
    """Multiple shooting with fixed node times: find node states with zero mismatch (a ballistic
    trajectory), staying as close as possible to the flown one (minimum-norm Newton steps)."""
    t = shoot_nodes(arr, per_half)
    n = len(t)
    X = np.array([np.interp(t, JD, Y[:, j]) for j in range(6)]).T
    X0 = X.copy()
    S = np.array([1.0, 1.0, 1.0, 1e6, 1e6, 1e6])           # scale: 1 km ~ 1 mm/s
    hist = []
    for it in range(itmax):
        out = list(pool.map(_seg, [(X[i], t[i], t[i + 1]) for i in range(n - 1)], chunksize=4))
        F = np.concatenate([(out[i][0] - X[i + 1]) * S for i in range(n - 1)])
        J = np.zeros((6 * (n - 1), 6 * n))
        for i in range(n - 1):
            J[6 * i:6 * i + 6, 6 * i:6 * i + 6] = (S[:, None] * out[i][1]) / S[None, :]
            J[6 * i:6 * i + 6, 6 * i + 6:6 * i + 12] = -np.eye(6)
        pos = np.sqrt((F.reshape(-1, 6)[:, :3] ** 2).sum(1)).max()
        vel = np.sqrt((F.reshape(-1, 6)[:, 3:] ** 2).sum(1)).max()
        hist.append((pos, vel))
        print(f"  ref it {it}: max mismatch {pos:.3e} km, {vel:.3e} mm/s", file=sys.stderr)
        if pos < 1e-3 and vel < 1e-3:              # 1 m, 1 um/s: the integrator floor
            break
        dz = np.linalg.lstsq(J, -F, rcond=None)[0]
        X = X + dz.reshape(n, 6) / S
    phis = np.array([o[1] for o in out])
    dev = np.linalg.norm(X[:, :3] - X0[:, :3], axis=1)
    dvel = np.linalg.norm(X[:, 3:] - X0[:, 3:], axis=1)
    # dense sampling of the reference, for plots and for its own passes
    E = eph()
    tt, yy = [], []
    for i in range(n - 1):
        te = np.arange(t[i], t[i + 1], 1 / 24.0)
        sol = E.flow(X[i], t[i], t[i + 1], t_eval=te)
        tt.append(t[i] + sol.t); yy.append(sol.y.T)
    tt, yy = np.concatenate(tt), np.vstack(yy)
    syn = E.to_synodic(tt, yy)
    P = passes(tt, syn)
    dflown = np.linalg.norm(yy[:, :3] - np.array([np.interp(tt, JD, Y[:, j]) for j in range(3)]).T, axis=1)
    res = dict(n_nodes=n, iterations=len(hist), final_mismatch_km=hist[-1][0], final_mismatch_mms=hist[-1][1],
               dist_to_flown_km_median=float(np.median(dflown)), dist_to_flown_km_p90=float(np.percentile(dflown, 90)),
               dist_to_flown_km_max=float(dflown.max()), span_days=float(t[-1] - t[0]),
               pass_ratio_mean=float(P[:, 1].mean()), pass_ratio_std=float(P[:, 1].std()),
               period_d=float(2 * np.diff(P[:, 0]).mean()))
    return res, dict(ref_t=t, ref_X=X, ref_phi=phis, ref_jd=tt, ref_y=yy, ref_syn=syn, ref_dflown=dflown,
                     ref_node_dev=dev, ref_node_dvel=dvel)


# ------------------------------------------------------------------ sk
def step_sk(arr, per_half=4, ntrial=400, seed=1):
    """Linear Monte Carlo of impulsive station-keeping about the ballistic reference.

    State deviation d (km, km/s) is carried node to node with the reference STMs.  Every `cad`
    nodes the navigator's estimate d_hat = d + n_od is used to choose the burn that minimises the
    predicted position deviation at two later target times (about 1 and 1.5 revolutions on), the
    target-point idea.  Errors: orbit determination (sig_r, sig_v), burn execution (1 % + 1 mm/s
    per axis), and an unmodelled acceleration, constant over each node interval (random walk in
    velocity of `sig_a_mms` mm/s per half revolution, the size of a 10 % SRP error)."""
    t, phis = arr["ref_t"], arr["ref_phi"]
    n = len(t)
    years = (t[-1] - t[0]) / 365.25

    def chain(i, j):                                  # STM from node i to node j
        P = np.eye(6)
        for m in range(i, j):
            P = phis[m] @ P
        return P

    def run(cad, sig_r, sig_v, sig_a_mms=7.0, horizon=None, exec_frac=0.01, exec_fix=1e-6, deadband=0.0, off=0):
        # Targets 1 and 1.5 revolutions on.  With a burn every node that choice is unstable in closed
        # loop (spectral radius 16 per revolution), so the shortest cadence targets the next 4 half-steps.
        horizon = horizon or ((2, 4, 6, 8) if cad == 1 else (2 * per_half, 3 * per_half))
        rng = np.random.default_rng(seed)
        tot = np.zeros(ntrial); nb = np.zeros(ntrial); peak = np.zeros(ntrial)
        gains = {}
        for i in range(off, n - 1, cad):
            js = [min(i + h, n - 1) for h in horizon]
            if js[0] <= i:
                continue
            A = np.vstack([chain(i, j)[:3] for j in js])          # position at the targets
            # dv = -G d_hat, least squares on the target positions, light damping on dv
            B = A[:, 3:]
            G = np.linalg.solve(B.T @ B + (1e3) ** 2 * np.eye(3), B.T @ A)   # damping: 1 km at target ~ 1 mm/s
            gains[i] = G
        for k in range(ntrial):
            d = np.concatenate([rng.normal(0, sig_r, 3), rng.normal(0, sig_v, 3)])
            for i in range(n - 1):
                if i in gains:
                    dh = d + np.concatenate([rng.normal(0, sig_r, 3), rng.normal(0, sig_v, 3)])
                    dv = -gains[i] @ dh
                    m = np.linalg.norm(dv)
                    if m > deadband:
                        dv_true = dv * (1 + rng.normal(0, exec_frac)) + rng.normal(0, exec_fix, 3)
                        d[3:] += dv_true
                        tot[k] += m; nb[k] += 1
                # unmodelled acceleration over the interval: velocity kick at mid-interval ~ at node
                kick = rng.normal(0, sig_a_mms * 1e-6 / np.sqrt(per_half), 3)
                d = phis[i] @ (d + np.concatenate([np.zeros(3), kick]))
                peak[k] = max(peak[k], np.linalg.norm(d[:3]))
        ok = peak < 2.0e4                                           # linear model only means something inside
        return dict(cad_days=float(cad * (t[-1] - t[0]) / (n - 1)), offset=off, sig_r_km=sig_r, sig_v_mms=sig_v * 1e6,
                    sig_a_mms=sig_a_mms, dv_per_year_median=float(np.median(tot[ok]) * 1e3 / years) if ok.any() else None,
                    dv_per_year_p90=float(np.percentile(tot[ok], 90) * 1e3 / years) if ok.any() else None,
                    burns_per_year=float(np.median(nb[ok]) / years) if ok.any() else None,
                    dv_per_burn_median=float(np.median(tot[ok] / np.maximum(nb[ok], 1)) * 1e3) if ok.any() else None,
                    peak_km_median=float(np.median(peak)), kept_fraction=float(ok.mean()))

    grid = []
    for cad in (1, 2, 4, 8):                         # 3.4, 6.7, 13.4, 26.8 d
        for sig_r, sig_v in ((0.1, 1e-6), (1.0, 3e-6), (3.0, 1e-5), (10.0, 3e-5), (30.0, 1e-4)):
            for sa in (0.0, 7.0, 20.0):
                grid.append(run(cad, sig_r, sig_v, sa))
    # where to burn, at one burn per half revolution: node 0 = apex, 2 = the lunar pass
    where = [run(per_half, 1.0, 3e-6, 7.0, off=o) for o in range(per_half)]
    return dict(grid=grid, where=where, years=years), {}


# ------------------------------------------------------------------ fate
def _fate(args):
    y0, t0, span = args
    E = Eph(t0, t0 + span + 2, amr=AMR)
    st = dict(why="bound", t=span)

    def ev_moon(t, y):
        return np.linalg.norm(y[:3] - E.moon(E._t0 + t)) - R_MOON
    def ev_earth(t, y):
        return np.linalg.norm(y[:3]) - (R_EARTH + 120)
    def ev_esc(t, y):
        return np.linalg.norm(y[:3]) - 3.0e6
    for e in (ev_moon, ev_earth, ev_esc):
        e.terminal = True
    sol = E.flow(np.asarray(y0), t0, t0 + span, events=(ev_moon, ev_earth, ev_esc), rtol=1e-10, atol=1e-8)
    for name, te in zip(("moon", "earth", "escape"), sol.t_events):
        if len(te):
            st = dict(why=name, t=float(te[0]))
    return st["why"], st["t"]


def step_fate(pool, nclone=400, span=1460.0):
    st = json.load(open(V.ROOT / "orbits/2026-11-22_to_11-30/CE6_state_epoch2026-11-24.0TT.json"))
    x0, cov, ep = _state_cov(st)
    rng = np.random.default_rng(66)
    cl = rng.multivariate_normal(x0, 4 * cov, nclone)
    out = list(pool.map(_fate, [(c, ep, span) for c in cl], chunksize=8))
    why = np.array([o[0] for o in out]); tt = np.array([o[1] for o in out])
    res = dict(n=nclone, span_days=span,
               fraction={w: float((why == w).mean()) for w in ("moon", "earth", "escape", "bound")},
               median_days={w: (float(np.median(tt[why == w])) if (why == w).any() else None) for w in ("moon", "earth", "escape")},
               first_days={w: (float(tt[why == w].min()) if (why == w).any() else None) for w in ("moon", "earth", "escape")})
    return res, dict(fate_why=why, fate_t=tt)


# ------------------------------------------------------------------ driver
def main():
    steps = sys.argv[1:] or ["match", "mono", "life", "ref", "sk", "fate"]
    res = json.load(open(OUT_JSON)) if OUT_JSON.exists() else {}
    arr = dict(np.load(OUT_NPZ, allow_pickle=False)) if OUT_NPZ.exists() else {}
    with ProcessPoolExecutor(8) as pool:
        for s in ["match", "mono", "life", "ref", "sk", "fate"]:
            if s not in steps:
                continue
            print(f"[{s}]", file=sys.stderr)
            if s == "match":
                r, a = step_match()
            elif s == "mono":
                r, a = step_mono(arr)
            elif s == "life":
                r, a = step_life(arr, pool)
            elif s == "ref":
                r, a = step_ref(arr, pool)
            elif s == "sk":
                r, a = step_sk(arr)
            else:
                r, a = step_fate(pool)
            res[s] = r; arr.update(a)
            json.dump(res, open(OUT_JSON, "w"), indent=1, default=float)
            np.savez(OUT_NPZ, **arr)
            if s != "sk":
                print(json.dumps(r, indent=1, default=float))


if __name__ == "__main__":
    main()
