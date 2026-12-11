#!/usr/bin/env python
"""Summary statistics of the CE6 study, from the saved results only (nothing is re-integrated).

    python scripts/stats_plots.py     # -> plots/data/stats.json, plots/14_statistics.png   (a few seconds)

Reads plots/data/{year_traj_dv0.1.npz, year_summary_dv0.1.json, dyn_ce6.npz, dyn_ce6.json, dyn_family.npz,
insertion.json, evo.json} and the observation lists.  The numbers quoted in the version-2 page
(page/src/template_v2.html) come from stats.json.
"""
import json, sys
from collections import Counter
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
import vis_common as V  # noqa: E402

S = V.style()
OBJ = "Chang'e 6 orbiter (2024-083A)"
CE6C, MOONC = S.ACCENT, "#cfd6dd"


def wilson(k, n, z=1.96):
    """Wilson 95 % interval of a proportion, in per cent."""
    p = k / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return 100 * (c - h), 100 * (c + h)


def pct(a, q):
    return [float(v) for v in np.percentile(a, q)]


def collect():
    D = np.load(V.DATA / "year_traj_dv0.1.npz")
    Y = json.load(open(V.DATA / "year_summary_dv0.1.json"))
    A = np.load(V.DATA / "dyn_ce6.npz")
    R = json.load(open(V.DATA / "dyn_ce6.json"))
    F = np.load(V.DATA / "dyn_family.npz")
    I = json.load(open(V.DATA / "insertion.json"))
    out = {}
    # ---- astrometry
    import evo_plots as E
    obs = E.all_obs()
    codes = Counter(o["code"] for o in obs)
    TR = json.load(open(V.DATA / "evo.json"))["tracklets"]          # station-nights as counted for figure 11
    rms = Y["fit"]["rms_arcsec"]; nob = Y["fit"]["nobs"]
    wins = [("Nov 28–Dec 10", I["final"]["windows"]["Nov 28 - Dec 10"]["n"], I["final"]["windows"]["Nov 28 - Dec 10"]["rms"]),
            ("Dec 13–15", I["final"]["windows"]["Dec 13 - 15"]["n"], I["final"]["windows"]["Dec 13 - 15"]["rms"])]
    lab = dict(jan="Dec 29–Jan 6", feb="Jan 30–Feb 6", mar="Feb 26–Mar 6", apr="Apr 23", may="May 2–4", jul="Jul 5–6",
               aug="Aug 1", oct="Oct 1", nov="Nov 22–30")
    wins += [(lab[k], nob[k], rms[k]) for k in lab]
    t = np.array(sorted(o["jd"] for o in obs if o["jd"] > 2461038))
    gaps = np.diff(t)
    out["astrometry"] = dict(n_obs=len(obs), n_stations=len(codes), n_station_nights=TR["n_nights"], n_2026=Y["fit"]["n_obs"],
                             top_stations=codes.most_common(6), windows=[dict(label=w[0], n=w[1], rms=w[2]) for w in wins],
                             longest_gap_d=float(gaps.max()), gaps_over_30d=[float(g) for g in sorted(gaps[gaps > 30])],
                             chi2=Y["fit"]["chi2"], n_resid=2 * Y["fit"]["n_obs"])
    # ---- burns
    act = D["active"]; dv = np.linalg.norm(D["dv"][act], axis=1); bt = D["nodes"][act]
    bz = np.interp(bt, D["jd"], D["rot"][:, 2])
    yr = (D["nodes"][-1] - D["jd"][0]) / 365.25                  # first to last observation (the prediction after it has no burns)
    out["burns"] = dict(n=int(act.sum()), n_candidates=Y["fit"]["n_candidates"], total=float(dv.sum()), per_year=float(dv.sum() / yr),
                        per_burn_days=float(yr * 365.25 / act.sum()), mean=float(dv.mean()), median=float(np.median(dv)), q25_75=pct(dv, [25, 75]), min=float(dv.min()),
                        max=float(dv.max()), spacing_mean=float(np.diff(bt).mean()), spacing_median=float(np.median(np.diff(bt))),
                        spacing_min_max=[float(np.diff(bt).min()), float(np.diff(bt).max())],
                        n_north=int((bz > 0).sum()), n_south=int((bz < 0).sum()), n_far=int((np.abs(bz) > 0.5).sum()),
                        n_le_015=int((dv <= 0.15).sum()), n_ge_03=int((dv >= 0.3).sum()), years=float(yr))
    # ---- passes
    pj, pd = A["pass_jd"], A["pass_dx"]
    km = np.array([p["d_km"] for p in Y["passes_final"]])
    iv = np.diff(pj)
    out["passes"] = dict(n=len(pj), interval_mean=float(iv.mean()), interval_min_max=[float(iv.min()), float(iv.max())],
                         interval_sd=float(iv.std()), km_min_max=[float(km.min()), float(km.max())], km_mean=float(km.mean()),
                         ratio_mean=float(pd.mean()), ratio_sd=float(pd.std()), ratio_mean_wo_first=float(pd[1:].mean()),
                         ratio_sd_wo_first=float(pd[1:].std()), interval_model_rms_d=R["plots"]["interval_pred_rms_d"])
    # ---- multipliers on the flown track
    M = A["mono"]; m = R["match"]["member"]
    out["multipliers"] = dict(n=len(M), lam1=pct(M[:, 2], [0, 25, 50, 75, 100]), lam2=pct(M[:, 3], [0, 25, 50, 75, 100]),
                              lam1_cr3bp=m["lam1"], lam2_cr3bp=m["lam2"], lam1_sd_pct=float(100 * M[:, 2].std() / M[:, 2].mean()),
                              lam2_sd_pct=float(100 * M[:, 3].std() / M[:, 3].mean()),
                              neutral=pct(np.r_[M[:, 4], M[:, 5]], [0, 50, 100]))
    # ---- natural orbit
    d = A["ref_dflown"]
    out["natural"] = dict(pcts=pct(d, [10, 50, 90, 100]), span_d=R["ref"]["span_days"], nodes=R["ref"]["n_nodes"])
    # ---- survival
    L = A["life"]; nd = A["nov_clone_days"][1:]; npz = A["nov_clone_passes"][1:]
    out["survival"] = dict(n_apex=len(L), apex_days=pct(L[:, 1], [0, 25, 50, 75, 100]), apex_passes=Counter(int(v) for v in L[:, 2]),
                           n_clones=len(nd), clone_days=pct(nd, [5, 50, 95]), clone_passes=Counter(int(v) for v in npz))
    # ---- fate
    why, tf = A["fate_why"], A["fate_t"]; n = len(why)
    fate = {}
    for w in ("escape", "earth", "moon", "bound"):
        k = int((why == w).sum()); lo, hi = wilson(k, n)
        fate[w] = dict(n=k, pct=100 * k / n, lo=lo, hi=hi)
        if w != "bound" and k:                       # a class can be empty (no lunar impact among the 2026-12 clones)
            fate[w].update(first_d=float(tf[why == w].min()), median_d=float(np.median(tf[why == w])))
    for yv in (1, 2, 3, 4):
        fate[f"gone_by_{yv}y"] = float(100 * ((why != "bound") & (tf <= 365.25 * yv)).sum() / n)
    out["fate"] = dict(n=n, **fate)
    # ---- family
    inc, T, nu1, nu2 = F["inc"], F["T"] * float(F["TU"]), F["nu1"].real, F["nu2"].real
    two = nu2 > 1.0
    out["family"] = dict(n_members=len(inc), T_min_max=[float(T.min()), float(T.max())], C_min_max=[float(F["C"].min()), float(F["C"].max())],
                         nu1_min_interior=float(nu1[(inc > 5) & (inc < 40)].min()), nu1_max_interior=float(nu1[inc > 25].max()),
                         inc_two_unstable=[float(inc[two].min()), float(inc[two].max())])
    # ---- station-keeping grid (median and 90th percentile, m/s per year)
    g = [r for r in R["sk"]["grid"] if r["sig_a_mms"] == 7.0]
    out["sk"] = [dict(cad=round(r["cad_days"], 1), sr=r["sig_r_km"], sv=r["sig_v_mms"], med=r["dv_per_year_median"], p90=r["dv_per_year_p90"],
                      burns=r["burns_per_year"], kept=r["kept_fraction"]) for r in g]
    out["insertion"] = dict(n=I["final"]["n"], rms=I["final"]["rms"], burns=I["final"]["burns"], flyby=I["final"]["flyby"],
                            total=float(sum(b["dv_ms"] for b in I["final"]["burns"])))
    return out, dict(D=D, A=A, R=R, dv=dv, iv=iv)


def figure(st, raw):
    A, R, dv = raw["A"], raw["R"], raw["dv"]
    fig, axs = plt.subplots(2, 3, figsize=(16, 9.4))
    fig.subplots_adjust(left=0.05, right=0.985, top=0.875, bottom=0.08, hspace=0.36, wspace=0.27)
    V.header(fig, f"{OBJ} · the 2026 orbit in numbers",
             "statistics of the astrometry, the reconstructed burns, the measured instability and the uncontrolled outcome · "
             "burns are a reconstruction from astrometry, not measured burns")
    tl = dict(color=S.FGDIM, fontsize=10)
    # (a) positions and residuals per window
    ax = axs[0, 0]; W = st["astrometry"]["windows"]; x = np.arange(len(W))
    ax.bar(x, [w["n"] for w in W], color=CE6C, width=0.62, alpha=0.85)
    ax.set_xticks(x, [w["label"] for w in W], rotation=38, ha="right", fontsize=7.5); ax.set_ylabel("positions"); ax.grid(axis="x", visible=False)
    a2 = ax.twinx(); a2.plot(x, [w["rms"] for w in W], "D", color=S.SUN, ms=5.5); a2.set_ylim(0, 1.3); a2.grid(False)
    a2.set_ylabel("residual rms  [arcsec]", color=S.SUN, labelpad=4); a2.tick_params(axis="y", colors=S.SUN)
    ax.set_ylim(0, 60)
    ax.set_title(f"{st['astrometry']['n_obs']} positions · {st['astrometry']['n_stations']} stations · 11 windows", **tl)
    # (b) burn sizes
    ax = axs[0, 1]; b = st["burns"]
    ax.hist(np.maximum(dv, 0.1001), bins=np.arange(0.10, 0.66, 0.05), color=S.WARN, alpha=0.88, edgecolor="#05070a")   # two burns are held at the floor
    ax.axvline(b["median"], color="w", lw=1.2, ls=(0, (5, 3))); ax.axvline(0.1, color=S.FGDIM, lw=1.0, ls=":")
    ax.text(b["median"] + 0.012, 6.55, f"median {b['median']:.2f} m/s", color="w", fontsize=8.5)
    ax.text(0.094, 0.35, "0.1 m/s floor", color=S.FGDIM, fontsize=8, ha="right", rotation=90, va="bottom")
    ax.text(0.97, 0.80, f"{b['n']} burns · {b['total']:.2f} m/s\n{b['per_year']:.1f} m/s per year\none per {b['per_burn_days']:.0f} d on average",
            transform=ax.transAxes, ha="right", va="top", fontsize=9, color=S.FG, linespacing=1.5)
    ax.set_xlim(0, 0.66); ax.set_ylim(0, 7.2); ax.set_xlabel("burn size  [m/s]"); ax.set_ylabel("number of burns")
    ax.set_title("reconstructed burns of 2026", **tl)
    # (c) growth factors relative to the CR3BP
    ax = axs[0, 2]; M = A["mono"]; m = R["match"]["member"]
    r1, r2 = M[:, 2] / m["lam1"], M[:, 3] / m["lam2"]
    bins = np.arange(0.84, 1.26, 0.03)
    ax.hist([r1, r2], bins=bins, color=[S.WARN, S.OK], alpha=0.9, edgecolor="#05070a",
            label=[f"first mode (CR3BP {m['lam1']:.0f})", f"second mode (CR3BP {m['lam2']:.1f})"])
    ax.axvline(1, color="w", lw=1.2, ls=(0, (5, 3)))
    ax.set_xlabel("growth per revolution on the flown track ÷ CR3BP value"); ax.set_ylabel(f"number of apexes (of {len(M)})")
    ax.legend(loc="upper right", fontsize=8.5); ax.set_title("measured instability against the CR3BP member", **tl)
    # (d) distance of the burn-free orbit from the flown track
    ax = axs[1, 0]; d = np.sort(A["ref_dflown"]); p = st["natural"]["pcts"]
    ax.plot(d, 100 * np.arange(1, len(d) + 1) / len(d), color=CE6C, lw=1.8)
    for v, q in zip(p[1:], (50, 90, 100)):
        ax.plot([v, v], [0, q], color=S.FGDIM, lw=0.9, ls=":")
        ax.text(v + 4, q - 7, f"{v:.0f} km" + ("" if q < 100 else " max"), color=S.FG, fontsize=8.5)
    ax.set_xlim(0, 290); ax.set_ylim(0, 102); ax.set_xlabel("distance from the burn-free orbit to the flown track  [km]")
    ax.set_ylabel("share of the 322 days  [%]"); ax.set_title("a natural orbit shadows the track all year", **tl)
    # (e) survival with no burns
    ax = axs[1, 1]; L = A["life"][:, 1]; nd = A["nov_clone_days"][1:]
    bins = np.arange(12, 66, 3)
    ax.hist(nd, bins=bins, weights=np.full(len(nd), 100 / len(nd)), color=MOONC, alpha=0.45, edgecolor="#05070a",
            label=f"{len(nd)} clones of the Nov 22–30 orbit")
    ax.hist(L, bins=bins, weights=np.full(len(L), 100 / len(L)), histtype="step", color=S.SUN, lw=1.8, label=f"{len(L)} starts along the 2026 track")
    ax.axvline(np.median(L), color=S.SUN, lw=1.0, ls=(0, (5, 3)))
    ax.text(np.median(L) + 0.8, 0.70, f"median {np.median(L):.0f} d", color=S.SUN, fontsize=8.5, transform=ax.get_xaxis_transform())
    ax.set_xlabel("days the lunar passes continue with no burns"); ax.set_ylabel("share  [%]")
    ax.set_ylim(0, 62); ax.legend(loc="upper right", fontsize=8.5); ax.set_title("life of the orbit without station-keeping", **tl)
    # (f) fate
    ax = axs[1, 2]; f = st["fate"]
    rows = [("still in Earth–Moon space", "bound", MOONC), ("escaped to solar orbit", "escape", S.WARN),
            ("re-entered at Earth", "earth", CE6C), ("hit the Moon", "moon", S.OK)]
    for i, (lab, k, col) in enumerate(rows):
        r = f[k]; yv = len(rows) - 1 - i
        ax.barh(yv, r["pct"], color=col, height=0.42, alpha=0.88)
        ax.plot([r["lo"], r["hi"]], [yv, yv], color="w", lw=1.4)
        ax.text(r["hi"] + 1.5, yv, f"{r['pct']:.1f} %  ({r['n']})", va="center", fontsize=9, color=S.FG)
        ax.text(0.8, yv + 0.33, lab, va="center", fontsize=9, color=S.FGDIM)
    ax.set_yticks([]); ax.set_xlim(0, 80); ax.set_ylim(-0.45, len(rows) - 0.4); ax.grid(axis="y", visible=False)
    ax.set_xlabel("share of 400 clones after 4 years  [%]")
    ax.text(0.98, 0.04, "white line: 95 % interval", transform=ax.transAxes, ha="right", fontsize=8.5, color=S.FGDIM)
    ax.set_title("fate of the November 2026 orbit if abandoned", **tl)
    V.credit(fig)
    V.save_fig(fig, str(V.PLOTS / "14_statistics.png"))
    print("wrote 14_statistics.png")


if __name__ == "__main__":
    st, raw = collect()
    json.dump(st, open(V.DATA / "stats.json", "w"), indent=1, default=float)
    print(json.dumps(st, indent=1, default=float))
    figure(st, raw)
