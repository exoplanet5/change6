# Chang'e 6 orbiter on an Earth–Moon L2 vertical Lyapunov orbit

A dynamics study of the Chang'e 6 orbiter (2024-083A, NORAD 59627) after its 2025 December 12 lunar
flyby.

**Page (English / 中文):** <https://exoplanet5.github.io/change6/>. That address opens the short
version (`page/CE6_dynamics_v2.html`). The full page is
<https://exoplanet5.github.io/change6/page/CE6_dynamics.html>. Add `?lang=zh` or `?lang=both` to the
URL to choose the language.

Since the flyby, the orbiter has flown a figure-eight in the Earth–Moon rotating frame. It swings
about 310,000 km north and south of the Moon's orbit plane and crosses that plane about 35,000 km
behind the Moon every 13.4 days. The study identifies the orbit as a member of the L2 vertical
Lyapunov family, which no spacecraft is known to have flown before. It also measures the orbit's
instability and gives the statistics of its first year. No official source has published this orbit.
The identification and every number below come from this project's own analysis of public optical
astrometry.

## Results

| quantity | value |
|---|---|
| family member | L2 vertical Lyapunov, period 26.82 d (0.98 sidereal month), 55.2° to the Moon's orbit plane |
| match to the flown track | z ±0.808 vs ±0.820, y ±0.257 vs ±0.282 Earth–Moon distances; Jacobi constant 2.076 vs 2.063 ± 0.017 |
| data | 232 optical positions from 30 stations, 2025 Nov – 2026 Nov |
| instability | two unstable modes, error growth ×451 and ×19 per revolution (e-folding 4.4 d and 9.1 d) |
| lunar passes in 2026 | 25, every 12.3–14.3 d, 33,100–37,300 km behind the Moon; every pass is an occultation as seen from Earth |
| reconstructed burns in 2026 | 20 burns, 4.65 m/s in total (median 0.19 m/s) |
| without control | the orbit keeps its passes for a median of 34 d; over 4 years, 35 % escape to solar orbit and 58 % stay in Earth–Moon space |
| 2025 insertion | ballistic lunar flyby on 2025 Dec 12 (1,440 km altitude), then a 5.3 m/s burn on Dec 17 |

The burns come from a reconstruction: one trajectory with the fewest burns of at least 0.1 m/s that
fits all the astrometry. It shows the smallest corrections the data require, not the burns that were
actually flown. The report lists the caveats.

## Contents

| path | holds |
|---|---|
| `page/` | The two bilingual pages, each one self-contained HTML file. Their templates are in `page/src/`, and `scripts/build_page.py` builds them |
| `reports/CE6 L2 vertical Lyapunov dynamics.md` | The written report: the literature plus this project's computations |
| `research_notes/CE6 L2 vertical Lyapunov dynamics/` | The notes behind the report: vertical Lyapunov theory, missions flown and proposed, the CE6 extended mission, station-keeping, and the numerical results of this project |
| `plots/` | Figures `01`–`14` and the video `CE6_figure8_2026.mp4` (the 2026 orbit in the rotating frame) |
| `plots/data/` | Saved results: the reconstructed 2026 trajectory and its burns, the CR3BP family, the stability results, the insertion fit and the statistics |
| `orbits/` | The orbit fits of the observing windows that the reconstruction starts from |
| `scripts/` | The analysis code (see below) |

## Scripts

| script | does |
|---|---|
| `dyn_cr3bp.py` | the L2 vertical family and its stability in the CR3BP → `plots/data/dyn_family.npz` |
| `dyn_eph.py` | a point-mass ephemeris integrator (Earth, Moon and Sun from DE440s, plus SRP) with the state-transition matrix |
| `dv_solve.py` | the connected 2026 trajectory with a minimum burn size → `plots/data/year_traj_dv0.1.npz` |
| `dyn_ce6.py` | CE6 in the ephemeris model: multipliers, burn-free orbit, survival, station-keeping → `plots/data/dyn_ce6.*` |
| `dyn_insertion.py` | the 2025 December insertion and flyby fit → `plots/data/insertion.*` |
| `dyn_plots.py`, `evo_plots.py`, `vis_plots.py`, `stats_plots.py` | figures 07–09, 10–13, 01–06 and 14 |
| `vis_video.py` | the video (needs ffmpeg) |
| `build_page.py` | `page/CE6_dynamics.html`; with `v2`, `page/CE6_dynamics_v2.html` |

```bash
python scripts/dyn_cr3bp.py
python scripts/dyn_ce6.py
python scripts/dyn_plots.py
python scripts/stats_plots.py
python scripts/build_page.py && python scripts/build_page.py v2
```

The astrometry is not in this repository, and neither are the earlier measurement and orbit-fitting
steps. The scripts that read the observations (`dv_solve.py`, `dyn_insertion.py` and `evo_plots.py`)
therefore cannot be rerun from this repository alone. Their results are saved in `plots/data/` and
`plots/`. The scripts also use local tools that are not published here: the HPOP propagator and a
shared plot style module.
