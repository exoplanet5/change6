# Chang'e 6 orbiter on an Earth–Moon L2 vertical Lyapunov orbit

A dynamics study of the Chang'e 6 orbiter (2024-083A, NORAD 59627) after its 2025 December 12 lunar
flyby, and an interactive 3D view of its track.

- **3D view:** <https://exoplanet5.github.io/change6/> is `index.html` itself, with no redirect: the orbiter from
  2025 Nov 9 to 2027 Feb 1 in an inertial and an Earth–Moon rotating frame, with sky charts for a ground site.
  See "Interactive 3D view" below.
- **Dynamics study (English / 中文):** <https://exoplanet5.github.io/change6/page/CE6_dynamics_v2.html>, also
  linked from the 3D view's **?** panel. Add `?lang=zh` or `?lang=both` to choose the language.

Since the flyby, the orbiter has flown a figure-eight in the Earth–Moon rotating frame. It swings
about 310,000 km north and south of the Moon's orbit plane and crosses that plane about 35,000 km
behind the Moon every 13.4 days. The study identifies the orbit as a member of the L2 vertical
Lyapunov family, which no spacecraft is known to have flown before. It also measures the orbit's
instability and gives the statistics of its first year. No official source has published this orbit.
The identification and every number below come from this project's own analysis of public optical
astrometry.

**Still held (update of 2026 Dec 26).** Sixteen positions of 2026 Dec 19–25 found the orbiter 2–3′ (210–330 km)
from where the Nov 30 solution, carried on with no burn, had put it three weeks and two lunar passes later, so it
is still on the figure-eight. A new orbit window (`orbits/2026-12-19_to_12-25/`, 16 positions, 0.33″) and five more
November positions went into the reconstruction: 212 positions of 2026, 21 burns, 4.83 m/s in total. Linking
December to the earlier track needs two more burns of 0.10 m/s, near Dec 5 and Dec 13. The passes of Dec 9
(37,800 km) and Dec 23 (33,500 km) came as forecast. With no further burn the new prediction keeps the pattern
through the passes of 2027 Jan 5 and Jan 19 and loses it at the end of January; it is good to 5′ until about
Jan 12 (`orbits/custody/STATUS.md`). The 3D view is rebuilt with this trajectory. **The Results table, figures
01–14, the report and the dynamics page below still describe the Dec 9 solution** (data to Nov 30, 20 burns).
`scripts/custody.py` is the routine that made this update: it takes in new astrometry, checks it against the last
prediction, fits the new window, extends the trajectory, forecasts and rebuilds the page.

**One year on (update of 2026 Dec 9).** Four positions of 2026 Nov 30 extend the last window through
the Nov 26 lunar pass: no burn was needed there, and the orbit is now known eight times better. The
trajectory is carried as a prediction to 2026 Dec 12 19:27 UTC, one year after the flyby. An
anniversary video (4.8 min, 4K, with music; not in this repository, `scripts/anniv_video.py` makes it)
starts in the inertial frame with the flyby, lets the view turn with the Moon until
the loop folds into the figure-eight, explains why it is an 8 (two motions; the 8 on the sky around the
Moon, also at true scale on a night sky from 40° N; the Sun, a BeiDou IGSO satellite and Chang'e 6 folding from
tilted circles into 8s together), grows the vertical Lyapunov
family out of L2 up to the orbiter's member, and ends on 2026 Dec 12. The observations come from the asteroid-observing
community, through the Minor Planet Center; the orbit is this project's fit, not an official release.

## Results

| quantity | value |
|---|---|
| family member | L2 vertical Lyapunov, period 26.82 d (0.98 sidereal month), 55.2° to the Moon's orbit plane |
| match to the flown track | z ±0.808 vs ±0.820, y ±0.257 vs ±0.282 Earth–Moon distances; Jacobi constant 2.076 vs 2.063 ± 0.017 |
| data | 235 optical positions from 31 stations, 2025 Nov 28 – 2026 Nov 30 |
| instability | two unstable modes, error growth ×451 and ×19 per revolution (e-folding 4.4 d and 9.1 d) |
| lunar passes in 2026 | 25 from Jan 8 to Nov 26, every 12.3–14.3 d, 33,100–37,300 km behind the Moon, and one predicted for Dec 9 (37,800 km); every pass is an occultation as seen from Earth |
| reconstructed burns in 2026 | 20 burns, 4.63 m/s in total (median 0.18 m/s) |
| without control | the orbit keeps its passes for a median of 34 d; over 4 years, 41 % escape to solar orbit and 57 % stay in Earth–Moon space |
| forecast | pass on 2026 Dec 9 16:24 UTC at 37,800 km; on Dec 12 19:27 UTC 417,200 km from the Earth, good to about 1′; without a burn the pattern ends after the Dec 23 pass |
| 2025 insertion | ballistic lunar flyby on 2025 Dec 12 (1,440 km altitude), then a 5.3 m/s burn on Dec 17 |

The burns come from a reconstruction: one trajectory with the fewest burns of at least 0.1 m/s that
fits all the astrometry. It shows the smallest corrections the data require, not the burns that were
actually flown. The report lists the caveats.

## Interactive 3D view

`index.html` is one self-contained file (3.3 MiB; it needs WebGL 2 and also opens from a local
copy). The **?** button on the page explains the frames and the caveats.

- **3D stage.** Earth, Moon and orbiter to scale, the Sun, 9,827 Hipparcos stars with constellation lines,
  Earth–Moon L1–L5 and Sun–Earth L1 / L2.
- **Two frames** (keys 1 and 2). ECI: ICRF axes and true distances. EM rotating: the Moon stays on +x and
  lengths are divided by the instantaneous Earth–Moon distance, so the Moon and L1–L5 stay fixed and the
  figure-eight closes on itself; the CR3BP family member of period 26.82 d is drawn under the track.
- **Timeline.** Four phases: return leg, flyby insertion, vertical orbit, prediction. It also marks the
  observing nights, the 24 fitted burns and the 31 lunar passes. Drag to scrub, wheel to zoom.
- **Ground site.** A latitude / longitude box, five presets (Mauna Kea is the default) and a world map to
  click. For that site the page draws the all-sky chart with the figure-eight, the same sky centred on the
  Moon with the horizon, the altitude over ±12 hours, and the topocentric RA / Dec, altitude, azimuth,
  range and sky motion.
- **Phones.** On a narrow screen the 3D stage stays pinned and the panels scroll past it.

What the track is:

| span (UTC) | source |
|---|---|
| 2025 Nov 9 – Nov 28 | the insertion fit carried backward; no data, indicative only (dashed) |
| 2025 Nov 28 – 2026 Dec 25 | the reconstruction: insertion fit, then the 2026 trajectory with its 21 burns |
| 2026 Dec 25 – 2027 Feb 1 | prediction with no further burn (dashed); it keeps the pattern through the Jan 5 and Jan 19 passes |

The Sun–Earth L2 stay before 2025 November is not drawn, because this project has no data for it.

Checks: the page's own interpolation and geometry agree with the propagator to 0.08 km and with astropy to
10″ in altitude and azimuth and 0.17″ in J2000 topocentric RA / Dec (`scripts/c3d_check.py`). The page uses
precession and mean sidereal time only and no refraction, and it does not model brightness. Layout and touch
were tested in Chrome's device emulation (`scripts/c3d_phone_test.mjs`), not on a real phone or in Safari.

## Contents

| path | holds |
|---|---|
| `index.html` | The interactive 3D view and the site's home page, one self-contained HTML file. Its source is `page/src/c3d/` (JavaScript modules, the exported track, textures, star data, three.js r170) |
| `page/CE6_dynamics_v2.html` | The bilingual dynamics page, one self-contained HTML file. Its template is `page/src/template_v2.html`, and `scripts/build_page.py v2` builds it |
| `reports/CE6 L2 vertical Lyapunov dynamics.md` | The written report: the literature plus this project's computations |
| `research_notes/CE6 L2 vertical Lyapunov dynamics/` | The notes behind the report: vertical Lyapunov theory, missions flown and proposed, the CE6 extended mission, station-keeping, and the numerical results of this project |
| `plots/` | Figures `01`–`14` and the video `CE6_figure8_2026.mp4` (the 2026 orbit in the rotating frame, with the burn history) |
| `plots/data/` | Saved results: the reconstructed 2026 trajectory and its burns, the CR3BP family, the stability results, the insertion fit and the statistics |
| `orbits/` | The orbit fits of the observing windows that the reconstruction starts from; `2026-12-19_to_12-25/` is the latest. `orbits/custody/` holds the last recovery check, the forecast, `STATUS.md` and the current ephemeris |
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
| `vis_video.py` | the 2026 rotating-frame video (needs ffmpeg) |
| `anniv_video.py` | the anniversary video, 4K: inertial frame → rotating frame, the family, the year (needs ffmpeg, Montserrat and Bebas Neue; the music file and the video are not in the repository, see `assets/music/SOURCE.md`) |
| `build_page.py v2` | `page/CE6_dynamics_v2.html` |
| `custody.py` | the update routine: `ingest` new astrometry, `check` it against the last prediction, `fit` the new window (find_orb), `solve` (`dv_solve.py --extend`), `forecast` (clones), `page`, `status` → `orbits/custody/` (needs the astrometry, find_orb and HPOP) |
| `c3d_export.py` | the 3D view's track: re-integrates the saved insertion and 2026 solutions and carries the last one to the end of its prediction, a month past the last observation → `page/src/c3d/data/ce6_ephem.json` (needs HPOP) |
| `c3d_build.mjs` | bundles `page/src/c3d/` into `index.html` (node with esbuild) |
| `c3d_check.py`, `c3d_phone_test.mjs` | the 3D view's arithmetic against HPOP and astropy; its phone layouts and panel toggles in Chrome (Playwright) |

```bash
python scripts/dyn_cr3bp.py
python scripts/dyn_ce6.py
python scripts/dyn_plots.py
python scripts/stats_plots.py
python scripts/build_page.py v2
node scripts/c3d_build.mjs          # the 3D view, from the track already in page/src/c3d/data
```

The astrometry is not in this repository, and neither are the earlier measurement and orbit-fitting
steps. The scripts that read the observations (`custody.py`, `dv_solve.py`, `dyn_insertion.py` and `evo_plots.py`)
therefore cannot be rerun from this repository alone. Their results are saved in `plots/data/` and
`plots/`. The scripts also use local tools that are not published here: the HPOP propagator and a
shared plot style module.

## License

The code, text, figures and results of this project are under the MIT License (`LICENSE`).

Third-party material bundled for the 3D view keeps its own terms: three.js r170 (MIT,
`page/src/c3d/vendor/three/LICENSE`); the constellation lines and star names from d3-celestial (BSD 3-clause) and
the Hipparcos star list (`page/src/c3d/assets/STARDATA-LICENSE.txt`); the Earth maps from NASA Blue Marble and
NASA Earth Observatory and the Moon map from the LROC WAC mosaic (`page/src/c3d/assets/SOURCES.md`). The
observations behind the orbit come from the asteroid-observing community through the Minor Planet Center.
