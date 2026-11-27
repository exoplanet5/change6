# Chang'e 6 orbiter (2024-083A): ATLAS astrometry and orbits by window, 2025 Dec – 2026 Nov

**Online:** the bilingual dynamics page (English / 中文) is at <https://exoplanet5.github.io/change6/>
(source `page/src/template.html`, built by `scripts/build_page.py`). The written report is
`reports/CE6 L2 vertical Lyapunov dynamics.md`, and the notes behind it are in `research_notes/`.

**Not in this repository** (see `.gitignore`): the ATLAS cutouts and quick-looks (FITS / PNG) under
`catch/` and `meas/` (`catch.py cutouts catch/<run>` re-downloads them from SBN), the per-site search
ephemerides `catch/*/ephem/`, find_orb's raw `combined.json` / `total.json` under `catch/`, and the local
find_orb config `orbits/_fo_cfg/`. The scripts also need local tools that are not here: HPOP
(`~/ciscluar/hpop`), find_orb via the bill-gray skill's `fo_clean.py`, and the plot style of
`~/ciscluar/Change3/src/common.py`.

2026-11-24. Object: the Chang'e 6 orbiter, catalogued in `~/ciscluar/neocpsat/catalog.csv`
(history: `~/ciscluar/neocpsat/CHANGE6_HISTORY.md`). Since the mid-Dec 2025 reconfiguration it
sits in a strongly lunar-perturbed geocentric orbit (P ≈ 33–36 d, q ≈ 360–400k km). The goal of
this step is more astrometry before the cislunar dynamics work. ATLAS frames were found with the
`catch-atlas` tool (CATCH / SBN), and the target was measured in them with Gaia DR3 plates.

## Orbits by time

One row per observing window. Each window is a separate orbit: windows do not link across the
lunar passes every ~13–14 d (see `CHANGE6_HISTORY.md`). Elements are geocentric osculating, J2000
equator, at the epoch shown. "0x408" is fo's default Sun/Earth/Moon force model, which carries a
spurious acceleration (see "fo perturbers" below). "7fe" means all planets.

| window (obs arc) | obs | best orbit | epoch TT | i | Ω | e | P (d) | q / Q (10³ km) | force model | status |
|---|---|---|---|---|---|---|---|---|---|---|
| 2025 Nov 28 – Dec 15 | 42 (8D9R001) | neocpsat `_2025_11_28`, `_2025_12_02` pages | — | 29–30 | 359 | 0.77–0.79 | 75–85 | 168–174 / 1330–1460 | 0x408 | before the mid-Dec 2025 reconfiguration; not refit here |
| 2025 Dec 29 – 2026 Jan 6 | 33 (P13) | `catch/A2_jan/fit/fo_out/` | Jan 6.0 | 83.46 | 354.37 | 0.231 | 36.2 | 356 / 569 | 0x408 | search fit (8 d arc) |
| 2026 Jan 30 – Feb 6 | 26/27 (NEOCP + ATLAS) | `orbits/2026-01-30_to_02-06/` | Feb 6.0 | 84.835 | 346.311 | 0.0786 | 33.51 | 405 / 474 | 7fe + SRP, AMR 0.018 ± 0.006 | best available; not HPOP-checked |
| 2026 Feb 26 – Mar 6 | 42/44 (NEOCP + ATLAS) | `orbits/2026-02-26_to_03-06/` | Mar 6.0 | 83.935 | 340.837 | 0.0801 | 33.04 | 400 / 470 | 7fe + SRP, AMR 0.15 ± 0.05 (high) | best available; not HPOP-checked |
| Jan 30 – Mar 6 joint | 71 | `orbits/2026-01-30_to_03-06_joint-fails/` | — | | | | | | 0x408 + SRP | **no link**: every Feb obs is rejected by 1–2° |
| 2026 Apr 23 | 8 (40 min) | `catch/A6_apr/fit/fo_out/` | Apr 23.0 | 81.8 | 330.6 | — | — | — | 0x408 | plane only |
| 2026 May 2–4 | 8 | `catch/A7_may/fit/fo_out/` | May 4.0 | 79.21 | 329.01 | 0.092 | 33.65 | 400 / 481 | 0x408 | search fit (32 h arc) |
| 2026 Jul 5–6 | 10 | `catch/A8_jul/fit/fo_out/` | Jul 6.0 | 76.46 | 313.60 | 0.141 | 33.11 | 374 / 497 | 0x408 | search fit (16 h arc) |
| 2026 Aug 1 | 8 | `catch/A9_aug/fit/fo_out/` | Aug 2.0 | 74.52 | 308.59 | 0.165 | 33.70 | 368 / 513 | 0x408 | search fit (9 h arc) |
| 2026 Oct 1 | 4 (23 min) | `catch/A10_oct/fit/fo_out/` | Oct 2.0 | 74 ± 11 | 287 ± 39 | — | — | — | — | plane only |
| **2026 Nov 22 – 25** | **51 (NEOCP + P13)** | **`orbits/2026-11-22_to_11-25/`** | **Nov 24.0** | **62.459** | **284.155** | **0.1613** | **34.08** | **372 / 516** | **7fe, gravity only** | **precise: HPOP-validated; covariance, clones, ephemeris** |

The windows that only have a `catch/` search fit were fitted with fo's default force model and
have not been refit. Refitting them with 7fe is the next consistency step for the evolution study.

**Orbit plots and video (2026-11-26):** `plots/` shows the whole year and November in the inertial
and the Earth–Moon rotating frames, and `plots/CE6_figure8_2026.mp4` is a 79 s video of the year in
the rotating frame. There the orbit is a figure-8 that crosses behind the Moon every ~13.4 d. One
trajectory fits all 190 positions of 2026 with 20 burns of 0.10–0.58 m/s, 4.65 m/s in total: see
"Orbit visual plots" and "Burn history with a minimum burn size" at the end.

**Orbit dynamics (2026-11-26):** the orbit is the Earth–Moon L2 vertical Lyapunov family member of
period 26.82 d. It has two unstable directions (error growth ×451 and ×19 per revolution, e-folding
4.4 d and 9.1 d), which is why it needs a correction about every half revolution. See "Orbit
dynamics" at the end and the report `reports/CE6 L2 vertical Lyapunov dynamics.md`.

## Folder layout

| path | holds |
|---|---|
| `obs/` | Input astrometry: NEOCP apparitions `apparition_N.txt`, the ATLAS-extended sets `feb_ext.txt` and `mar_ext.txt`, and the P13 file `CE6-P13.txt` |
| `catch/<run>/` | ATLAS / CATCH frame searches, one per apparition. `fit/fo_out/` is the orbit each search was predicted from |
| `meas/` | ATLAS measurements and tracklets |
| `orbits/<first-obs>_to_<last-obs>/` | Orbit fits, one folder per window. The names sort in time order |
| `scripts/` | Measurement, fit and HPOP scripts. `nov_paths.py` holds the Nov window paths |
| `plots/` | Orbit figures `01`–`06` (`scripts/vis_plots.py`) and the video `CE6_figure8_2026.mp4` (`scripts/vis_video.py`); `plots/data/` holds the connected 2026 trajectory they are drawn from (`scripts/dv_solve.py`) |
| `plots/07`–`09` | Dynamics figures (`scripts/dyn_plots.py`); `plots/data/dyn_*` holds the CR3BP family and the stability results |
| `reports/`, `research_notes/` | The dynamics report (literature + this project's computations) and the notes behind it |

Inside each `orbits/<window>/` folder:

| path | holds |
|---|---|
| `CE6_elements_epoch<epoch>TT.txt` | **That window's best orbit**: fo elements and the geocentric state vector (AU, mAU/day), a copy of `best/elements.txt` |
| `best/` | The fo run of that orbit (`elements.json` has full precision; `covar.json`, `total.json` residuals) |
| `variants/<name>/` | Other fits of the same data (subsets, weights, force models), kept for comparison |

`orbits/2026-11-22_to_11-25/` also holds:

| path | holds |
|---|---|
| `CE6_state_epoch2026-11-24.0TT.json` | Best state (km, km/s) and 6×6 covariance, ready for HPOP |
| `ephem_P13_2026-11-25_12-20.csv` | HPOP ephemeris for P13 with 68 / 95 % sky uncertainty |
| `checks/` | `hpop_check.json`, `clones_summary.json`, `ephem_check.json`, `fit_variants.json`, and `fo_ephem_7fe/` (fo's ephemeris, used for the comparison) |
| `obs/` | fo input files built by `novfit.py` (weighted P13, combined sets) |

`orbits/_fo_cfg/` is the private find_orb config that `fo_clean` uses for every run here, so
`~/.find_orb` is never written.

Feb / Mar variant names:

| variant | fit |
|---|---|
| `p408_srp` | The original fit in the neocpsat catalog (`fofit.py`, fo default perturbers, SRP) |
| `p408_srp_fo_clean` | The same fit rerun through `fo_clean`; it is identical |
| `p408_grav` | Gravity only |
| `neocp_only_*` | Before the ATLAS obs were added |

The folders were sorted on 2026-11-25. The run records in the moved Feb / Mar folders
(`command.txt`, `fo_cmd.txt`) still show the old `fits/…` paths. The Nov window was refit in
place after the move, and its numbers are unchanged.

**Result: 22 new ATLAS positions on 7 site-nights** → `meas/CE6_atlas_new.obs`
(80-column, designation `CE6ATLS`, catalogue code `V` = Gaia DR3). In addition, 14 frames that
ATLAS had already reported were re-measured for validation.

**In the neocpsat catalog (2026-11-24):**
- `data/CE6ATL1.txt` holds the 14 Jan 30 – Feb 6 obs and `data/CE6ATL2.txt` the 8 Feb 26 – Mar 6
  obs. Each was added with `tracklet.py add` to its batch: `mpecs/Chang'e 6_combined_2026_01_30.html`
  (renamed from `_2026_02_01`; SRP) and `_2026_02_26.html` (renamed from `_2026_02_27`;
  gravity-only). Both are registered in `batch_fits.json`.
- The catalog rows of both batches were updated, and the history doc was updated.
- `data/index.html` was rebuilt locally and **not deployed**.

| night (UTC) | site | new obs | o mag | S/N | Gaia stars in plate | fo residuals (window fit) |
|---|---|---|---|---|---|---|
| 2026-01-30 | T05 | 3 | 17.4 | 6 | 123+ | 1.02″ rms |
| 2026-01-31 | T08 | 3 | 17.6 | 6–7 | 76+ | 0.84″ |
| 2026-02-01 | T08 | 4 | 17.0 | 7–9 | 62+ | 0.99″ (same night as ZTF I41 ZTF10B1) |
| 2026-02-06 | T05 | 4 | 17.3 | 6–8 | 197+ | 0.57″ |
| 2026-02-26 | T08 | 3 | 17.8 | 7–8 | 135+ | 0.49″ (night before discovery A11yM8N) |
| 2026-02-27 | T08 | 1 | 17.8 | 8 | 92+ | 0.31″ (a 9th T08 exposure that ATLAS did not report) |
| 2026-03-06 | T08 | 4 | 17.4 | 8–10 | 269+ | 0.72″ |

## What the new data do

The Feb window grows from 2.4 d to 7 d (Jan 30 – Feb 6), and the March window from 6.3 d to 9 d
(Feb 26 – Mar 6). Fits: `scripts/fofit.py`, now in `orbits/<window>/variants/`; SRP is on for arcs ≥ 7 d, as in
the neocpsat rule. These are the 0x408 fits; the current best (7fe) is in `orbits/<window>/best/`.

| fit | obs used | rms | i | Ω | e | P (d) | q / Q (10³ km) |
|---|---|---|---|---|---|---|---|
| Feb 1–3 only (old) | 13/13 | 0.50″ | 85.20 | 347.57 | 0.200 | 35.84 | 367 / 551 |
| **Jan 30 – Feb 6 (+ATLAS)** | 26/27 | 0.59″ | 84.83 | 346.31 | **0.079** | **33.51** | **405 / 474** |
| Feb 27 – Mar 5 (old) | 35/36 | 0.65″ | 84.49 | 341.02 | 0.086 | 33.64 | 402 / 478 |
| **Feb 26 – Mar 6 (+ATLAS)** | 42/44 | 0.47″ | 83.93 | 340.84 | 0.080 | 33.03 | 400 / 470 |

- The old Feb elements (e 0.20, Q 551k km) were an artefact of the 2.4-day arc (U 9.8). With
  ATLAS, the early-Feb orbit has nearly the same shape as the March orbit (e ≈ 0.08, P ≈ 33 d,
  q ≈ 400k km). The history table's "e 0.23 → 0.086" drop between Feb and Mar therefore needs
  revisiting; part of it was not real.
- **Feb and Mar still do not link.** The joint fit Jan 30 – Mar 6 keeps the March arc and
  rejects every Feb observation by 1–2°. Something changed the orbit between Feb 6 and Feb 26:
  a burn, or lunar perturbation that fo's force model does not absorb. That question belongs to
  the dynamics phase.
- Feb 8, 10 and 11 (W68): the Jan 30 – Feb 6 fit predicts these frames to σ 0.8–3″, at about
  o 17.7 (fo's magnitude runs 0.4–0.8 mag faint for this object), against a frame limit of
  18.2–18.8. **No consistent trail appears within ±170″ of the prediction.** This either brackets
  an orbit change to Feb 6–8, or CE6 faded (tumbling or phase). It is a useful constraint, but
  not proof. A non-detection is not proof of a maneuver.
- Mar 7 (M22): three frames show a faint source at a consistent offset of about (+1, −5)″ from the
  Feb 26 – Mar 6 prediction (σ 1.2″), at S/N 7.4 / 3.3 / 2.9. This is a crowded field with
  blends, so it is **marginal and not included**.

## Coverage: what ATLAS / CATCH does and does not hold

The searches started from one fo fit per apparition, over ±20 d, at 4σ, on all four ATLAS units;
1,078 `/fixed` queries in total. Runs are in `catch/<run>/` (matches.csv, cutouts, gallery.html).

| run | fit from | in-frame frames | detections |
|---|---|---|---|
| A2_jan | Dec 29 – Jan 6 (P13) | 33 | none accepted. Jan 10–15 frames have σ < 1″ but are predicted at 18.9–19.6, at the limit. The Jan 3 T08 pair was rejected (mags 1 mag apart, 5″ off with σ 0.8″) |
| A3_feb / P2_feb | Feb 1–3 → Jan 30 – Feb 6 | 35 | Jan 30, Jan 31, Feb 1, Feb 6 |
| A4_mar / P2_mar | Feb 27 – Mar 5 → Feb 26 – Mar 6 | 65 | Feb 26, Feb 27 (+1), Mar 6 |
| A6_apr | Apr 23 single tracklet (C467XQ1) | 8 | none (σ grows to degrees within a day) |
| A7_may | May 2–4 (M22/W68) | 20 | none. **The reported M22 May 2 and W68 May 4 frames are not in CATCH** |
| A8_jul | Jul 5–6 | 19 | reported T08 Jul 5 frames only |
| A9_aug | Aug 1 | 20 | reported T05 Aug 1 frames only. The Aug 2 T05 field is crowded, with star residuals only |
| A10_oct | Oct 1 (A11Htul) | 0 | **CATCH holds no frames, not even the reported T08 Oct 1 exposures** |
| A11_nov | Nov 22–23 | 0 | ATLAS in CATCH ends 2026-11-11, and nothing fell inside Nov 2–11 |

## Method and validation

`scripts/measure_atlas.py` (works for any catch-atlas run):

1. Mid-exposure time from the ATLAS blade-shutter stamps,
   ((DFM0+DFM1)/2 + (DFM2+DFM3)/2)/2. On reported frames it agrees with ATLAS's own times to
   0.02–0.10 s.
2. Plate: the header TPV WCS, corrected by a local affine fit to Gaia DR3 stars (proper motion
   applied to the epoch). Accepted frames use 20′ cutouts (60–560 stars, star rms 0.13–0.3″). The
   header WCS alone is within 0.13″ (median) of Gaia.
3. Detection: a matched filter whose kernel is the predicted trail (length and PA from the
   ephemeris). The first version used `sep` point-source detection and missed most 17.5–18 mag
   trails.
4. Measurement: a trailed-Gaussian fit, with every Gaia star in the box fitted simultaneously,
   their fluxes bounded by Gaia G and the frame zero point. Candidates are chosen with free trail
   length and PA (to reject point sources); the final position comes from a refit with length and
   PA fixed at the prediction.
5. `scripts/tracklets.py`: an observation is accepted only as part of a site-night tracklet whose
   offset from the prediction is constant or drifts linearly (≥ 3 frames, or 2 frames under
   stricter tests), with consistent magnitudes.

Validation on the 17 CE6 exposures ATLAS itself reported (A11yM8N, A11yMQx, A11Ei9q, A11FfIf):

- 16 of 17 were recovered.
- Against the fo orbit fitted to all stations, the clean frames scatter **1.05″ rms for ours
  against 1.13″ for ATLAS's own positions** (`scripts/vs_fit.py`). The scatter is dominated by the
  along-trail direction at S/N 7–12.
- On Chandrayaan-3's A11BINK (W68), the agreement with ATLAS is 0.26″ rms.
- Magnitudes (header MAGZPT, o or c band) agree with ATLAS's to 0.23 mag rms (worst case 0.55 mag, n = 14).

## Reproduce

```bash
zsh catch/run_all.sh  > catch/run_all.log     # pass 1 searches (serial; CATCH politeness)
for r in A2_jan A3_feb A4_mar A6_apr A7_may A8_jul A9_aug; do
  python scripts/measure_atlas.py catch/$r --out meas --label $r; done
python scripts/tracklets.py meas/A*_cands.csv --out meas --label CE6_atlas_v2
python scripts/refetch_wide.py meas/CE6_atlas_v2_tracklets.csv --runs catch --out meas/wide
for r in A3_feb A4_mar A8_jul A9_aug; do
  python scripts/measure_atlas.py meas/wide/$r --out meas/wide_out --label $r; done
python scripts/tracklets.py meas/wide_out/A*_cands.csv --out meas --label CE6_atlas_final
zsh catch/run_pass2.sh > catch/run_pass2.log  # pass 2 from the extended Feb / Mar fits
python scripts/fofit.py obs/apparition_3.txt meas/new_feb.obs --out orbits/2026-01-30_to_02-06/variants/p408_srp --srp
# best Feb / Mar orbits (all planets, SRP):
python ~/.claude/skills/bill-gray/fo_clean.py run --out orbits/2026-01-30_to_02-06/best --cfg orbits/_fo_cfg --set PERTURBERS=7fe -- obs/feb_ext.txt -c CE6 -h 3 -g 17
python ~/.claude/skills/bill-gray/fo_clean.py run --out orbits/2026-02-26_to_03-06/best --cfg orbits/_fo_cfg --set PERTURBERS=7fe -- obs/mar_ext.txt -c CE6 -h 3 -g 17
```

(`python` = `~/.venvs/astro313/bin/python`.) `obs/apparition_N.txt` come from
`catch.py neocpsat "Chang'e 6" --gap 4`. Apparitions 4 and 5 (Feb 27 – Mar 1 and the Mar 5 P13
point) are merged in `obs/app4_feb27_mar05.txt`. Gaia comes from the ESA Gaia TAP (CDS VizieR was
unreachable on 2026-11-24), cached in `~/.cache/catch-atlas/gaia_dr3/`.

## Housekeeping (2026-11-25)

To save space, two kinds of file were deleted. All other files are kept: the cutouts of every
detection and reported frame, the measurements, the stamps, and the fo elements and covariance.

- `catch/*/fit/fo_ephem/` and `alt_eph.txt` (228 MB): fo's raw ephemeris output. Nothing reads
  them after the search, and the parsed `catch/*/ephem/*.csv` are kept.
- 56 cutouts for frames with σ > 5′ and no detection (334 MB). Their `matches.json` entries
  remain, and `catch.py cutouts catch/<run>` re-downloads them from SBN. Until then those frames
  show as missing images in the galleries.

## November 2026 orbit: NEOCP + P13 refit (2026-11-25)

The aim is a precise orbit for the Nov 22–25 window, as the starting point of the orbit-evolution
study. Data: the 29 NEOCP obs of A11KcOp (Nov 22.375–23.135, 10 sites) and the 22
**P13 (Baihuashan) obs** in `obs/CE6-P13.txt` (ADES PSV, Nov 23.435–25.547; 375 s stacked
CMOS frames, Gaia DR3; one outlier of the 23 received was removed, see Weighting). Together they give a 3.17-day arc, against 18 h before.

**Adopted orbit** (`orbits/2026-11-22_to_11-25/best`, find_orb 1de55cc, `PERTURBERS=7fe`, gravity only), copied to
`orbits/2026-11-22_to_11-25/CE6_elements_epoch2026-11-24.0TT.txt`. The state vector and 6×6 covariance are in
`orbits/2026-11-22_to_11-25/CE6_state_epoch2026-11-24.0TT.json`.

| epoch 2026 Nov 24.0 TT | value | 1σ |
|---|---|---|
| a | 444,040 km | 69 km |
| e | 0.16133 | 0.00010 |
| i | 62.4590° | 0.00004° |
| Ω | 284.1548° | 0.0001° |
| ω | 91.389° | 0.013° |
| M | 17.354° | 0.013° |
| q / Q | 372,403 / 515,676 km | 13 / 125 km |
| P (osculating) | 34.082 d | 0.008 d |
| perigee | 2026 Nov 22.357 TT | 0.0009 d |
| fit | 51 of 51 obs, 0.43″ rms | |

Geocentric J2000/ICRF state (km, km/s): `112759.525 196058.029 301605.539 −0.436945 0.942833
−0.370324`. 1σ: r 3.9 / 7.0 / 10.5 km, v 1.7 / 3.8 / 1.6 cm/s. These are osculating geocentric
elements in a strongly lunar-perturbed orbit: a reads 435k km on Nov 18 and Dec 1. Compare
windows by state, or at matching lunar geometry, not by elements.

### Weighting

- **P13.** The ADES rmsRA/rmsDec (0.10–0.50″) are centroid-only. The P13 obs actually scatter
  0.30″ per coordinate (χ/coord 1.7), so `orbits/2026-11-22_to_11-25/obs/obs_p13_w.psv` uses σ = √(rms² + rmsFit²), which
  gives χ ≈ 1.
  - It also sets `rmsTime` 0.3 s. P13's along-track scatter (0.27″) is smaller than its
    cross-track scatter (0.36″) at a rate of 0.48″/s, so its timing is good.
  - These sigmas go only into the derived `orbits/2026-11-22_to_11-25/obs/obs_p13_w.psv`.
- **NEOCP.** fo defaults: 0.5″ and a 1 s time sigma. The along-track offsets per site are real
  timing errors: R63 −2.6 s, R81 −1.4 s, 734 +1.4 s, B37 +1.5 s.
- fo's over-observing reweight (`FILTERING` 1 d / 5) gives P13 weights of 0.48–0.59 and NEOCP
  weights of 0.75–0.91. This keeps the 22 single-site P13 obs from dominating.
- **Outlier, removed 2026-11-25:** P13 2026-11-23T16:20:32.58 (RA 53.49841, Dec 56.18112,
  rmsRA 0.14″) was off by (−2.5″, −2.0″) and fo rejected it in every variant. Its neighbours fit at
  0.1–0.3″, so a blend is likely. It was deleted from `obs/CE6-P13.txt` (23 → 22 rows). The fit
  did not change, since the obs already carried zero weight.

### Checks

| test | result |
|---|---|
| NEOCP-only vs P13-only (independent halves, Nov 24.0) | plane agrees to 0.0006°; a 444,659 ± 316 vs 443,764 ± 128 km, e 0.1622 vs 0.1610 (2.5σ). No residual trend, so no maneuver is detectable inside Nov 22–25 |
| blind: NEOCP-only orbit → P13 | off by 3″ (Nov 23), 13″ (Nov 24), 22″ (Nov 25). The new data fix the along-track motion |
| fo state propagated in HPOP (de440s, 8a84594) vs fo ephemeris | 37 m over ±2 d (the Venus tide that HPOP omits); 0.002″ geocentric, ≤ 0.04″ at P13 |
| HPOP 6-parameter refit, same obs, fo-style weights (`scripts/nov_hpop.py`) | 0.10 km from fo's state (0.01σ). Without the over-observing reweight it lands 8.6 km away (1.2σ) |
| SRP (`-g 17`) | AMR 0.011 ± 0.026 m²/kg: not determinable on 3 d, so gravity only. At AMR 0.018, SRP moves the track < 1 km inside the arc, 25 km / 12″ by Dec 1 and 290 km / 130″ by Dec 15 |

The formal covariance is conservative under fo's weights (χ²/dof 0.42), but the two halves
disagree at 2.5σ. For a conservative clone cloud, multiply the covariance by about 4 (σ × 2).

### fo perturbers: use `PERTURBERS=7fe` for CE6

With the default `PERTURBERS=0`, fo picks **0x408 (Sun/Earth/Moon)** for this object, as on
Bill Gray's pseudo-MPECs. fo integrates heliocentrically and takes the Earth from DE440, so the
Earth feels Venus, Jupiter and the other planets while the object does not. That leaves a
spurious geocentric acceleration of **1.4 × 10⁻¹⁰ km/s²**, 25° from anti-Sun, which points back
to Venus (near inferior conjunction in Oct–Nov 2026).

- Against HPOP and an independent point-mass integrator, the effect is 2.2 km at ±2 d, growing
  quadratically. That is hundreds of km over a month. With 7fe, fo agrees with both to ≤ 40 m.
- On the Nov fit, the effect is small: a moves 25 km (0.4σ). **It does bias earlier SRP fits:**
  - Jan 30 – Feb 6: AMR 0.057 ± 0.006 → **0.018 ± 0.006** m²/kg with 7fe.
  - Feb 26 – Mar 6: AMR 0.25 → 0.15 ± 0.05.
  - See `orbits/2026-01-30_to_02-06/best` and `orbits/2026-02-26_to_03-06/best` (7fe), against
    `variants/p408_srp_fo_clean` (0x408). The AMR = 0.057 in the neocpsat catalog note is therefore mostly this
    artefact.

### Lunar passes and how far the orbit holds

From 1000 clones of the formal covariance, propagated in HPOP with gravity only and **no
maneuvers** (`scripts/nov_clones.py` → `orbits/2026-11-22_to_11-25/checks/clones_summary.json`):

| lunar pass (UTC) | distance (2.5–97.5 %) |
|---|---|
| 2026-11-12 22:43 (backward) | 37.25k km (37.06–37.43k) |
| **2026-11-26 07:28** (18 h after the last P13 obs) | **33.53k km (33.49–33.56k)** |
| 2026-12-09 16:28 | 37.8k km (37.6–38.0k) |
| 2026-12-23 ~08 | 31.7k km (30.5–40.0k); the cloud blows up after this |

Post-flyby predictions:

| date | a (km) | e | i | P (d) | geocentric position | sky spread 50 / 84 / 97.5 % |
|---|---|---|---|---|---|---|
| Dec 1.0 | 435,416 ± 67 | 0.1443 | 61.354° | 33.09 ± 0.01 | 8.09h −31.0° | 42″ / 91″ / 144″ |
| Dec 15 | 430,900 ± 2,200 | 0.119 | 60.12° | 32.6 ± 0.25 | — | 4′ / 8′ / 13′ |
| Dec 30 | — | — | — | — | — | 5–15° |

Backward, on Nov 18 (after the Nov 12 pass) the spread is 12–39″; on Nov 8 (before it) it is
3–9′. So this orbit is the Nov 12 → Nov 26 inter-flyby arc. Follow-up from Nov 27 to early
December would pin down the post-flyby orbit and show whether CE6 manoeuvred at the pass.

### Ephemeris from the adopted orbit (HPOP)

The Nov 24.0 TT osculating elements can be adopted and propagated with HPOP:
`hpop.from_keplerian(a, e, i, Ω, ω, M)` → `hpop.propagate(state, 2461368.5, scale="tt", ...)`, with
gravity only (Earth + Moon + Sun, de440s). `scripts/nov_ephem.py` does this.

- **Elements → state.** The full-precision elements (`orbits/2026-11-22_to_11-25/best/elements.json`, or the state in
  `orbits/2026-11-22_to_11-25/CE6_state_epoch2026-11-24.0TT.json`) reproduce fo's state to 0.1 m. The values *as printed* in
  `elements.txt` / the pseudo-MPEC (angles to 10⁻⁵°) are 104 m off, and by Dec 31 that has grown
  to 600 km. Use full precision.
- **Model (HPOP vs fo 7fe, same orbit, geocentric):**
  - ≤ 0.75 km / 0.23″ from Nov 13 to Dec 9.
  - 5 km / 2″ on Dec 15.
  - 14 km / 7.5″ on Dec 23.
  - 107 km / 45″ on Dec 31.
  
  This is always far below the orbit uncertainty.
- **What limits the ephemeris is the orbit uncertainty.** Sky spread at P13, 95 %, from 300
  clones; ×1 = formal covariance, ×4 = conservative (σ × 2, covering the 2.5σ NEOCP/P13 tension):

| date (12h UTC) | Nov 26 | Nov 27 | Nov 28 | Nov 30 | Dec 1 | Dec 5 | Dec 9 | Dec 12 | Dec 15 | Dec 17 | Dec 19 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 95 %, ×1 | 5″ | 12″ | 31″ | 1.7′ | 2.5′ | 6′ | 8′ | 5′ | 15′ | 39′ | 80′ |
| 95 %, ×4 | 10″ | 25″ | 61″ | 3.4′ | 5′ | 12′ | 16′ | 9′ | 28′ | 1.3° | 2.7° |

- **SRP** (AMR 0.018, not fitted) adds 12″ by Dec 1, 17″ by Dec 9 and 130″ by Dec 15, within
  the spread above. **Maneuvers are not modelled**, and CE6 has manoeuvred before.

So the HPOP ephemeris holds to arcseconds through Nov 27, to under about 1′ to Nov 28, and to a
few arcminutes up to mid-December, which is fine for wide-field recovery. It runs to degrees after
the Dec 23 lunar pass.

`orbits/2026-11-22_to_11-25/ephem_P13_2026-11-25_12-20.csv` is hourly for P13, Nov 25 12h – Dec 20, with 68 / 95 %
uncertainty columns at ×4. Use `--obs <code>` for other sites. P13 has dark-sky windows above
15° through Nov 30 and again from Dec 12. CE6 is at Dec −37° to −61° from Dec 1 to Dec 8, so
Dec 1–11 needs southern sites.

### neocpsat catalog (deployed 2026-11-25)

- **New tracklet.** The 22 P13 obs are tracklet `CE6P13N`, in `~/ciscluar/neocpsat/data/CE6P13N.txt`
  (80-col, with a `COM Sigmas` line per obs holding the weights above).
- **Batch page.** `Chang'e 6_combined_2026_11_22` now has `PERTURBERS=7fe` and
  `fo_args: ["-tE2461368.5"]`. The `fo_args` key is new in `tracklet.py`. The page reproduces this
  orbit to 0.01σ (a 444,039 km, 51/51, 0.43″).
- **Catalog rows.** A11KcOp and CE6P13N read `i =62, Ω = 284, P = 34.1 day`, and their note
  carries the new e, q and Q and the Nov 26 lunar pass.
- **Deploy.** Published to exoplanet5.github.io/artsatsneocp in commit a629f81.

### Reproduce

```bash
python scripts/novfit.py       # fo fits → best/, variants/*, obs/*, checks/fit_variants.json, CE6_elements_epoch…txt
python scripts/nov_hpop.py     # HPOP check + refit + lunar passes → checks/hpop_check.json, CE6_state_epoch…json
python scripts/nov_clones.py   # 1000 clones → checks/clones_summary.json   (--scale 4 for the conservative cloud)
python scripts/nov_ephem.py check                     # elements → state, HPOP vs fo to Dec 31 → checks/ephem_check.json
python scripts/nov_ephem.py ephem --obs P13 --start 2026-11-25T12:00 --end 2026-12-20 --step 1h --cov-scale 4 -o orbits/2026-11-22_to_11-25/ephem_P13_2026-11-25_12-20.csv
```

Paths are relative to `orbits/2026-11-22_to_11-25/` unless shown in full (`scripts/nov_paths.py`). fo runs go through
`~/.claude/skills/bill-gray/fo_clean.py` with the private config in `orbits/_fo_cfg`, so
`~/.find_orb` is never written. Variants in `checks/fit_variants.json`:

| variant | what changes |
|---|---|
| `neocp`, `p13` | one half of the data only |
| `all` | P13 sigmas as given |
| `all_w1s` | P13 time sigma 1 s |
| `all_w` | adopted, in `best/` |
| `all_w_srp` | AMR free |
| `all_w_p408` | fo default perturbers |

## Orbit visual plots (2026-11-26)

Six figures in `plots/`, in the style of `~/ciscluar/Change3/plots` (same palette, fonts and
export size; the style functions are imported from `Change3/src/common.py`).

**Which trajectory they show.** The yearly figures (`01`, `02`, `03`, `06`) and the video are drawn
from `plots/data/year_traj_dv0.1.npz`, the solution with burns of at least 0.1 m/s ("Burn history
with a minimum burn size" below). The November figures (`04`, `05`) show the Nov 22–25 fit alone.

**Corrected on 2026-11-26:** the first rendering of `02` and `05` drew the Moon, its Hill sphere and
L1 / L2 at their barycentric x (0.988, 0.837, 1.156), while the track is geocentric (Moon at x = 1).
They are now at 1.000, 0.849 and 1.168, 4,700 km further from the Earth. `Change3/src/plot_history.py`
has the same offset and was not changed.

| figure | shows |
|---|---|
| `01_year_eci.png` | 2025 Dec 29 → 2026 Dec 1, geocentric J2000 equatorial, X–Y and X–Z, colour = date |
| `02_year_rotating.png` | the same year in the Earth–Moon rotating frame, three views (y–z, x–z, x–y) |
| `03_year_monthly_figure8.png` | the rotating y–z view month by month, Jan → Nov |
| `04_nov_eci.png` | November (Nov 1 → Dec 1) in ECI, X–Y and X–Z, with the Moon coloured by the same dates |
| `05_nov_rotating.png` | November in the rotating frame, three views: the figure-8 |
| `06_year_timeline.png` | distances, rotating y and z, i and Ω against date, with the observing windows and the burn history |

Rotating frame: x from the Earth to the Moon, z along the Moon's orbit normal, lengths in units of
the instantaneous Earth–Moon distance (as in Change3). The rotating figures have a third view, y–z,
because that is the one where the figure-8 shows; x–y and x–z alone give a circle and an arc.

### The orbit in the rotating frame

- **A figure-8 seen along the Earth–Moon line**, with its crossing point on the far side of the
  Moon. Extent over the year: z ±0.82, y ±0.28, x 0.54–1.09 Earth–Moon distances; Earth distance
  353–443k km. One figure-8 takes two lunar passes, about 27 d, so the orbiter keeps step with the
  Moon. The 33–36 d osculating geocentric period in the tables above never completes, because a
  lunar pass resets it every two weeks.
- **25 lunar passes from Jan 8 to Nov 26**, 12.3–14.3 d apart (mean 13.41 d), all 33.1–37.3k km from
  the Moon on its far side, between the Moon and L2 (L2 is 64.5k km out). They are at 35–36k km
  until May; from June they alternate between about 34k and 37k km.
- **Each pass is close to the Earth–Moon line.** In the November fit the orbiter is 0.009° (Nov 12
  22:33 UTC) and 0.032° (Nov 26 07:22 UTC) from the Moon's centre as seen from the geocentre, against
  a lunar radius of 0.25–0.28°: it goes behind the disc. The Nov 12 value is back-propagated and the
  Nov 26 one is 18 h after the last observation.
- **The pass times follow the Moon.** The Moon crosses the orbiter's orbit plane twice a month, and
  every pass of a fitted orbit inside the observed span falls within about 4 h of such a crossing
  (plane interpolated between the windows). `vis_build.py` uses this to predict the pass times inside the gaps.
- **In ECI** the same year is a fan of ellipses: i falls from 84° to 62° and Ω from 354° to 284°.
  To the Moon's orbit plane the inclination stays at 55–57° all year (away from the passes).

### First solution (removed 2026-11-26)

The first connected trajectory (`scripts/vis_build.py`) held the four multi-day window fits fixed
and minimised Σ|Δv|² at 52 candidate times. It needed 52 impulses, mostly 0.02–0.2 m/s, 9 m/s in
total. That cost spreads a correction over every node instead of concentrating it in a few
burns, and fixing the window states forces extra corrections at their ends. The 0.1 m/s solution
below replaces it: 20 burns, 4.65 m/s, within 44 km of it in the median. Its figures
(`*_minnorm.png`) and data were deleted. `vis_build.py` is kept only as the cold start of
`dv_solve.py --cold`, and now writes `plots/data/init_*`.

### Burn history with a minimum burn size (current solution)

`scripts/dv_solve.py` fits one trajectory to all the 2026 astrometry with as few burns as
possible, each at least `--dv-min` (0.1 m/s adopted).

- **Nothing is pinned.** Unknowns are the state at the start of each of 53 segments (the node
  layout of `vis_build.py`) and one SRP area/mass for the year. The data are all 190 positions
  that find_orb used in the nine window and tracklet fits (its inclusion flags; its sigmas with a
  0.3″ floor plus a timing term of 1 s, 0.3 s for P13).
- **Burn candidates** are the 52 nodes. Each is off (velocity continuous), free, or held at
  ≥ dv-min. The search starts with all nodes free and an L1 cost on |Δv|, then takes the smallest
  burn below dv-min and switches it off. If the total cost rises by less than 12 it stays off;
  otherwise the data need a correction there and the burn is held at ≥ dv-min.
- Force model: Earth, Moon and Sun point masses (de440s) and SRP, HPOP 8a84594. The fitted
  AMR is 0.014 m²/kg (prior 0.018 ± 0.03).

Result for dv-min = 0.1 m/s (`plots/data/year_summary_dv0.1.json`, `06_year_timeline.png`):

- **20 burns, 0.10–0.58 m/s, 4.65 m/s in total**, χ² 279.5 for 380 residuals. Position continuity at
  the nodes is 0.09 km and the velocity step at switched-off nodes at most 0.08 mm/s.
- All 25 lunar passes stay 33.1–37.3k km behind the Moon.
- O−C rms per window: Dec 29 – Jan 6 0.29″ (33 obs), Jan 30 – Feb 6 0.62″ (26), Feb 26 – Mar 6
  0.47″ (42), Apr 23 0.34″ (8), May 0.20″ (8), Jul 1.14″ (10), Aug 0.42″ (8), Oct 1 0.46″ (4),
  Nov 22 – 25 0.43″ (51).

| burn (UTC) | Δv m/s | along | cross | normal | z | Moon distance |
|---|---|---|---|---|---|---|
| Jan 18 11:28 | 0.35 | +0.12 | −0.10 | +0.32 | −0.67 | 305k km |
| Jan 26 12:49 | 0.23 | +0.04 | −0.06 | +0.22 | +0.65 | 275k |
| Jan 30 10:57 | 0.15 | −0.00 | +0.15 | +0.03 | +0.76 | 320k |
| Feb 6 12:16 | 0.10 (held) | −0.08 | +0.04 | +0.03 | −0.39 | 181k |
| Feb 26 07:44 | 0.10 (held) | +0.01 | −0.09 | +0.03 | +0.77 | 326k |
| Mar 6 11:15 | 0.58 | +0.03 | −0.52 | −0.26 | −0.55 | 252k |
| Mar 21 05:08 | 0.14 | +0.12 | +0.00 | +0.07 | +0.66 | 278k |
| Apr 22 00:03 | 0.24 | −0.20 | −0.04 | −0.14 | +0.65 | 271k |
| Apr 24 04:56 | 0.47 | −0.06 | −0.22 | −0.41 | +0.30 | 132k |
| Apr 30 01:02 | 0.22 | −0.00 | +0.21 | +0.05 | −0.67 | 302k |
| May 13 19:00 | 0.17 | −0.06 | −0.01 | −0.16 | +0.62 | 263k |
| Jun 22 11:53 | 0.14 | +0.06 | +0.05 | +0.12 | −0.70 | 311k |
| Jul 11 11:07 | 0.12 | −0.03 | −0.01 | +0.12 | +0.69 | 286k |
| Jul 19 11:32 | 0.36 | −0.23 | +0.09 | +0.26 | −0.71 | 316k |
| Jul 25 00:03 | 0.17 | +0.05 | +0.05 | −0.15 | −0.63 | 294k |
| Aug 15 04:50 | 0.31 | +0.21 | +0.03 | −0.23 | −0.69 | 300k |
| Aug 28 14:03 | 0.16 | +0.08 | +0.00 | +0.14 | +0.59 | 264k |
| Oct 7 11:24 | 0.12 | +0.11 | +0.01 | −0.05 | −0.64 | 277k |
| Oct 12 22:15 | 0.27 | +0.18 | −0.03 | +0.21 | −0.65 | 292k |
| Nov 22 09:00 | 0.25 | −0.10 | −0.11 | −0.20 | +0.70 | 297k |

Components are in the geocentric inertial frame: along the velocity, across it in the orbit plane,
and along the orbit normal. z is the rotating-frame height at the burn (Earth–Moon distances).

How the result depends on the threshold:

| minimum burn | burns | Σ\|Δv\| | χ² (380 residuals) | note |
|---|---|---|---|---|
| none (L1 cost only) | 25 above 0.02 m/s | 4.66 m/s | 272.3 | sizes 0.07–0.57 m/s |
| **0.1 m/s** | **20** | **4.65 m/s** | **279.5** | adopted; Feb 6 and Feb 26 held at 0.10 |
| 1 m/s | 12, 8 of them held | ≥ 15 m/s | ≈ 1,395 | stopped unfinished after 70 min; `plots/data/dv_solve_dv1_partial.log` |

- **A 1 m/s minimum does not fit.** The data want corrections of about 0.1 m/s in February and
  March. Holding the Feb 26 and Feb 6 burns at 1 m/s raised χ² from 272 to 1,376 by itself
  (Feb window 2.1″, Mar window 1.6″). Deleting every burn below 1 m/s is worse still: 3 burns,
  one of 179 m/s, χ² 4 × 10⁵.
- **The Feb 6 and Feb 26 burns are small but required**: switching them off costs Δχ² 173 and 65.
  Feb 6 12:16 is the last observation of that window, which is also where the W68 non-detections of
  Feb 8–11 point.
- **Caveats.** Burn times are restricted to the 52 nodes (30 % and 70 % of each pass-to-pass
  interval and the ends of the multi-day windows), so a date in the table means "near here", to
  within a few days. With 20 burns of three components against 190 positions the solution is
  still a reconstruction: it shows what the astrometry requires at least, not what was flown.
  The July window is still the worst fitted (1.14″).
- **The windows link with small burns.** The "≥ 30 m/s between Jul 6 and Jul 15" of
  `CHANGE6_HISTORY.md` is the cheapest *single* impulse between the July and August arcs. Three
  small burns around the Jul 15 pass, Jul 11 0.12, Jul 19 0.36 and Jul 25 0.17 m/s, fit both
  arcs: August at 0.42″, July at 1.14″. The history now carries this correction.
- **Short-arc fitted states must not be held fixed.** In the first solution, holding the May
  state cost 290 m/s, because a 9–32 h arc does not fix the velocity well enough to carry a state
  through a lunar pass. Their astrometry is used instead.
- **Feb 8–11:** the trajectory passes 9–12″ from the Jan 30 – Feb 6 prediction, well inside the
  ±170″ searched in the W68 frames, so it does not explain those non-detections.
- **Why 20 burns.** The windows are 0.2–0.6″ astrometry, and every lunar pass amplifies a
  small velocity error, so the data ask for a correction every few weeks. Part of these
  corrections is probably not propulsion: an SRP error of the size of the fitted term
  (AMR 0.014 m²/kg) is about 0.08 m/s per two weeks. Only burns below 0.1 m/s were tested for
  removal, so a few of the 0.1–0.2 m/s burns may not be needed either.
- **Two trajectories in November.** The yearly figures use this solution and the November
  figures use the Nov fit alone, propagated with no burns. They differ by 2,900 km on Nov 1,
  290 km on Nov 10 and 80 km on Nov 18, which does not show at the scale of the plots.

### Video

`plots/CE6_figure8_2026.mp4` (79 s, 1920×1080, 30 fps; `scripts/vis_video.py`) follows the
current solution from 2025 Dec 29 to 2026 Dec 1 in the Earth–Moon rotating frame, at about 4 h of
orbit time per frame.

- **Camera:** oblique view → along the Earth–Moon line from behind the Moon (the figure-8) → side
  view → from above the lunar orbit plane → close-up of the Sep 7 lunar pass from the Earth side
  in slow motion (7× slower) → back to the figure-8 with the whole year lit.
- **Sunlight:** Earth and Moon are textured spheres lit from the Sun's true direction (DE440s), so
  the lunar phase and the Earth's terminator are those of the date; yellow arrows point to the Sun.
- **Burns:** an orange diamond and a label appear on the track at each of the 20 burns, and the
  timeline at the bottom fills in with observing windows, lunar passes and the running Δv total.
- **Simplifications:** the Moon keeps its mean near side to the Earth (no librations). The Earth
  turns at its true rate, and its texture is averaged over the rotation during each frame.
  Earth and Moon are drawn at true size only in the close-up; in wide views they have a minimum
  size of 26 and 14 pixels. The stars are a random field fixed in inertial space, there to show
  the frame turning.

### Reproduce

```bash
python scripts/dv_solve.py      # burns >= 0.1 m/s -> plots/data/year_traj_dv0.1.npz (about 18 min, 8 processes)
python scripts/vis_plots.py     # all six figures (04 and 05 need only the Nov fit)
python scripts/vis_video.py     # plots/CE6_figure8_2026.mp4 (about 2 min, 8 processes; needs ffmpeg)
python scripts/dv_solve.py --dv-min 0.5              # another threshold -> ..._dv0.5...; plot it with --tag _dv0.5
```

`dv_solve.py` starts from its saved solution `year_traj_dv0.1.npz`, with every node freed again
(`--dry-run` checks the start: χ² 279.5, 4.65 m/s). From nothing, run `scripts/vis_build.py`
(about 6 min, writes `plots/data/init_*`) and then `dv_solve.py --cold`. The cold path was last
run before the 2026-11-26 file rename.

`plots/data/year_traj_dv0.1.npz` holds the hourly trajectory (JD TT, geocentric ICRF state, Moon
state, rotating-frame position) with a `kind` flag per sample: 0 inside a multi-day observed arc,
1 between, 3 prediction after the last observation. It also holds the solver state: node times,
node states, active burns, Δv and AMR. `year_summary_dv0.1.json` lists every burn, every lunar
pass and the solver history. `dv_solve_dv1_partial.log` is the stopped 1 m/s run.

## Orbit dynamics: an L2 vertical Lyapunov orbit (2026-11-26)

Full write-up with the literature: `reports/CE6 L2 vertical Lyapunov dynamics.md`. The numbers
below are this project's own computations (`research_notes/.../numerical_dynamics_this_project.md`
has all of them with caveats).

**Identification.** The CR3BP Earth–Moon L2 vertical Lyapunov member with CE6's period (26.82 d,
0.9816 sidereal months) reproduces the flown track with no other free parameter:

| quantity | CR3BP member | flown track |
|---|---|---|
| z amplitude (Earth–Moon distances) | ±0.808 | ±0.820 |
| y amplitude | ±0.257 | ±0.282 |
| behind the Moon at the plane crossing | 0.0934 (35,900 km) | 0.0920 ± 0.0017 |
| Jacobi constant | 2.076 | 2.063 ± 0.017 |
| inclination to the Moon's orbit plane | 55.2° | 55–57° |

**Stability.** Two unstable Floquet pairs: 451 and 18.9 per revolution in the CR3BP; 397–545 and
18.6–22.2 measured on the flown track in the ephemeris model. E-folding times 4.4 d and 9.1 d.
A 1 mm/s velocity error at an apex is 9.5 km after half a revolution and 131 km after one.
The family runs from L2 (period 15.3 d, e-folding 2.0 d) to a planar retrograde orbit round the
Earth (27.38 d, stable); the second pair is unstable between inclinations 14° and 174°.

**What the real Moon and Sun do.**
- The pass distance in km alternates (33.6–34.1k / 36.6–37.3k from June), but in units of the
  instantaneous Earth–Moon distance it is constant. The time between passes (12.3–14.3 d) is the
  time the Moon takes to advance 176.4°; that predicts every interval to 48 min rms. The orbit
  follows the Moon's true position on its ellipse.
- The Sun moves the Jacobi constant by ±0.025 with a 146-day period.
- The fall of the equatorial inclination (84° → 62°) is geometry, not a secular change. Against the
  Moon's orbit plane the inclination is 55.6° (54.6–56.5°) all year. A model with the node line on the
  Moon's direction at each crossing (DE440 Moon and orbit pole, 55.6°, crossing every 13.41 d) fits the
  2026 orbit pole to 0.65° rms. Forecast if the orbit is kept: i ≈ 41° in mid-2027, minimum ≈ 29°
  around 2027 Dec, back to only ≈ 79° in early 2030 (the Moon's tilt shrinks 28.3° → 23.5°).
  `scripts/evo_plots.py` → `plots/12_plane_precession.png`, `plots/data/evo.json`.
- Every pass is an occultation: 52–60 min behind the Moon from the geocentre, 34–41 min hidden from
  every point on Earth.

**Station-keeping.**
- A burn-free trajectory exists within 71 km (median; 270 km max) of the flown track for 322 d, so
  the 4.65 m/s pay for errors only, not for holding an unnatural orbit.
- With no further burns the orbit keeps its passes for a median of 34 d (3 passes).
- A linear Monte Carlo about the burn-free orbit gives 6.3 m/s per year in 27 burns of 0.23 m/s for a
  burn every 13.4 d with 1 km / 3 mm/s navigation; the reconstruction has 5.0 m/s per year in 20
  burns of mean 0.23 m/s. One burn per revolution does not hold the orbit.
- Uncontrolled fate over 4 years (400 clones of the Nov orbit): 35 % escape to solar orbit, 5.5 %
  re-enter at Earth, 1.3 % hit the Moon, 58 % still in Earth–Moon space.

**December 2025 insertion** (`scripts/dyn_insertion.py` → `plots/data/insertion.json`, figure `10`).
One trajectory fits all 75 positions of 2025 Nov 28 – 2026 Jan 6 at 0.43″ rms (each arc 0.40–0.47″)
and joins the 2026 reconstruction at its first node within 0.11 km and 0.5 mm/s:

| when (UTC) | event | Δv |
|---|---|---|
| Dec 4.0 ± 6 h | trajectory-correction burn (pre-flyby arc alone: 1.85″ ballistic → 0.43″, Δχ² 466) | 0.93 m/s (0.7–1.0 by epoch) |
| Dec 12 19:27 | **ballistic** lunar flyby, 3,178 km from the Moon's centre, 1,440 km altitude, 1.99 km/s | — |
| Dec 17 ~12:00 | burn, 396,000 km from Earth (the two sides meet within 56 km here; clones 5.2–5.4 m/s) | 5.32 m/s |
| Dec 19.5 – 26 | trim, epoch unresolved (χ² flat) | 0.13–0.34 m/s |

- The pre-flyby trajectory with the Dec 4 burn, carried through the flyby with no burn, fits the
  Dec 13–15 positions at 0.47″: the flyby was ballistic. The trackers' "~3,000 km at 19:15" agrees.
- The flyby alone did the plane change: 1.6–1.9° from the Moon's orbit plane before (29.6° to the
  equator), 55.8° on Dec 15 before any further burn (84.0° to the equator).
- The "mid-Dec 2025 reconfiguration" in the tables above was a lunar gravity assist plus ~6.4 m/s.
- Fitting notes: scipy's least_squares stalled on these burn fits (finite-difference steps below the
  integrator noise, or stuck at the starting burn); `fit()` is an explicit Levenberg–Marquardt with
  1 km / 1 mm/s differences. Two burns alone do not close (5.3″): the third, small one is needed.

| figure | shows |
|---|---|
| `07_vertical_family.png` | the L2 vertical family in the CR3BP, CE6's member, stability per revolution and per day |
| `08_ce6_vs_cr3bp.png` | flown track against the CR3BP member; pass distance, pass interval and Jacobi constant through 2026 |
| `09_instability_control.png` | growth factors on the flown track, divergence with no burns, simulated station-keeping cost, long-term fate |
| `10_insertion_flyby.png` | the 2025 insertion: approach, three burns, the flyby close-up, residuals, the inclination jump |
| `11_tracklets_geometry.png` | all 232 positions on the figure-8, on the sky, and by station and night |
| `12_plane_precession.png` | orbit pole precessing about the Moon's orbit pole; inclination to the Moon's plane and to the equator, forecast to 2030 |
| `13_pass_occultation.png` | sky tracks across the lunar disc at each pass; minutes hidden from the geocentre and from every station |

```bash
python scripts/dyn_cr3bp.py     # L2 vertical family and its stability -> plots/data/dyn_family.npz (35 s)
python scripts/dyn_ce6.py       # CE6 in the ephemeris model -> plots/data/dyn_ce6.npz, dyn_ce6.json (2 min, 8 processes)
python scripts/dyn_plots.py     # figures 07-09
python scripts/dyn_insertion.py # 2025 insertion fit -> plots/data/insertion.npz, insertion.json (about 5 min, 8 processes)
python scripts/evo_plots.py     # figures 10-13 -> plots/data/evo.json
python scripts/build_page.py    # bilingual page -> page/CE6_dynamics.html (template page/src/template.html)
```

**Bilingual page.** `page/CE6_dynamics.html` (one self-contained file, figures inlined as WebP; full PNGs
and the video are linked from `../plots/`) integrates the report, the research notes and figures 01, 03,
06–13, with an English / 中文 / both switch and an interactive 3D view of the family and the flown track.
`?lang=zh` or `?lang=both` in the URL selects the language.

`scripts/dyn_eph.py` is the point-mass ephemeris integrator with variational equations (Earth, Moon,
Sun from DE440s, SRP); it matches HPOP to 0.2 km over 8 d and adds the state-transition matrix,
which HPOP does not give. Caveats: the flown track is the reconstruction of `dv_solve.py`, so
everything inside the observing gaps inherits its preference for small burns; the station-keeping
simulation is linear with an assumed error budget.
