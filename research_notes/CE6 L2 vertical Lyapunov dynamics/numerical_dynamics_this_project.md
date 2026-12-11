# Numerical dynamics of the Chang'e 6 orbiter's 2026 orbit — results computed in this project (2026-11-26)

These are first-hand computations made in `/Users/mickey/ciscluar/change6`, not literature findings.
They carry the weight of "this work". Every number below can be reproduced with
`scripts/dyn_cr3bp.py`, `scripts/dyn_ce6.py`, `scripts/dyn_plots.py` (results in
`plots/data/dyn_family.npz`, `dyn_ce6.npz`, `dyn_ce6.json`; figures `plots/07_vertical_family.png`,
`plots/08_ce6_vs_cr3bp.png`, `plots/09_instability_control.png`).

Input: the connected 2026 trajectory of the orbiter (`plots/data/year_traj_dv0.1.npz`), which is one
trajectory fitted to all 190 optical positions of 2025 Dec 29 – 2026 Nov 25 with 20 reconstructed burns of
0.10–0.58 m/s (4.65 m/s in total, 5.0 m/s per year, on average one per 17 days). It is called "the flown
track" below. Caveat that applies to everything: the track is a reconstruction between nine observing
windows; inside the gaps (up to 9 weeks: 62 days from May 4 to Jul 5) it is constrained only by dynamics and by the requirement of as
few and as small burns as possible. The burns are "what the astrometry requires at least", not measured burns.

Models: (1) Earth–Moon circular restricted three-body problem (CR3BP), mass ratio 0.0121506, own
continuation code, cross-checked against the JPL Three-Body Periodic Orbits catalogue (same initial
conditions, periods and stability indices along the L2 "vertical" family). (2) Ephemeris model: Earth, Moon,
Sun point masses from DE440s plus cannonball solar radiation pressure (area/mass 0.0143 m²/kg), integrated
together with the state-transition matrix; it reproduces the project's HPOP propagator to 0.2 km over 8 days.

## 1. The orbit is the L2 vertical Lyapunov family member of period 26.82 d

- 25 passes behind the Moon were flown between 2026 Jan 8 and Nov 26; mean spacing 13.41 d, so the period is
  26.82 d = 0.9816 sidereal months (6.168 in CR3BP time units).
- The CR3BP L2 vertical Lyapunov member with exactly that period, against the flown track in the pulsating
  rotating frame (lengths in the instantaneous Earth–Moon distance):

| quantity | CR3BP member | flown track |
|---|---|---|
| out-of-plane amplitude (z) | ±0.808 (310,000 km at 384,400 km) | ±0.820 |
| y amplitude | ±0.257 | ±0.282 |
| nearest point to Earth (barycentric x at the apexes) | 0.549 | 0.530 |
| distance behind the Moon at the plane crossing | 0.0934 (35,900 km) | 0.0920 ± 0.0017 (33,100–37,300 km) |
| Jacobi constant | 2.076 | 2.063 ± 0.017 (2.031–2.095) |
| inclination to the Moon's orbit plane (geocentric, at apex) | 55.2° | 55.6° (54.6–56.5°), see section 8 |
| speed at the pass, relative to the rotating frame | 1.10 km/s | 1.00–1.13 km/s relative to the Moon |

- So the identification holds on all seven quantities of the table, with one free parameter (the period).
  Figure 08 overlays the two; they are indistinguishable at plot scale.
- Energy: Jacobi constant 2.06 is far below that of L4/L5 (2.988) and of L1/L2/L3 (3.188, 3.172, 3.012). The
  zero-velocity surfaces are fully open: nothing confines the spacecraft energetically; only the phasing does.
  It is an "L2 orbit" by family continuation, not by proximity: it spends its time 265,000–326,000 km from
  the Moon and touches the L2 region (35,000 km behind the Moon, L2 is 64,500 km behind) for a few hours
  every 13.4 d.
- Viewed from the Earth it is a near-circular (e ≈ 0.08–0.16), lunar-distance (353,000–443,000 km), 55–57°
  inclined geocentric orbit locked 1:1 to the Moon so that each node crossing happens just behind the Moon.

## 2. The whole L2 vertical family (CR3BP, this work; Figure 07)

The family is one-parameter. Using the geocentric inclination to the lunar orbit plane as the label:

| inclination | period (d) | Jacobi C | z amplitude (EM dist) | behind Moon at crossing (km) | stability index ν₁ | ν₂ | e-folding time, mode 1 (d) | mode 2 (d) |
|---|---|---|---|---|---|---|---|---|
| 0° (at L2) | 15.30 | 3.172 | 0 | 64,500 | 993 | 0.96 | 2.01 | — (stable pair) |
| 10° | 16.77 | 3.051 | 0.190 | 52,900 | 317 | 0.79 | 2.60 | — |
| 20° | 22.38 | 2.874 | 0.341 | 45,500 | 160 | 2.43 | 3.88 | 14.6 |
| 30° | 25.04 | 2.704 | 0.489 | 42,600 | 214 | 5.65 | 4.13 | 10.4 |
| 45° | 26.44 | 2.363 | 0.694 | 38,200 | 241 | 8.64 | 4.28 | 9.3 |
| **55.2° (CE6)** | **26.82** | **2.076** | **0.808** | **35,900** | **226** | **9.45** | **4.39** | **9.13** |
| 70° | 27.09 | 1.599 | 0.926 | 33,300 | 181 | 9.60 | 4.60 | 9.2 |
| 90° | 27.25 | 0.896 | 0.985 | 31,000 | 113 | 8.69 | 5.03 | 9.6 |
| 110° | 27.32 | 0.213 | 0.926 | 29,600 | 59 | 7.10 | 5.72 | 10.3 |
| 130° | 27.36 | −0.396 | 0.757 | 28,800 | 25 | 5.07 | 6.99 | 11.9 |
| 150° | 27.38 | −0.856 | 0.492 | 28,300 | 7.6 | 2.85 | 10.1 | 16.0 |
| 165° | 27.38 | −1.058 | 0.254 | 28,100 | 2.4 | 1.48 | 18.0 | 28.9 |
| 175° | 27.38 | −1.118 | 0.089 | 28,000 | 1.2 | 0.99 | 49.6 | — |
| 180° (end) | 27.38 | −1.127 | 0 | 28,000 | 1.000 | 0.915 | ∞ | — |

(ν = (λ + 1/λ)/2 for each reciprocal pair of Floquet multipliers; |ν| ≤ 1 is stable. e-folding time = period / ln λ.)

- The family starts at L2 with period 15.30 d and ends, at vz → 0, on a planar *retrograde* orbit round the
  Earth of radius ≈ 1.06 lunar distances and period 27.38 d (two laps in the rotating frame): the far end of
  the distant-retrograde-orbit family. Along it the "inclination" grows monotonically from 0° to 180°.
- The period rises quickly from 15.3 d and saturates just above the sidereal month: it passes 27.32 d (exact
  1:1 resonance with the Moon, orbit plane fixed in inertial space) at inclination 111°. CE6's member has a
  period 0.50 d shorter than the sidereal month, so its line of nodes regresses by 6.6° per revolution,
  0.246°/day in the Moon's plane, a full circuit in 4.0 years. (Observed regression of the equatorial node:
  0.19–0.26°/day.)
- Stability index of the first pair: 993 at L2, a local minimum of 152 at 17°, a local maximum of 242 at
  43° (period 26.34 d), then a monotonic fall to 1 at the retrograde end. CE6 (226) sits on the broad maximum.
- But the index is per revolution and the period nearly doubles along the family. Per unit time the
  instability *falls monotonically*: e-folding 2.0 d at L2, 4.4 d at CE6, 5.0 d at 90°, 10 d at 150°. CE6's
  orbit diverges about half as fast as a small L2 halo or Lissajous orbit, and about twice as fast as the
  9:2 NRHO (the station-keeping notes give ≈ 8.4 d for the NRHO from the same kind of calculation).
- A second pair of multipliers leaves the unit circle at inclination 14° (period 19.2 d, z amplitude 0.255 =
  98,000 km, C = 2.968) and stays unstable until 174°. From there on the orbits have **two** unstable
  directions and no centre directions at all (apart from the trivial pair). CE6's member: multipliers 451 and
  18.9 per revolution, e-folding times 4.39 d and 9.13 d. Halo, Lissajous and NRHO orbits flown so far have
  one unstable direction and a centre manifold (quasi-periodic neighbours); this orbit has neither a centre
  manifold nor nearby quasi-periodic tori in the CR3BP. Which family bifurcates at 14° was not determined
  here (see the theory notes).
- The retrograde end (inclination ≳ 165°) is nearly stable.

## 3. The real orbit keeps the CR3BP shape by following the Moon's ellipse (Figure 08)

- **Distance behind the Moon.** In km the pass distance alternates: about 35–36 thousand km until May, then
  ≈ 33.6–34.1 against ≈ 36.6–37.3 thousand km on alternate passes. Divided by the Earth–Moon distance at the
  same instant it is constant: 0.0920 ± 0.0017 over 25 passes (0.0907–0.0940 without the first pass of Jan 8,
  which is 0.0851 and belongs to the insertion phase). The alternation is the Moon's distance: from June the
  passes fall near lunar perigee (≈ 360–370 thousand km) and apogee (≈ 400–405 thousand km) in turn.
- **Time between passes.** It alternated 14.2–14.3 d / 12.3–12.7 d from January to July and converged to
  13.4 / 13.4 d by November. This is exactly the time the Moon takes to advance 176.4° in its orbit from the
  previous pass (176.4° is the mean advance; it is less than 180° because the period is shorter than the
  month). That one-number model predicts all 24 intervals to 0.033 d rms (48 minutes). Early in the year one
  half-revolution spanned lunar perigee (fast Moon, short interval) and the other apogee; by November the
  passes themselves sit at perigee and apogee, so the two halves are equal.
- Both facts say the same thing: the orbit is locked to the Moon's true position, not its mean motion, and
  it scales with the instantaneous Earth–Moon distance. It behaves as an orbit of the *elliptic* restricted
  problem in pulsating coordinates. The phase of the pattern drifts because the orbit period (26.82 d) differs
  from the anomalistic month (27.55 d): beat period ≈ 1,010 d.
- **The Sun.** The Jacobi constant of the flown track (computed in the pulsating frame) is not constant: it
  swings between 2.03–2.04 (late Feb, Jul–Aug) and 2.08–2.09 (early Jan, May, early Oct), amplitude ±0.025,
  period ≈ 146 d. The orbit's node line turns relative to the Sun once per 292 d (0.246°/d regression plus
  the Sun's 0.986°/d), and the solar tide is a quadrupole, hence half that. A swing of ±0.025 in C is
  equivalent to moving ±1–2° in inclination along the family: the Sun continuously pushes the spacecraft
  between neighbouring family members.
- **Every pass is an occultation.** At each of the 25 passes the orbiter went 0.002–0.094° from the centre of
  the lunar disc as seen from the geocentre (lunar radius 0.246–0.277°). It was behind the Moon for 52–60
  minutes as seen from the Earth's centre and hidden from *every* point on Earth for 33–42 minutes (`plots/data/evo.json`; an earlier pass gave 34–41). This is
  built into the family (the orbits cross the Earth–Moon line exactly), and it happens at the most dynamically
  sensitive point of the orbit.

## 4. Instability measured on the flown track in the ephemeris model (Figure 09, top)

- State-transition matrices were integrated along the flown track for one revolution from each of 23 apexes
  (the northern and southern extremes), then expressed in the pulsating rotating frame. Their two largest
  eigenvalues: 397–545 (median 473) and 18.6–22.2 (median 19.7), against 451 and 18.9 for the CR3BP member.
  The next pair is 1 within ±13 % (the neutral directions: phase along the orbit and displacement along the
  family). So the real orbit has the CR3BP's two unstable directions, with e-folding times 4.36 d and 8.99 d.
- Practical meaning: a velocity error of 1 mm/s at an apex becomes, in the worst direction, 9.5 km after half
  a revolution (the next apex) and 131 km after a full revolution. Growth factors of the leading mode: ×21 per
  13.4 d, ×451 per revolution, ×2 every 3.0 d.
- **Life without burns.** Ballistic runs started from the flown track at each apex keep making proper passes
  (behind the Moon at 0.05–0.14 Earth–Moon distances, on schedule) for a median of 34 d = 3 passes
  (range 19.5–61 d). From the best-determined state (the Nov 22–25 orbit, 300 clones of 2× its formal sigma):
  3 passes for the nominal orbit (29 d), 2–3 for the clones (5–95 %: 16–29 d).
- **Long-term fate without control** (400 clones of the Nov 2026 orbit, point-mass Earth/Moon/Sun + SRP, 4
  years): 35 % escape to heliocentric orbit (first after 136 d, median 2.2 yr), 5.5 % re-enter at Earth
  (first after 117 d), 1.3 % hit the Moon (first after 111 d), 58 % are still wandering in Earth–Moon space
  after 4 years. Chaotic regime: these are statistics, not predictions.

## 5. A natural (burn-free) orbit exists right next to the flown track

- Multiple shooting in the ephemeris model (97 nodes, 4 per half-revolution, 322 days) converged in three
  Newton steps to a trajectory with **no burns at all** (node mismatch < 0.1 m, < 0.5 µm/s) that stays within
  71 km (median), 149 km (90th percentile), 270 km (maximum) of the flown track from 2026 Jan 2 to Nov 20.
  It has the same period (26.82 d) and the same scaled pass distance (0.0920 ± 0.0017).
- So the deterministic perturbations — the Sun, the Moon's eccentricity, radiation pressure at the fitted
  area/mass — do not destroy the orbit: the CR3BP periodic orbit persists in the real system as a bounded,
  non-periodic natural orbit. In a perfectly known world the station-keeping cost would be essentially zero.
- The spacecraft is not on that natural orbit; it wanders ±70–270 km around it. Inside the three multi-day
  observing windows of the first quarter the natural orbit is 25–220 km (10–130 arcseconds seen from the
  Earth) from the flown track, against 0.3–0.6″ astrometry. (This natural orbit was chosen to be close to the
  flown track, not fitted to the astrometry; the fit that does use the astrometry needs the 20 burns.)
- Interpretation: all of the station-keeping Δv pays for *errors* — orbit-determination error, burn execution
  error, unmodelled forces — amplified ×21 per half revolution. None of it pays for holding an orbit that
  nature would not keep.
- Caveat: the reconstruction itself prefers small burns, so between observing windows it hugs the natural
  dynamics by construction. The 70–270 km figure is a property of the reconstruction, and a lower-bound-like
  indication of the real control tube, not a measurement of it.

## 6. Station-keeping simulation about that natural orbit (Figure 09, bottom left)

Linear Monte Carlo (400 trials, 0.88 yr) using the state-transition matrices of the natural orbit.
Controller: impulsive burn that minimises the predicted position deviation 1 and 1.5 revolutions ahead
(target-point style; for the 3.4 d cadence the next four quarter-revolution points). Errors: navigation
(position σr, velocity σv per axis at each burn), execution 1 % + 1 mm/s per axis, and an unmodelled
acceleration worth 7 mm/s per half revolution (about 10 % of the solar-radiation-pressure Δv, which is
≈ 74 mm/s per 13.4 d at the fitted area/mass).

| burn every | σr / σv = 0.1 km / 1 mm/s | 1 km / 3 mm/s | 3 km / 10 mm/s | 10 km / 30 mm/s | 30 km / 100 mm/s |
|---|---|---|---|---|---|
| 3.4 d (109 burns/yr) | 1.3 m/s/yr | 2.3 | 6.0 | 18.8 | 58.7 |
| 6.7 d (54 burns/yr) | 1.7 | 2.6 | 6.5 | 20.0 | 62.6 |
| 13.4 d (27 burns/yr) | 4.3 | **6.3** | 15.2 | 46.4 | 142 |
| 26.8 d (14 burns/yr) | fails | fails | fails | fails | fails |

- "Fails" = the deviation leaves the linear regime (> 20,000 km) in > 95 % of trials: one burn per revolution
  cannot hold this orbit at any realistic navigation accuracy. The 13.4 d cadence at 30 km / 100 mm/s keeps
  only 83 % of its trials.
- At a 13.4 d cadence with 1 km / 3 mm/s navigation the simulated cost is 6.3 m/s per year in 27 burns of
  0.23 m/s (median), with excursions of ≈ 400 km from the reference. The reconstruction of the real spacecraft
  gives 5.0 m/s per year in 20 burns (22 per year) of 0.10–0.58 m/s, mean 0.23 m/s, and 70–270 km excursions.
  So CE6's reconstructed burn history is what one expects from a spacecraft controlled about once per half
  revolution with velocity knowledge of a few mm/s at each burn. This is a consistency statement: the
  reconstruction cannot resolve the true burn times, and the simulation's error budget is assumed, not known.
- Cost is nearly proportional to navigation error once that error dominates, and the 13.4 d cadence costs
  2.3–2.5 times the 6.7 d cadence; going from 6.7 d to 3.4 d gains only ≈ 10 %.
- Where to burn at one burn per half revolution (1 km / 3 mm/s case): at the apex 6.3 m/s/yr; a quarter
  revolution before the pass 7.1; at the pass 4.5; a quarter revolution after the pass 4.4. The spread is only
  ±25 %: unlike an NRHO, this orbit has no strongly preferred or forbidden place to burn (the pass is 35,000 km
  from the Moon, not a low perilune), though the pass itself is behind the Moon and out of contact.
- A controller that targets too far ahead with too frequent burns is unstable in closed loop (spectral radius
  16 per revolution for burns every 3.4 d aimed 1–1.5 revolutions ahead): with two unstable modes, the choice
  of targets matters.

## 7. The December 2025 insertion, checked independently

**Superseded on 2026-11-27 by a fit to the astrometry** (`scripts/dyn_insertion.py`; the back-propagation
below is kept for the record). One trajectory fits all 75 positions of 2025 Nov 28 – 2026 Jan 6 at 0.43″ rms
(each arc 0.40–0.47″) and joins the 2026 reconstruction within 0.11 km / 0.5 mm/s, with three burns:
0.93 m/s on Dec 4.0 ± 6 h (pre-flyby arc alone: 1.85″ ballistic → 0.43″, Δχ² 466; 0.7–1.0 m/s by epoch),
5.32 m/s on Dec 17 near 12:00 UTC (396,000 km from Earth), and a 0.13–0.34 m/s trim between Dec 19.5 and 26.
The flyby is ballistic: the Dec 4 solution carried through it fits Dec 13–15 at 0.47″. Closest approach
2025 Dec 12 19:27 UTC, 3,178 km from the Moon's centre (1,440 km altitude), 1.99 km/s. The flyby alone took
the orbit from 1.6–1.9° to 55.8° against the Moon's orbit plane (29.6° → 84.0° to the equator) by Dec 15.
Total ≈ 6.4 m/s after the Nov 8 maneuver.

- Back-propagating the first node of the 2026 trajectory (2025 Dec 29) in the ephemeris model gives a pass
  43,500 km behind the Moon on 2025 Dec 27 03:56 UTC and a close lunar flyby on **2025 Dec 12 19:41 UTC**,
  nominally 1,300 km from the Moon's centre (below the surface: the back-propagation crosses one pass and any
  post-flyby clean-up burn, so the distance is not meaningful; 40 clones perturbed by 5 km / 2 cm/s give
  1,275–1,460 km). The date agrees with the flyby reported by trackers and listed in GCAT (2025 Dec 12 ~19:15
  UTC, ~3,000 km). So the change from the i ≈ 29°, 170,000 × 1.4 million km orbit of Nov–early Dec 2025 to the
  vertical orbit was done with a lunar gravity assist, as the missions/extended-mission notes report; earlier
  project notes that call it a "large reconfiguration burn" should be read in that light.
- The first pass after insertion (2026 Jan 8, 33,100 km = 0.0851 Earth–Moon distances) is the only one off the
  0.091–0.094 band, and the first loop of the figure-8 is visibly displaced in Figure 08: the orbit was still
  being trimmed in early January.

## 8. The orbit plane precesses about the Moon's orbit pole; the equatorial inclination trend is geometry

- Orbit normal of the flown track at the 25 apexes, measured against the mean lunar orbit pole of 2026 (which is
  28.10° from the Earth's pole): inclination 55.70° (54.47–56.71°), no trend; node regressing linearly at
  0.268°/day (circuit 3.67 yr). The CR3BP member alone gives 0.246°/day.
- Equatorial elements at the same apexes: i = 83.0° (Jan 2), 84.1° (Feb 24), 80.7° (Apr 19), 77.4° (Jun 12),
  74.3° (Aug 4), 67.5° (Sep 27), 62.4° (Nov 20); node 355° → 285°. A cone of half-angle 55.7° precessing at
  0.268°/day about the lunar pole reproduces this (61.9° predicted for Nov 20) with no other parameter.
- Corrected 2026-11-27: with the month-averaged lunar pole the inclination is 55.56° (54.56–56.53°). The
  forecast above assumed a fixed lunar pole, which is wrong over years: the Moon's tilt to the equator
  falls from 28.3° (2026) to 23.5° (2030). Model used instead (`scripts/evo_plots.py`): the node line is
  the Moon's direction at each crossing (DE440), 55.56° to the month-averaged lunar pole, crossings every
  13.41 d. It reproduces the reconstruction's pole at the apexes to 0.65° rms (1.0° max) over 2026.
- Forecast if the orbit is maintained: equatorial inclination ≈ 41° in mid-2027, minimum 28.9° around
  2027-12-26, back to 78.8° around 2030-01; cycle ≈ 3.9 yr (results in `plots/data/evo.json`).
- The "inclination decline" and "Kozai-like e–i exchange" in the project's history notes are therefore the
  projection of a steady precession, not a secular change of the orbit.

## 9. What these computations do not show

- No knowledge of the actual burns, the operators' reference orbit, their navigation accuracy or cadence.
- The force model has no lunar or terrestrial gravity harmonics (irrelevant at these distances) and a
  cannonball radiation-pressure model with one fitted area/mass for the year.
- The station-keeping simulation is linear and its error budget is assumed.
- The CR3BP family was followed only along its main branch; bifurcating families were not computed.

## 10. Summary statistics (added 2026-11-27, `scripts/stats_plots.py` → `plots/data/stats.json`, `plots/14_statistics.png`)

Taken from the saved results; nothing was re-integrated.

- Burns: 20 of 52 candidate joints; median 0.19 m/s, mean 0.23, quartiles 0.14–0.28; 6 at ≤ 0.15 m/s, 5 at ≥ 0.3 m/s;
  10 north and 10 south of the Moon's orbit plane, 18 of 20 more than half an Earth–Moon distance from it;
  median spacing 13.4 d (range 2.2–40 d), one per 16.8 d on average.
- Passes: intervals 12.33–14.32 d (sd 0.67 d); scaled distance 0.0923 ± 0.0010 without the first pass.
- Multipliers at 23 apexes: medians 473 and 19.7 are 5 % above the CR3BP values; scatter 7.1 % and 3.8 %.
- Survival with no burns, 25 apex starts: 2 passes (6), 3 (12), 4 (6), 5 (1); 300 November clones: 2 (150), 3 (141), 4 (9).
- Fate of 400 clones after 4 years, with Wilson 95 % intervals: escape 139 (30.2–39.5 %), Earth 22 (3.7–8.2 %),
  Moon 5 (0.5–2.9 %), still bound 234 (53.6–63.2 %). Gone by 1 / 2 / 3 / 4 years: 5 / 20 / 32 / 42 %.
- Astrometry: P13 78 positions, T08 31, T05 15; longest gap 62 d; χ² 279.5 for 380 residuals.

## 11. Update of 2026-12-09: Nov 30 observations, prediction to Dec 12

Sections 1–10 keep their November text. The analysis was rerun after four positions of 2026 Nov 30 (Z84)
were added; the numbers that changed are listed here, and the report carries the new values in its text.

**Input.** The connected trajectory is now fitted to 193 positions of 2025 Dec 29 – 2026 Nov 30
(`dv_solve.py --polish`: same 20 burns, 4.63 m/s, χ² 275.8 for 386 residuals, AMR 0.0144 m²/kg) and is a
prediction from Nov 30 to Dec 13.0 TT. The November window is Nov 22–30 (`orbits/2026-11-22_to_11-30/`).

**The Nov 26 pass was ballistic.**
- The orbit of Nov 22–25 predicts the Nov 30 positions 33″ off (PA 324°, scatter 0.11″), inside its 95 %
  spread (1.7–3.4′).
- One orbit fits Nov 22–30: 54 of 55 positions, 0.44″; a 444,117 ± 8 km; state 1σ 0.5–1.3 km, 2–9 mm/s
  (eight times tighter than Nov 22–25); an HPOP refit is 0.08 km from find_orb.
- With the area-to-mass ratio free: 0.0144 ± 0.0044 m²/kg (0.41″). The year's single value is 0.0144.

**Changed numbers.**

| section | quantity | before | now |
|---|---|---|---|
| 1, 3 | passes in the statistics | 25 | 26 (Dec 9 16:24 UTC, 37,809 km, 0.0932, predicted) |
| 3 | pass ratio, mean ± sd | 0.0920 ± 0.0017 | 0.0921 ± 0.0017 |
| 4 | apexes · λ₁ range (median) · λ₂ range (median) | 23 · 397–545 (473) · 18.6–22.2 (19.7) | 24 · 395–546 (471) · 18.5–22.3 (19.7) |
| 4 | survival from apexes, days | 19.5–61 (median 34) | 19.6–61 (median 34) |
| 4 | clones of the Nov orbit (×4 covariance, 300) | 2–3 passes, 15.7 / 22.5 / 29.5 d | 3 passes, 29.4 d; 297 miss the fourth |
| 4 | fate, 400 clones, 4 yr: escape / Earth / Moon / bound | 139 / 22 / 5 / 234 | 165 / 6 / 0 / 229 |
| 4 | first escape · first re-entry · first lunar impact | 136 d · 117 d · 111 d | 262 d · 550 d · none |
| 5 | burn-free orbit: nodes · span · median / 90 % / max | 97 · 322 d · 71 / 149 / 270 km | 101 · 334 d · 72 / 158 / 274 km |
| 6 | simulation span | 0.88 yr | 0.92 yr |
| 6 | 13.4 d, 1 km · 3 mm/s: median (p90) · per burn · excursion | 6.3 (8.0) m/s/yr · 0.23 m/s · 419 km | 6.4 (8.5) · 0.24 · 491 km |
| 6 | 13.4 d row, all navigation levels | 4.3 / 6.3 / 15.2 / 46.4 / 142 | 4.5 / 6.4 / 15.4 / 48.0 / 145 |
| 6 | by place of the burn (apex / +¼ / pass / +¾ half-rev) | 6.3 / – / 4.5 / 4.4 | 6.4 / 7.1 / 4.4 / 4.6 |
| 6 | lost at 30 km · 100 mm/s, 13.4 d | 17 % | 20 % |
| 10 | positions · stations · station-nights | 232 · 30 · 69 | 235 · 31 · 70 |
| 10 | burns: total · median · per year | 4.65 · 0.19 · 5.0 m/s | 4.63 · 0.18 · 5.0 m/s (per observed year) |

- **Why the fate shares moved.** The clone cloud is four times the covariance of the fitted state, and that
  covariance is now 8× smaller. The clones stay together for longer, so nothing is lost in the first eight
  months and the rare classes shrink. The shares of re-entry (0.7–3.2 %) and lunar impact (< 1.0 %) depend on
  the starting cloud and should be quoted with that caveat.
- **Forecast** (gravity-only clones, ×4 covariance): Dec 9 16:28 UTC 37.9k km (37.8–37.9k); Dec 23 08:58 UTC
  34.2k km (33.7–34.8k); Jan 5 74.9k km, i.e. the pattern ends without a burn. Sky spread 33″ (95 %) on
  Dec 12 19:27 UTC; the gravity-only orbit and the year solution differ by 67″ (289 km) then, so the force
  model sets the error (about 1′).
- **Unchanged.** The CR3BP family and member, the Jacobi statistics (2.063 ± 0.017), the interval model
  (48 min rms), the pole model (0.65° rms), the occultation durations, and the 2025 insertion fit.

## 12. The figure-8 as an analemma (2026-12-10)

Computed on the 2026 track from the first pass (Jan 8) to the last observation (Nov 30), in the Moon's
instantaneous orbit frame; u is CE6's argument of latitude from its node on the Moon's plane.

- **Sky track from the geocentre, relative to the Moon:** latitude above the Moon's plane ±56.4°, longitude
  offset ±19.4°. That is the analemma: what an observer would see photographing CE6 against the Moon daily.
- **Circular 1:1 model at i = 56.4°:** ±56.4° × ±16.7° on the sky (sin Δλ = tan²(i/2)); in the pulsating frame
  y ±0.224, z ±0.833, x 0.553–1.000. Observed: y ±0.27, z ±0.82, x 0.542–1.094.
- **Width decomposition:** the longitude offset is a projection term of ±16.8° (the inclined circle seen in the
  Moon's plane, as in a ground track or the equation of time's obliquity part) plus an along-track lag of ±2.9°.
  Both are 2×/rev in phase (harmonic fit: lag 2×/rev 2.50°, 1×/rev 0.04°), so they add. The lag is the Moon's
  forcing: r / d_Moon is 1.092 at the nodes and 0.986 at the apexes (2×/rev 0.048, 1×/rev 0.000), and CE6 is
  slower where it is farther out. It is the analogue of the lunar "variation" (Sun on the Moon, ±0.66°).
- **No 1×/rev term:** the longitude offset has 18.5° at 2×/rev and 0.06° at 1×/rev, so the two loops are
  identical. The solar analemma is lopsided because Earth's eccentricity adds a 1×/yr term (±1.9°) to the 2×/yr
  obliquity term (±2.5°). CE6's osculating e = 0.08–0.16 is not a Kepler ellipse: the radial motion is a centred
  oval (2×/rev), as the family's double symmetry requires. The Moon's own eccentricity shows instead in the timing
  and km of the passes (intervals 12.3 / 14.3 d, 34k / 37k km).
- **The synchrony is not Keplerian.** Mean angular rate about the Earth 13.281°/d (27.11 d) against the Moon's
  13.157°/d (27.36 d). A circular Kepler orbit at CE6's mean distance (396k km) would take 28.7 d; the osculating
  Earth-only period averages 34.4 d (32.1–40.7). The Moon's tidal pull adds on average 11 % to the inward force
  (+200 % at the passes), which is what (28.7 / 27.1)² − 1 = 12 % requires. A geosynchronous satellite is
  synchronous by its semi-major axis alone; CE6 is synchronous because the Moon pulls it.
- **13.4 d = half a "draconic" cycle:** between passes the Moon moves 176.43°; the rest of the 180° is the
  regression of CE6's node, 0.266°/d (a full circuit in 3.7 yr), the same bookkeeping as eclipse seasons.
