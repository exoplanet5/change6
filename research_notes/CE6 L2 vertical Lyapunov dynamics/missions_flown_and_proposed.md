# Flight history of Earth–Moon libration / multi-body orbits, and whether a vertical Lyapunov orbit has ever been flown or proposed

Research date 2026-11-26. Status words used throughout: **flown**, **attempted**, **planned**, **studied**.
"GCAT" below is Jonathan McDowell's General Catalog, lunar/planetary registry `lprcat` (release 1.8.8, data update 2026 Oct 25), queried from the local mirror `~/sda/planet4589`; the public file is <https://planet4589.org/space/gcat/tsv/cat/lprcat.tsv>.

## 1. Flown missions and their orbit types: was any of them in a vertical Lyapunov orbit, even briefly?

### Takeaway
No. Every spacecraft that has operated at an Earth–Moon libration point flew a Lissajous, quasi-halo, halo, NRHO or DRO; none flew a vertical Lyapunov orbit, and no source found describes one as flown or attempted. If the Chang'e 6 orbiter's 2026 orbit is correctly identified as an Earth–Moon L2 vertical-family orbit, the evidence found supports calling it the first flown one, but no published source (Chinese or Western) yet labels it that way.

### Cited Findings

**Independent catalogue check (GCAT).** McDowell's registry lists only four Earth–Moon L2 phases and two L1 phases in the whole space age:

| Spacecraft | Point | Phase start – end (GCAT) | Source |
|---|---|---|---|
| Hiten | EML2 (flagged "?") | 1990 Nov? – 1990 Dec? | [GCAT lprcat](https://planet4589.org/space/gcat/tsv/cat/lprcat.tsv) |
| ARTEMIS P1 | EML2 | 2010 Aug 30 – 2010 Dec 30 | [GCAT lprcat](https://planet4589.org/space/gcat/tsv/cat/lprcat.tsv) |
| ARTEMIS P2 | EML1 | 2010 Oct 10 – 2011 Jul 15 | [GCAT lprcat](https://planet4589.org/space/gcat/tsv/cat/lprcat.tsv) |
| ARTEMIS P1 | EML1 | 2011 Jan 11 – 2011 Jun 24 | [GCAT lprcat](https://planet4589.org/space/gcat/tsv/cat/lprcat.tsv) |
| Chang'e-5 FTD (5-T1 service module) | EML2 | 2014 Nov 27 – 2015 Jan 5 | [GCAT lprcat](https://planet4589.org/space/gcat/tsv/cat/lprcat.tsv) |
| Queqiao | EML2 | 2018 May 26? – ongoing | [GCAT lprcat](https://planet4589.org/space/gcat/tsv/cat/lprcat.tsv) |

- GCAT does **not** class the Chang'e 6 orbiter as EML2. Its phases are: Sun–Earth L2 from 2024 Sep to "2025"; Earth orbit "2025" to 2025 Dec 11?; a lunar flyby 2025 Dec 11?–13? with a 3,000 km perilune on 2025 Dec 12 19:15; then Earth orbit from 2025 Dec 13?, canonical orbit at 2025 Dec 30 of 350,556 × 560,657 km, inclination 83.28° — [GCAT lprcat](https://planet4589.org/space/gcat/tsv/cat/lprcat.tsv)

**ARTEMIS P1 / P2 (flown; first Earth–Moon libration orbiters).**
- "ARTEMIS is the first mission flown to and continuously maintained in orbit about both co-linear Earth-Moon libration points"; P1 and P2 entered Earth–Moon Lissajous orbits on 2010 Aug 25 and Oct 22, were maintained for 11 months (P1 at L2 then L1, P2 at L1), and entered elliptical lunar orbits on 2011 Jun 27 and Jul 17 — [Folta, Woodard, Cosgrove, NTRS 20110015252](https://ntrs.nasa.gov/api/citations/20110015252/downloads/20110015252.pdf). GCAT gives slightly different phase dates (table above).
- Orbit dimensions (max X / Y / Z amplitude, period): P1 at L2 32,686 / 63,520 / 35,198 km, 15.47 d; P1 at L1 23,656 / 58,816 / 2,387 km, 13.51 d; P2 at L1 30,742 / 67,710 / 4,680 km, 14.19 d — [NTRS 20110015252](https://ntrs.nasa.gov/api/citations/20110015252/downloads/20110015252.pdf)
- There were "no size or orientation requirements on these orbits"; over the 11 months the Lissajous orbits "evolved from a inclined (Z-amplitude) motion to one that is nearly planar (almost Lyapunov like)" — [NTRS 20110015252](https://ntrs.nasa.gov/api/citations/20110015252/downloads/20110015252.pdf)
- Operations: maneuvers every 7–14 days near x-axis crossings; total station-keeping 3.99 m/s (P1) and 3.24 m/s (P2); projected 7.39 m/s/yr at L2 and 5.28 m/s/yr at L1 (P1), 5.09 m/s/yr (P2); navigation and maneuver errors must stay below tenths of cm/s; the dynamics must be modelled over at least 21 days; earlier studies had predicted 60–100 m/s/yr — [NTRS 20110015252](https://ntrs.nasa.gov/api/citations/20110015252/downloads/20110015252.pdf)
- A 2012 Folta paper names the vertical orbit as one of the periodic families near L1 but does not say ARTEMIS flew one — [Folta, IAA 2012](https://artemis.igpp.ucla.edu/pubs/2012_nonrefereed/Folta_IAA_12.pdf) (seen via search summary only).

**Chang'e 5-T1 service module (flown; EML2 Lissajous, 2014–2015).**
- After a lunar free-return flyby (2014 Oct 27–28) the service module flew to EML2 (2014 Nov 27 – 2015 Jan 5), then entered lunar orbit on 2015 Jan 11 — [GCAT lprcat](https://planet4589.org/space/gcat/tsv/cat/lprcat.tsv)
- A Beijing Institute of Technology paper states the 5-T1 service module "先后开展了地-月拉格朗日L2点拓展任务与环月探测拓展任务" (did an EML2 extended mission, then a lunar-orbit one) — [Dong, Shang, Guo, Sci. Sin. PMA 2025](https://cdn.sciengine.com/doi/pdf/F3B7E5091D8E4EEBAA6CA1FE4860F3DE)
- Wikipedia's "200 x 5,300 km Lissajous orbit around Earth-Moon L2 with a period of 8 hours" mixes up the L2 orbit with the later lunar orbit — [Wikipedia, Chang'e 5-T1](https://en.wikipedia.org/wiki/Chang%27e_5-T1)

**Queqiao (flown; EML2 halo, 2018–).**
- Launched 2018 May 20, lunar swingby, entered the L2 halo mission orbit on 2018 Jun 14, about 65,000 km from the Moon; described as the first lunar relay satellite at that location — [Wikipedia, Queqiao-1](https://en.wikipedia.org/wiki/Queqiao-1)
- It runs on a "地月L2点Halo轨道" with one orbit-maintenance cycle every 7 days — [Zhang Kebei et al., J. Deep Space Exploration 2025](http://jdse.bit.edu.cn/sktcxb/cn/article/pdf/preview/10.3724/j.issn.2096-9287.2025.20250085.pdf)
- A Chinese review calls it "首个在地月周期轨道长期稳定运行的通讯卫星" and counts 15 probes that had reached Earth–Moon or Sun–Earth libration points by its date — [Li Xiangyu et al., 力学学报](https://lxxb.cstam.org.cn/cn/article/pdf/preview/10.6052/0459-1879-20-367.pdf)
- Longjiang-1 failed after translunar injection; Longjiang-2 flew a 350 × 13,700 km lunar orbit and impacted on 2019 Jul 31 (lunar orbits, not libration) — [Wikipedia, Queqiao-1](https://en.wikipedia.org/wiki/Queqiao-1)

**Chang'e 2, Chang'e 5 orbiter, Chang'e 6 orbiter (flown; Sun–Earth points, then other orbits).**
- Chang'e 2: Sun–Earth L2 from 2011 Aug 25 to 2012 May 30 — [GCAT lprcat](https://planet4589.org/space/gcat/tsv/cat/lprcat.tsv); Lissajous orbit — [eoPortal](https://www.eoportal.org/satellite-missions/chang-e-2)
- Chang'e 5 orbiter: captured at Sun–Earth L1 on 2021 Mar 15 into a ~6-month-period orbit; lunar flyby 2021 Sep; left L1 for the lunar DRO — [Wikipedia, Chang'e 5](https://en.wikipedia.org/wiki/Chang%27e_5). GCAT has it at the Moon from 2021 Dec 2 to 2023 Mar 22, in Earth orbit to 2024 Mar 22, then heliocentric — [GCAT lprcat](https://planet4589.org/space/gcat/tsv/cat/lprcat.tsv)
- The DRO was identified by amateur trackers, not announced; "if CE-5 is indeed in DRO, it would be the first human-made object there" — [Burke, The Space Review 2022](https://www.thespacereview.com/article/4365/1); [SpaceNews via eoPortal](https://www.eoportal.org/satellite-missions/chang-e-5)
- Chang'e 6 orbiter: reached Sun–Earth L2 (2024 Sep 9 per Scott Tilley's tracking) — [SpaceNews](https://spacenews.com/change-6-orbiter-turns-up-at-sun-earth-lagrange-point-after-moon-sampling-mission/); a Chinese wiki gives 2024 Sep 26, a Lissajous orbit and three mid-course corrections — [卫星百科](https://sat.huijiwiki.com/wiki/%E5%AB%A6%E5%A8%A5%E5%85%AD%E5%8F%B7)

**NRHO, DRO and resonant orbits (flown; not libration-point vertical orbits).**
- CAPSTONE: lunar orbit insertion 2022 Nov 14 00:38, 1,748 × 89,179 km, inclination 101.1° (the NRHO) — [GCAT lprcat](https://planet4589.org/space/gcat/tsv/cat/lprcat.tsv); insertion maneuver about 20 m/s — [CAPSTONE summary, SmallSat](https://digitalcommons.usu.edu/cgi/viewcontent.cgi?article=5595&context=smallsat) (via search summary)
- Artemis I Orion entered a DRO in November 2022 — [Wikipedia, Distant retrograde orbit](https://en.wikipedia.org/wiki/Distant_retrograde_orbit)
- DRO-A/B: launched 2024 Mar 13 on CZ-2C/YZ-1S; the upper stage failed, and the satellites raised their own apogee to reach DRO; DRO-B was moved to a resonant Earth orbit in March 2025; DRO-L is the low-Earth-orbit partner — [Gunter's Space Page](https://space.skyrocket.de/doc_sdat/dro-a.htm). GCAT: DRO-A lunar orbit from 2024 Jun 14, DRO-B from 2024 Aug? — [GCAT lprcat](https://planet4589.org/space/gcat/tsv/cat/lprcat.tsv)
- Queqiao-2: elliptical lunar orbit, 306 × 16,895 km, 119.5° (2024 Sep) — [GCAT lprcat](https://planet4589.org/space/gcat/tsv/cat/lprcat.tsv)
- Tiandu-1: left lunar orbit in 2025 Mar?; Earth orbit 50,097 × 305,374 km, 14.6° on 2025 May 24 — [GCAT lprcat](https://planet4589.org/space/gcat/tsv/cat/lprcat.tsv). A perigee maneuver on 2025 May 22 put it in a 3:1 Earth–Moon resonant orbit, announced as a world first — [Xinhua via SCIO](http://english.scio.gov.cn/chinavoices/2025-05/28/content_117900045.html); that priority is disputed (IBEX, 2011) — [SCMP](https://www.scmp.com/news/china/science/article/3312860/did-chinas-tiandu-1-satellite-beat-us-competitors-critical-earth-moon-orbit)

**Attempted, not achieved.**
- EQUULEUS was heading for an "Earth-Moon L2 (EML2) near-rectilinear quasi-Halo orbit"; contact was lost on 2023 May 18 during the cruise, before arrival — [Kawabata et al., SmallSat 2024](https://digitalcommons.usu.edu/cgi/viewcontent.cgi?article=5827&context=smallsat)
- LunaH-Map flew past the Moon on 2022 Nov 21 and was heliocentric by 2023 Jan? — [GCAT lprcat](https://planet4589.org/space/gcat/tsv/cat/lprcat.tsv)

**Planned.**
- NASA's Gateway design uses a near-rectilinear halo orbit — [AFRL, A Primer on Cislunar Space](https://www.afrl.af.mil/Portals/90/Documents/RV/A%20Primer%20on%20Cislunar%20Space_Dist%20A_PA2021-1271.pdf?ver=vs6e0sE4PuJ51QC-15DEfg%3D%3D)

**Literature as of late 2026 still treats vertical orbits as unflown.**
- An October 2026 paper on Earth–Moon vertical orbits says they are "considered for high-latitude lunar observation and cislunar navigation" and cites only studies (Grebow, Pergola & Alessi, Heiligers, Zhang & Xu), no flight — [Phung & Shimane, arXiv 2610.10803](https://arxiv.org/abs/2610.10803)

### Inferences
- ARTEMIS P1 at L2 is the closest flown precedent in out-of-plane size: Z amplitude 35,198 km against Y 63,520 km. That is a Lissajous orbit about one-ninth the ±315,000 km excursion reported for Chang'e 6, and it decayed toward planar rather than being held.
- The Chang'e 6 sequence in GCAT (close lunar flyby on 2025 Dec 12, then an 83°-inclined orbit at lunar distance by Dec 30) indicates the mid-December "reconfiguration" in the local tracking history (inclination 29° to 84°) was done largely by a lunar gravity assist rather than by one large burn. Gray's note of a maneuver on 2025 Nov 8 fits a targeting burn for that flyby; this is not confirmed.
- Public catalogues describe the object as a high-inclination Earth orbit. The "vertical Lyapunov" label is this project's own dynamical identification; calling it a "first" rests on that identification being right.

### Gaps
- Not verified this session: Queqiao's halo Z amplitude (~13,000 km) and ~14-day period (the Space: Science & Technology paper returned HTTP 403); Chang'e 5-T1 Lissajous amplitudes (ScienceDirect 403); ISEE-3 halo amplitudes and its 1982–83 lunar swingby details; exact Artemis I DRO insertion and departure dates; LunaH-Map's failure cause; Gateway's 2026 programme status.
- Sources conflict on when Chang'e 5 entered DRO: GCAT 2021 Dec 2, The Space Review "as of January 2022", Wikipedia both February and April 2022.
- Sources conflict on DRO-B's resonance (Gunter: "resonant earth orbit", March 2025; SCMP cites Scott Tilley for 3:2). A search summary also said Tiandu-1 came from a DRO, which GCAT contradicts.
- Sources checked for a prior vertical-orbit flight, with none found: GCAT lprcat, NTRS ARTEMIS papers, Bill Gray's sat_id2 page, Wikipedia mission pages (Chang'e 5, 5-T1, 6, Queqiao-1, DRO), SpaceNews, The Space Review, Gunter's Space Page, AFRL primer, arXiv 2610.10803 and 2606.26367 (abstract only), Chinese journals listed in section 5. Not reached: Seesat-l archives, Marco Langbroek's blog, Daniel Estévez's blog, Moon Monday issues after #193, Jonathan's Space Report text issues.

## 2. Has any Sun–Earth libration mission flown a vertical-type or figure-eight orbit?

### Takeaway
No evidence of one. Sun–Earth libration spacecraft are described as halo or Lissajous; I found no source describing a vertical Lyapunov or "eight-shaped" orbit as flown or proposed there, but I verified orbit types for only a few missions.

### Cited Findings
- GCAT lists these Sun–Earth L1/L2 residents or visitors: ISEE-3, Hiten, Wind, SOHO, ACE, WMAP, Genesis, Herschel, Planck, ARTEMIS P1/P2 (transfer), Chang'e 2, GRAIL Ebb/Flow (transfer), Gaia, DSCOVR, LISA Pathfinder, Spektr-RG, Chang'e 5 orbiter, JWST, CAPSTONE and Danuri (transfer), Euclid, Aditya-L1, Chang'e 6 orbiter, Carruthers, IMAP, SOLAR-1, Roman — [GCAT lprcat](https://planet4589.org/space/gcat/tsv/cat/lprcat.tsv)
- SOHO flies a quasi-periodic halo (period about 178 days); ACE a moderately small Lissajous; Wind a large-amplitude Lissajous close to SOHO's halo in size — [Long-term missions at Sun–Earth L1: ACE, SOHO, Wind](https://files01.core.ac.uk/download/pdf/158348809.pdf) (via search summary)
- JWST entered a halo orbit about Sun–Earth L2 on 2022 Jan 24; Gaia used a Lissajous orbit — [Wikipedia, Halo orbit](https://en.wikipedia.org/wiki/Halo_orbit)
- ISEE-3 in 1978 was the first spacecraft in a Sun–Earth libration-point orbit — [Li Xiangyu et al., 力学学报](https://lxxb.cstam.org.cn/cn/article/pdf/preview/10.6052/0459-1879-20-367.pdf)
- Chang'e 5 orbiter (L1) and Chang'e 6 orbiter (L2) extended missions were designed and reported as Lissajous orbits — [Liu Lei et al., 宇航学报 2022](https://www.ppdoc.com/periodical/2af97e587d5586f2324d54aeba91e983.html); [卫星百科](https://sat.huijiwiki.com/wiki/%E5%AB%A6%E5%A8%A5%E5%85%AD%E5%8F%B7)

### Inferences
- The term "figure-8" is used in the AFRL primer for free-return cycler legs, a different object from the vertical family's rotating-frame figure-eight; search hits on "figure-8" are not evidence of vertical orbits.

### Gaps
- Orbit types for Herschel, Planck, Euclid, Spektr-RG, Genesis, WMAP, DSCOVR and Aditya-L1 were not checked against ESA/NASA/ISRO primary documents (only a low-reliability wiki summary was returned).
- No targeted search result addressed Sun–Earth vertical or "eight-shaped Lissajous" proposals; absence here is weak evidence.

## 3. Mission concepts that proposed vertical Lyapunov orbits

### Takeaway
Vertical orbits have been studied since at least 2008 for lunar-pole communications, lunar navigation constellations and cislunar traffic surveillance, and in April 2026 a Chinese team published a transfer design for launching a spacecraft into one. All are studies; none reached flight.

### Cited Findings
- **Lunar south pole relay (studied, 2008).** Grebow, Ozimek, Howell and Folta examined halo, vertical and butterfly families near L1/L2 for two-spacecraft coverage of a Shackleton station, including a 14-day and a 16-day L1 vertical orbit and a 16-day L2 vertical orbit — [J. Spacecraft and Rockets 45(2)](https://engineering.purdue.edu/people/kathleen.howell.1/Publications/Journals/2008_JSR_GreOziHowFol.pdf)
- **Solar-sail lunar observation (studied, 2016).** Two solar-sail L2 displaced vertical Lyapunov orbits give continuous view of the lunar South Pole and the centre of the Aitken Basin above 15° elevation — [Heiligers, Parker, Macdonald, AIAA/AAS 2016](https://strathprints.strath.ac.uk/61699/8/Heiligers_etal_AIAA_AAS_2016_Novel_solar_sail_mission_concepts_for_high_latitude_earth_and_lunar.pdf)
- **Transfers to that constellation (studied, 2018–19).** One Soyuz launch delivers two 1,160 kg sailcraft, with transfer times of 53.06 and 67.89 days — [van den Oever & Heiligers, ICATT](https://indico.esa.int/event/224/papers/3881/files/214-TemplateICATT.pdf)
- **Lunar navigation constellations (studied, 2014).** Zhang and Xu proposed libration-point navigation constellations (L1,2; L2,4,5; L1,2,4,5) — [Journal of Navigation 2014](https://www.cambridge.org/core/journals/journal-of-navigation/article/abs/universe-light-house-candidate-architectures-of-the-libration-point-satellite-navigation-system/ECC670F0FBA83AC666FCA13A4C4BAA00); they "reported improved cislunar navigation performance for architectures with the L1 navigation satellite on a halo or vertical Lyapunov orbit" — [Phung & Shimane, arXiv 2610.10803](https://arxiv.org/html/2610.10803)
- **L1 coverage study (studied).** Pergola and Alessi characterised L1 vertical Lyapunov, halo and Lissajous orbits by lunar coverage, eclipse and maintenance — as cited in [arXiv 2610.10803](https://arxiv.org/html/2610.10803)
- **Chinese navigation-satellite candidate (studied, 2023–24).** Peng and Wan analysed shadowing over three years for "a specific vertical Lyapunov orbit in the cislunar space", stating the work "provides support for the future vertical Lyapunov orbit mission"; the orbit was selected as a candidate for a lunar autonomous navigation satellite — [Advances in Transdisciplinary Engineering 51, EEI 2023](https://ebooks.iospress.nl/doi/10.3233/ATDE240098)
- **Cislunar traffic management (studied, 2021).** ExoAnalytic proposed vertical orbits about L3, L4 and L5 as sensor orbits — [Cunio et al., AMOS 2021](https://amostech.com/TechnicalPapers/2021/Poster/Cunio.pdf)
- **Chinese resonant navigation constellation (studied, 2025).** A 宇航学报 design method builds its orbit library from Lyapunov, three-dimensional collinear-point families and triangular-point vertical orbits — [宇航学报 46(8), 2025](https://www.spacejournal.cn/yhxb/en/article/pdf/preview/10.3873/j.issn.1000-1328.2025.08.010.pdf)
- **Transfer design to an Earth–Moon vertical orbit (studied, April 2026).** Fan Dawei, Liu Yong, Liu Lei, Liang Weiguang and Li Haohao, "Design of the Transfer Orbit for the Three-body Vertical Orbit in the Earth-Moon System", *Manned Spaceflight*: direct launch needs about 800 m/s at insertion with a ~5-day transfer; a lunar gravity assist cuts insertion to about 300 m/s with a 20–30 day transfer — [doi:10.3724/zrht.1674-5825.2026017](https://doi.org/10.3724/zrht.1674-5825.2026017)
- **High-fidelity baseline (studied, Oct 2026).** A representative L2 vertical orbit (JPL catalogue ID 1036, period 24.50 days) yields a 5.5-year ephemeris reference with negligible deterministic correction and survives five-year Monte Carlo station-keeping — [Phung & Shimane, arXiv 2610.10803](https://arxiv.org/html/2610.10803)
- **SDA studies that leave vertical orbits out.** A 2026 Purdue design excludes the L1 and L2 vertical families for lacking synodic-resonant members, excessive instability or geometry far from the Moon — [Howell group, AAS 26-628](https://engineering.purdue.edu/people/kathleen.howell.1/Publications/Conferences/2026_AAS_SadHow.pdf). Candidate sets in three other observer-placement papers contain no vertical family — [arXiv 2610.33313](https://arxiv.org/html/2610.33313v1); [arXiv 2410.06425](https://arxiv.org/html/2410.06425v1); [JSR 10.2514/1.A36361](https://arc.aiaa.org/doi/10.2514/1.A36361)
- The AFRL primer names halo, Lyapunov and DRO families and resonant Lyapunov/DRO sensor orbits; it does not discuss vertical orbits — [AFRL primer](https://www.afrl.af.mil/Portals/90/Documents/RV/A%20Primer%20on%20Cislunar%20Space_Dist%20A_PA2021-1271.pdf?ver=vs6e0sE4PuJ51QC-15DEfg%3D%3D)

### Inferences
- Liu Lei and Liu Yong are Beijing Aerospace Control Center flight-dynamics authors (their 2022 Chang'e 5 extended-mission paper carries that affiliation), so the April 2026 vertical-orbit paper very likely comes from the centre that flies the Chang'e extended missions. Its affiliation line was not read directly.
- That paper's lunar-gravity-assist strategy matches what Chang'e 6 was observed doing four months before publication (flyby 2025 Dec 12, inclined orbit by Dec 30). The abstract frames the problem as launch from Earth and does not mention Chang'e 6, so the link is circumstantial.

### Gaps
- The full text of the *Manned Spaceflight* paper could not be opened (DOI redirect returned an empty page; the journal's 2026 issue 1 index does not list it). Which libration point, what amplitude and what application it targets are unknown.
- One search summary reported an SDA optimisation whose best constellation included an "L2 Vertical" observer (42 feasible L2 vertical orbits, none at L1). I could not find the paper it came from; treat as unverified.
- Not found: vertical-orbit proposals for space VLBI or astronomy, Earth–Moon cyclers, AFRL Oracle/CHPS, or papers by Frueh, Bolden or Gupta that select a vertical orbit. Pergola & Alessi was not read directly.

## 4. Advantages and disadvantages claimed for vertical orbits

### Takeaway
The claimed benefit is geometry: large out-of-plane excursions that see both lunar poles and look into the cislunar volume from outside the Earth–Moon plane. The cost is strong instability and coverage gaps where the figure-eight crosses the plane.

### Cited Findings
**Advantages**
- Vertical orbits "bend toward both the north and south poles of the moon, a favorable characteristic for polar coverage" — [Grebow et al. 2008](https://engineering.purdue.edu/people/kathleen.howell.1/Publications/Journals/2008_JSR_GreOziHowFol.pdf)
- Because their out-of-plane motion exceeds that of halo orbits, the 16-day verticals reach the White Sands ground station nearly 52% of the time — [Grebow et al. 2008](https://engineering.purdue.edu/people/kathleen.howell.1/Publications/Journals/2008_JSR_GreOziHowFol.pdf)
- For surveillance they "provide lines of sight from the outer edge to all parts of the inside volume", likened to Clarke constellations at Earth — [Cunio et al. 2021](https://amostech.com/TechnicalPapers/2021/Poster/Cunio.pdf)
- A vertical Lyapunov orbit "can cover the lunar poles, some Earth-Moon transfer orbits", hence its choice as a navigation-satellite candidate — [Peng & Wan](https://ebooks.iospress.nl/doi/10.3233/ATDE240098) (search highlight of the paper text)
- With a sail, two spacecraft half a period apart give 100% temporal coverage of the South Pole and Aitken Basin at 15° elevation while keeping Earth in view — [Heiligers et al. 2016](https://strathprints.strath.ac.uk/61699/8/Heiligers_etal_AIAA_AAS_2016_Novel_solar_sail_mission_concepts_for_high_latitude_earth_and_lunar.pdf)

**Disadvantages**
- Instability: stability index 690 (14-day L1), 370 (16-day L1) and 515 (16-day L2), against 1.0–1.25 for near-rectilinear halos and 11.3 for a butterfly — [Grebow et al. 2008](https://engineering.purdue.edu/people/kathleen.howell.1/Publications/Journals/2008_JSR_GreOziHowFol.pdf)
- "All solar sail vertical Lyapunov orbits are highly unstable" — [Heiligers et al. 2016](https://strathprints.strath.ac.uk/61699/8/Heiligers_etal_AIAA_AAS_2016_Novel_solar_sail_mission_concepts_for_high_latitude_earth_and_lunar.pdf)
- One-period finite-time Lyapunov exponent of 0.327–0.370 per day along the L2 1036 reference — [arXiv 2610.10803](https://arxiv.org/html/2610.10803)
- Coverage gaps: "Because of the nature of the figure-eight shape, no two spacecraft combination exhibits complete coverage"; the pole station sees neither spacecraft 1.39% of the time, inter-spacecraft line of sight holds 94.33% of the time, and "due to passage behind the moon, L2 vertical orbits do not possesses 100% line-of-sight access with the Earth" — [Grebow et al. 2008](https://engineering.purdue.edu/people/kathleen.howell.1/Publications/Journals/2008_JSR_GreOziHowFol.pdf)
- Range: the 16-day verticals sit 48,600–82,100 km (L1) and 55,800–69,600 km (L2) above the Moon, far higher than NRHO periapses — [Grebow et al. 2008](https://engineering.purdue.edu/people/kathleen.howell.1/Publications/Journals/2008_JSR_GreOziHowFol.pdf)
- Operations: antennas must point at high angles at the northern and southern extremes, and the plane crossings pass through the busiest region near the libration point — [Cunio et al. 2021](https://amostech.com/TechnicalPapers/2021/Poster/Cunio.pdf)
- Sensitivity to lunar eccentricity is larger than for other families because of proximity to the Moon; in a perturbed model South Pole elevation dips to 14.4° for 0.3 day per year — [Heiligers et al. 2016](https://strathprints.strath.ac.uk/61699/8/Heiligers_etal_AIAA_AAS_2016_Novel_solar_sail_mission_concepts_for_high_latitude_earth_and_lunar.pdf)
- Ephemeris-error sensitivity peaks near z = 0 for vertical Lyapunov orbits and is smallest at the Z extremes — [大地测量与地球动力学](https://html.rhhz.net/DDCLYDQDLX/html/13185.htm)
- Access cost: about 800 m/s insertion direct from Earth, about 300 m/s via lunar flyby — [Fan et al. 2026](https://doi.org/10.3724/zrht.1674-5825.2026017)

### Inferences
- An FTLE of 0.33–0.37 per day means errors grow e-fold in about 2.7–3.1 days on a 24.5-day vertical orbit, so station-keeping every two to three weeks (as reconstructed locally for Chang'e 6) is sparse relative to ARTEMIS practice of every 7–14 days.
- Grebow notes that as the vertical family continues, larger members "encompass both primaries". A member with ±315,000 km excursion is in that large-amplitude regime, which none of the cited proposals analysed; they all used orbits within 100,000 km of the Moon.

### Gaps
- No published station-keeping cost in m/s per year for a vertical orbit was extracted (the arXiv 2610.10803 abstract gives none; the body was not fully read).
- Eclipse-avoidance and "no lunar occultation of the Earth link" were suggested in the brief as claimed advantages; I found no source asserting either. Grebow states the opposite for Earth line of sight at L2.

## 5. Any published Chinese statement that a spacecraft was sent to an Earth–Moon vertical Lyapunov or large-amplitude / high-inclination L2 orbit, 2024–2026

### Takeaway
None found. Official and journal sources stop at the Sun–Earth L2 Lissajous orbit of September 2024; everything known about the 2025–2026 orbit comes from outside trackers.

### Cited Findings
- The Chang'e 6 system paper (CAST authors, published 2025 May) ends its flight account at the 2024 Jun 25 separation and avoidance maneuver — [Yang Mengfei et al., Sci. Sin. Tech. 2025](https://cdn.sciengine.com/doi/pdfView/E6A4B878CEFF49F3A646F919B758F8DC)
- A mission-orbit design paper says the orbiter performed two evasive maneuvers and transferred to a Sun–Earth L2 Lissajous orbit — [ScienceDirect S2692765926000475](https://www.sciencedirect.com/org/science/article/pii/S2692765926000475) (via search summary)
- English Wikipedia's only extended-mission statement is the 2024 Sep 9 capture at Sun–Earth L2 — [Wikipedia, Chang'e 6](https://en.wikipedia.org/wiki/Chang'e_6)
- Studied options for sample-return orbiters do not include a vertical orbit: the Beijing Aerospace Control Center's Chang'e 5 study covered Sun–Earth Lissajous, Earth–Moon Lyapunov (L1 and L2, via lunar flyby) and NRHO, at 103–400 m/s and 70–90 days — [Liu Lei et al., 宇航学报 2022](https://www.ppdoc.com/periodical/2af97e587d5586f2324d54aeba91e983.html); a 2025 study using the Chang'e 6 return trajectory covered DRO (670–783 m/s total) and asteroid flybys — [Dong, Shang, Guo 2025](https://cdn.sciengine.com/doi/pdf/F3B7E5091D8E4EEBAA6CA1FE4860F3DE)
- Tracker record: Bill Gray's identification log notes on 2025 Nov 30 that the object "maneuvered on Nov 8" and "hadn't been seen for a while", then lists identifications through 2026 Oct 6 with no orbit-type remark — [Project Pluto sat_id2](https://www.projectpluto.com/sat_id2.htm)
- A Chinese-language blog (2026 Feb 3), citing a Scott Tilley post, says the orbiter reappeared in cislunar space in mid-December 2025, flew past the Moon at 3,000 km, entered an inclined ~50-day orbit, then on 2025 Dec 31 an 85°, ~40-day geocentric orbit, and that China has given no explanation — [joseph-tang.blogspot.com](https://joseph-tang.blogspot.com/2026/02/6.html)

### Inferences
- China did not announce the Chang'e 5 DRO either; silence is the pattern for these extended missions, so the absence of a statement says little about intent.
- The April 2026 vertical-orbit transfer paper (section 3) is the nearest thing to a Chinese publication on the subject, and it is a design study.

### Gaps
- Scott Tilley's original post (x.com status 2009132187891978391) could not be read; its content is known only through the blog.
- Not searched directly: CNSA/CLEP news pages, CCTV, 中国航天报, Xinhua Chinese-language wire, and conference programmes (e.g. the 2026 载人航天学术大会). Chinese-language web searches for 嫦娥六号轨道器 with 垂直Lyapunov / 大幅值 / 地月L2 returned nothing relevant.
- The first ~100,000 characters of Gray's page were read; the remainder (older entries) was not.
