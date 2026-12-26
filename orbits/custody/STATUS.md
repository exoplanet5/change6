# Chang'e 6 orbiter: custody status

Written by `scripts/custody.py status` on 2026-12-26. Times are UTC.

## Recovery

New positions against the solution that ended on 2026-11-30 05:11 (carried on with no burn): **held, solution needs new nodes**.

| night | site | n | days after the last fitted position | O−C RA, Dec | offset | on the sky plane |
|---|---|---|---|---|---|---|
| 2026-11-25 | P13 | 2 | -4.5 | -0.8″, +0.0″ | 0.8″ | 2 km |
| 2026-11-29 | P13 | 3 | -0.4 | -0.8″, -0.1″ | 0.8″ | 1 km |
| 2026-12-19 | P13 | 2 | 19.3 | +115.9″, -23.6″ | 118.2″ | 213 km |
| 2026-12-20 | P13 | 4 | 20.3 | +125.9″, -79.2″ | 148.7″ | 269 km |
| 2026-12-21 | P13 | 6 | 21.4 | +123.7″, -130.6″ | 179.9″ | 329 km |
| 2026-12-25 | P13 | 4 | 25.4 | -12.6″, -172.4″ | 172.9″ | 308 km |

## Newest window

`orbits/2026-12-19_to_12-25/`: Dec 19 – 25, 16 of 16 positions, 0.33″ rms (find_orb, all planets, gravity only). The fit without the last night puts that night 142″ away.

## Trajectory

212 positions, χ² 312.8 for 424 residuals, 21 burns, 4.83 m/s in total, SRP area/mass 0.0143 m²/kg, worst seam 0.09 km.

Burns added by this update: 2026-12-05 16:07, 0.10 m/s; 2026-12-13 18:56, 0.10 m/s.

## Prediction

No burn after the last fitted one (2026-12-13 18:56, 0.10 m/s); drawn to 2027-02-01 00:00. 400 clones, covariance of `orbits/2026-12-19_to_12-25` × 4.

| lunar pass | distance | clones, 2.5–97.5 % | clones that keep the pattern |
|---|---|---|---|
| 2026-12-23 08:46 (inside the data) | 33,546 km | 33,541–33,553 km | 100 % |
| 2027-01-05 09:53 | 37,691 km | 37,648–37,748 km | 100 % |
| 2027-01-19 08:16 | 32,124 km | 31,448–33,154 km | 100 % |
| 2027-01-31 11:34 | 90,477 km | 35,318–152,631 km | 8 % |

97.5 % of the clones leave a circle of 1′ on 2027-01-01 06:00, 5′ on 2027-01-12 00:00, 30′ on 2027-01-18 07:00. A burn ends the prediction sooner: the reconstruction has one about every 16 days.

| date (0 h) | spread 50 % | 84 % | 97.5 % | geocentric distance | from the Moon |
|---|---|---|---|---|---|
| 2026-12-26 | 1″ | 2″ | 2″ | 369,619 km | 222,055 km |
| 2026-12-28 | 5″ | 11″ | 16″ | 365,324 km | 325,254 km |
| 2026-12-30 | 11″ | 24″ | 36″ | 374,296 km | 350,944 km |
| 2027-01-01 | 18″ | 38″ | 58″ | 393,081 km | 299,253 km |
| 2027-01-03 | 24″ | 50″ | 76″ | 416,844 km | 187,994 km |
| 2027-01-05 | 27″ | 58″ | 88″ | 440,551 km | 50,666 km |
| 2027-01-07 | 19″ | 42″ | 63″ | 432,651 km | 131,164 km |
| 2027-01-09 | 23″ | 53″ | 80″ | 415,010 km | 260,400 km |
| 2027-01-11 | 54″ | 2.1′ | 3.2′ | 399,513 km | 344,472 km |
| 2027-01-13 | 2.2′ | 5.1′ | 7.8′ | 388,640 km | 364,662 km |
| 2027-01-15 | 4.4′ | 10.0′ | 15.1′ | 384,121 km | 313,233 km |
| 2027-01-17 | 7.3′ | 16.0′ | 24.1′ | 386,678 km | 196,990 km |
| 2027-01-19 | 9.8′ | 21.5′ | 32.6′ | 395,037 km | 44,730 km |
| 2027-01-21 | 6.4′ | 13.7′ | 22.3′ | 373,552 km | 145,308 km |
| 2027-01-23 | 11.8′ | 25.2′ | 41.4′ | 350,055 km | 274,089 km |
| 2027-01-25 | 38.9′ | 82.4′ | 2.2° | 340,123 km | 330,795 km |
| 2027-01-27 | 93.4′ | 3.4° | 5.0° | 347,241 km | 301,946 km |
| 2027-01-29 | 2.6° | 5.8° | 8.6° | 368,022 km | 205,237 km |
| 2027-01-31 | 3.5° | 7.8° | 11.6° | 395,450 km | 98,100 km |

Ephemeris with the spread, hourly: `orbits/custody/ephem_P13_2026-12-25_01-31.csv`.
