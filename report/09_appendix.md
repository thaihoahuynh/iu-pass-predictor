# Appendices

## Appendix A – Satellite set and data provenance

**Table A.1.** The 23 satellites of the CelesTrak snapshot (source: `data/manifest.csv`). TLEs were
downloaded on 2026-12-06 from `https://celestrak.org/NORAD/elements/gp.php?CATNR=<NORAD>&FORMAT=tle`;
the age is counted at download time.

| Name | NORAD | Class | Perigee (km) | Apogee (km) | i (°) | e | Period (min) | TLE epoch (UTC) | Age (d) |
|---|---|---|---|---|---|---|---|---|---|
| ISS (ZARYA) | 25544 | VLEO | 412.5 | 422.5 | 51.63 | 0.00073 | 92.92 | 2026-12-05 21:47 | 0.40 |
| CSS (TIANHE) | 48274 | VLEO | 382.0 | 393.1 | 41.47 | 0.00083 | 92.31 | 2026-12-05 10:23 | 0.87 |
| LILACSAT-2 | 40908 | VLEO | 391.6 | 399.4 | 97.44 | 0.00057 | 92.47 | 2026-12-05 21:59 | 0.39 |
| UWE-4 | 43880 | VLEO | 382.9 | 395.8 | 97.59 | 0.00095 | 92.34 | 2026-12-05 19:02 | 0.51 |
| SONATE-2 | 59112 | VLEO | 334.9 | 340.5 | 97.56 | 0.00042 | 91.29 | 2026-12-05 22:05 | 0.38 |
| KNACKSAT-2 | 67683 | VLEO | 309.2 | 315.7 | 51.62 | 0.00048 | 90.77 | 2026-12-05 17:15 | 0.73 |
| VNREDSAT 1 | 39160 | LEO | 677.6 | 679.3 | 97.89 | 0.00012 | 98.32 | 2026-12-05 22:59 | 0.34 |
| METEOR-M2 3 | 57166 | LEO | 808.4 | 814.9 | 98.59 | 0.00046 | 101.12 | 2026-12-05 23:01 | 0.34 |
| METEOR-M2 4 | 59051 | LEO | 811.5 | 822.7 | 98.73 | 0.00078 | 101.23 | 2026-12-05 22:58 | 0.34 |
| HST | 20580 | LEO | 467.1 | 469.6 | 28.48 | 0.00018 | 93.96 | 2026-12-05 09:06 | 0.92 |
| FUNCUBE-1 (AO-73) | 39444 | LEO | 507.6 | 554.9 | 97.85 | 0.00342 | 95.26 | 2026-12-05 21:24 | 0.41 |
| DIWATA-2B | 43678 | LEO | 556.0 | 571.6 | 98.12 | 0.00112 | 95.94 | 2026-12-05 22:13 | 0.38 |
| NOAA 15 | 25338 | LEO | 794.0 | 808.2 | 98.50 | 0.00099 | 100.90 | 2026-12-06 03:54 | 0.29 |
| GPS BIIF-7 (PRN 09) | 40105 | MEO | 20086.4 | 20277.1 | 55.48 | 0.00359 | 717.96 | 2026-12-05 13:33 | 0.74 |
| GPS BIII-1 (PRN 04) | 43873 | MEO | 20070.4 | 20293.3 | 55.80 | 0.00419 | 717.96 | 2026-12-05 13:04 | 0.76 |
| GSAT0203 (GALILEO 7) | 40544 | MEO | 23203.3 | 23240.6 | 56.72 | 0.00063 | 844.69 | 2026-12-05 11:52 | 0.81 |
| COSMOS 2544 (GLONASS 759) | 44850 | MEO | 19092.7 | 19166.9 | 65.67 | 0.00145 | 675.73 | 2026-12-05 18:40 | 0.52 |
| BEIDOU-3 M2 (C20) | 43002 | MEO | 21510.9 | 21545.3 | 56.84 | 0.00062 | 773.24 | 2026-12-05 21:33 | 0.41 |
| VINASAT-1 | 32767 | GEO | 35779.6 | 35793.2 | 0.02 | 0.00016 | 1436.09 | 2026-12-05 22:06 | 0.38 |
| VINASAT-2 | 38332 | GEO | 35777.3 | 35795.7 | 0.01 | 0.00022 | 1436.09 | 2026-12-05 22:06 | 0.38 |
| HIMAWARI-9 | 41836 | GEO | 35779.0 | 35794.1 | 0.01 | 0.00018 | 1436.10 | 2026-12-05 05:02 | 1.09 |
| THAICOM 6 | 39500 | GEO | 35779.5 | 35794.4 | 0.08 | 0.00018 | 1436.11 | 2026-12-05 21:51 | 0.39 |
| GEO-KOMPSAT-2A | 43823 | GEO | 35783.6 | 35788.5 | 0.04 | 0.00006 | 1436.07 | 2026-12-05 22:05 | 0.38 |

**Table A.2.** Other raw data committed to the repository.

| Data | File(s) | Source and query | Retrieved (UTC) | Size |
|---|---|---|---|---|
| TLE history, ISS | `data/raw/spacetrack/25544_gp_history_10d_20261206.tle` | Space-Track `gp_history`, `NORAD_CAT_ID/25544/EPOCH/>now-10/orderby/EPOCH asc/format/3le` | 2026-12-06 07:16 | 28 TLEs after de-duplication (38 before) |
| TLE history, SONATE-2, VNREDSat-1, GPS BIIF-7, VINASAT-1 | `data/raw/spacetrack/{59112,39160,40105,32767}_gp_history_10d_20261206.tle` | Space-Track `gp_history`, `NORAD_CAT_ID/59112,39160,40105,32767/EPOCH/>now-10/orderby/GP_ID asc/format/3le` | 2026-12-06 08:11 | 9, 38, 9, 35 TLEs |
| SatNOGS station list | `data/raw/satnogs/stations_all.json` | `network.satnogs.org/api/stations/` | 2026-12-06 07:17 | 4619 stations (310 online) |
| SatNOGS good observations | `data/raw/satnogs/obs_good_gs{3068,5024,4789}_p5.json` | `api/observations/?ground_station=<id>&status=good`, ≤ 5 pages | 2026-12-06 09:49 | 125, 125, 6 observations |
| WP5 observation set | `data/raw/satnogs/wp5_observations.json` | selected from the cached listings | 2026-12-06 | 33 observations |
| Waterfalls | `data/raw/satnogs/waterfalls/*.png` | static image files linked from the observations | 2026-12-06 | 9 PNG images |
| UT1 − UTC | skyfield's bundled IERS table | IERS | with skyfield | – |

`data/manifest.csv` holds 23 CelesTrak rows and 91 Space-Track rows (one per TLE of the four
satellites of the second query, with URL and download time). The 28 ISS history TLEs are committed
in their own file, but their rows were dropped from the manifest during the de-duplication step;
their provenance is given in Table A.2. [Group: regenerate the ISS rows before submission, or keep
this note.]

## Appendix B – Contribution of each member

Names are to be completed by the group. Each member must be able to explain all of the code.

| Work package / task | Concrete contribution | Member(s) |
|---|---|---|
| Project management | research question, plan, schedule, Git workflow, integration of `run_all.py` | |
| WP1 – Data | CelesTrak download with cache, TLE parsing, `data/manifest.csv`, period sanity check, perigee–inclination figure; choice of the 23 satellites | |
| WP1/WP4 – Space-Track | account, secure credential handling (`.env`), `gp_history` queries, de-duplication of re-issued TLEs | |
| WP2 – Frames | GMST-82, UT1 − UTC, TEME → ECEF with ω⊕ × r, WGS-84 geodetic ↔ ECEF, ENU, Az/El/ρ/ρ̇, comparison with skyfield, histogram figure | |
| WP2 – Kepler | Newton solver for Kepler's equation, elements ↔ state, f–g propagator, RIC decomposition, J₂ RAAN check, Kepler vs SGP4 figure | |
| WP3 – Passes | coarse scan + Brent pass finder, TCA from ρ̇ = 0, max-El optimisation and the tolerance bug fix, comparison with `find_events`, 7-day schedule CSV, CLI | |
| WP3 – Figures and demo | Gantt chart, sky plot, ground tracks with visibility circles, Doppler curves, histograms; 1080p demo video | |
| WP4 – TLE age | propagation of old TLEs, pointing error from IU, timing and Doppler errors, usable-age table, manoeuvre detection, WP4 figures | |
| WP5 – SatNOGS data | rate-limited queries, station and candidate selection, waterfall download, offline cache | |
| WP5 – Analysis | tier-1 window comparison with horizon inference; waterfall reading, residual-Doppler fit, acceptance gates, systematic error | |
| Tests and reproducibility | 11 regression tests, offline mode, `outputs/FIGURES.md`, README | |
| Report | Chapters 1–7, figures, captions, references, proof-reading and number checking | |
| Presentation | slides, demo, rehearsal of the viva questions | |

## Appendix C – Code excerpts

[Group to insert short, commented excerpts, for example: `frames.teme_to_ecef` (equation (11)),
`kepler.solve_kepler` (equation (3)), `passes.PassFinder.refine` (Section 4.2) and
`wp5.fit_waterfall` (equation (24)).]
