# 4. Implementation

## 4.1 Repository architecture

The software is a small Python package, `iupass`, plus a driver script, a demo and a test file
(about 2600 lines in total). It runs on Python 3.14 with `sgp4` 2.27 (SGP4 propagation), `numpy`,
`scipy` (root finding and optimisation), `pandas`, `matplotlib`, `requests`, `pyyaml` and
`python-dotenv`; `skyfield` [13] is used **only** as an independent reference in validation and to
read the IERS UT1 − UTC table, never inside the prediction chain. `imageio-ffmpeg` is optional and
used only to encode the demo video.

**Table 4.1.** Modules and their role.

| File | Lines | Role | WP |
|---|---|---|---|
| `config.yaml` | – | station, bands, satellite list, time window, coarse steps, WP4 settings | all |
| `iupass/config.py` | 22 | loads the configuration, physical constants, output paths | all |
| `iupass/fetch.py` | 424 | CelesTrak and Space-Track downloads with cache, TLE parsing, de-duplication, manifest, period check, offline guard | WP1, WP4 |
| `iupass/frames.py` | 238 | GMST-82, UT1 − UTC, TEME → ECEF (with ω⊕ × r), WGS-84, ENU, Az/El/ρ/ρ̇, Doppler, angle between directions | WP2 |
| `iupass/kepler.py` | 208 | Kepler's equation, elements ↔ state, f–g propagator, RIC errors, J₂ rates, Kepler vs SGP4 study | WP2 |
| `iupass/passes.py` | 209 | pass finder, 7-day schedule, comparison with `skyfield.find_events` | WP3 |
| `iupass/plots.py` | 220 | WP1 and WP3 figures (Gantt, sky plot, ground track, Doppler, histograms) | WP1, WP3 |
| `iupass/tle_age.py` | 233 | TLE-age study, manoeuvre detection, usable-age table, WP4 figures | WP4 |
| `iupass/satnogs.py` | 260 | SatNOGS stations, candidate counts, observation selection, waterfall download, request budget | WP5 |
| `iupass/wp5.py` | 373 | tier-1 windows, waterfall reading and Doppler fit, tier-2 figures | WP5 |
| `iupass/cli.py` | 79 | command-line predictor `python -m iupass predict` | WP3 |
| `run_all.py` | 43 | regenerates every output, optionally offline, optionally runs the tests | all |
| `demo/animate_pass.py` | 145 | 1080p video of one ISS pass (map, sky plot, Doppler) | demo |
| `tests/test_core.py` | 123 | 11 regression tests | all |

The design separates three layers (Figure 3.1): *data* (`fetch`, `satnogs`), which is the only
code allowed to touch the network; *physics* (`frames`, `kepler`), pure functions on numpy arrays
with no I/O; and *products* (`passes`, `tle_age`, `wp5`, `plots`, `cli`), which combine the two and
write tables to `outputs/tables/` and figures to `outputs/figures/`. All functions in `frames` are
vectorised over time, so a whole 7-day scan of one satellite is a single call. Satellite lists,
frequencies, the mask and the time window live only in `config.yaml`, so that changing the station
or adding a satellite requires no code change.

## 4.2 Pass-finding algorithm

For each satellite the function f(t) = El(t) − ε is examined over the 7-day window (Section 3.4).

1. **Coarse scan.** f is evaluated on a regular grid with step 30 s for VLEO and LEO and 120 s for
   MEO. A LEO pass above 10° lasts several minutes (Section 5.3), so a 30 s step cannot jump over
   a whole pass; only a pass shorter than the step could be missed, which does not occur above a
   10° mask for our satellites. The validation against skyfield (Section 5.3) confirms that no
   pass is missed.
2. **AOS and LOS.** Every sign change of f between consecutive samples brackets a root, which is
   refined with Brent's method (`scipy.optimize.brentq`, tolerance 1 ms). A pass that is already
   in progress at the start, or still in progress at the end of the window, is marked as
   *truncated*.
3. **TCA.** Inside the pass the range-rate is sampled every second (every 10 s for passes longer
   than 6 h); the sign change of ρ̇ from negative to positive is refined with Brent's method. This
   root is the time of closest approach and the moment where the Doppler shift crosses zero.
4. **Maximum elevation.** The densely sampled maximum is refined by bounded one-dimensional
   minimisation of −El(t) on the interval between its two neighbouring samples.
5. **Doppler.** The extreme shifts f_D and the maximum Doppler rate |ḟ_D| are computed from the
   dense samples with equation (17) for each band.
6. **GEO.** If El stays above the mask for the whole window, the satellite is reported once as
   "always visible" with its mean look angles.

**A bug worth reporting: the tolerance of `minimize_scalar`.** In the first version, step 4 called
`minimize_scalar(..., bounds=(lo, hi), method="bounded", options={"xatol": 1e-4})` directly on
UNIX time. The comparison with skyfield then showed maximum-elevation times that were off by up to
about half a minute, although AOS and LOS agreed to milliseconds. The cause is that SciPy's bounded
method stops when the interval is smaller than `xatol` **plus a relative term** √ε_mach·|x|; with
x ≈ 1.8·10⁹ s (a 2026 UNIX time) the relative term is 1.5·10⁻⁸ × 1.8·10⁹ ≈ 27 s, so the requested
0.1 ms tolerance was silently replaced by 27 s. The fix optimises the *offset* x − lo, which lies
between 0 and a few seconds, so the relative term vanishes:

```python
res = minimize_scalar(lambda x: -self.f_el(lo + x), bounds=(0.0, hi - lo),
                      method="bounded", options={"xatol": 1e-4})
t_max = lo + res.x
```

After the fix the largest difference with skyfield in the time of maximum elevation is 0.109 s
(Section 5.3). The lesson is general: any optimiser or root finder with a relative tolerance must be
fed a well-scaled variable, not an absolute epoch.

## 4.3 Running the code

All commands are run from the repository root in the virtual environment.

```text
python -m venv .venv
.venv\Scripts\python -m pip install -r requirements.txt     (Windows; bin/python elsewhere)
.venv\Scripts\python run_all.py --tests --offline
```

`run_all.py` executes, in order: the WP1 manifest, summary and figure; the WP2 frame comparison and
the Kepler study; the WP3 schedule, the skyfield comparison and the figures; the WP4 TLE-age study;
the WP5 candidate selection and tier-1/tier-2 analysis; the demo video; and finally the tests. On
the development laptop the full run takes about 12 minutes (699 s), most of it in the demo
rendering and the skyfield comparisons.

The flag `--offline` sets the environment variable `IUPASS_OFFLINE=1`. In this mode every
function that would access the network (CelesTrak, Space-Track, SatNOGS API, waterfall download,
coastline download) raises an error instead, so a successful offline run **proves** that every
output is reproducible from the files committed to the repository. Without the flag, missing files
are downloaded once and cached; existing files are never downloaded again, which respects
CelesTrak's two-hour rule and the SatNOGS rate limit.

The operational tool for the station is the command-line predictor:

```text
python -m iupass predict --norad 25544 --days 7 [--start 2026-12-07T00:00:00Z] [--mask 10] [--csv out.csv]
```

It prints, for each pass, AOS/TCA/LOS in UTC and in Vietnam time, the maximum elevation, the
azimuths and the Doppler range in the three bands; the full 23-satellite schedule is
`outputs/pass_schedule_7d.csv`. The file `outputs/FIGURES.md` lists every figure and table with the
script that produces it.

## 4.4 Tests

The test suite (`pytest tests/`) contains 11 tests, chosen to guard the results that the report
relies on rather than to maximise coverage:

| Test | What it checks |
|---|---|
| `test_frames_match_skyfield` (×4: ISS, VNREDSat-1, GPS BIIF-7, VINASAT-1) | over 24 h with IERS UT1 − UTC: Az/El agree with skyfield to < 10⁻⁵°, range to < 1 m, range-rate to < 1 mm s⁻¹ |
| `test_geodetic_roundtrip` | geodetic → ECEF → geodetic returns the IU coordinates to 10⁻⁹° and 1 mm |
| `test_geo_doppler_near_zero_and_omega_cross_r_matters` | VINASAT-1: |ρ̇| < 10 m s⁻¹, El between 50° and 65°, Az between 100° and 125°; omitting ω⊕ × r gives a false range-rate > 0.1 km s⁻¹ and > 20 times the true one (Section 2.5) |
| `test_periods_in_manifest` | ISS, GPS and GEO periods are within 2 % of 92, 718 and 1436 min |
| `test_passes_match_find_events` | two days of ISS passes: same number of passes as skyfield, AOS/LOS within 2 s, every pass shorter than 8 min |
| `test_kepler_equation_and_closed_orbit` | Kepler's equation residual < 10⁻¹² rad for e = 0, 0.1, 0.7; a two-body orbit returns to its start within 1 m after one period |
| `test_spacetrack_history_has_no_duplicate_epochs` | no duplicate epoch remains in any Space-Track file |
| `test_satnogs_waterfall_axes_and_offline_guard` | the frequency axis of a cached client-2.x waterfall is calibrated to ±28.6 kHz within 300 Hz and its recording lag is 0–3 s; the offline guard raises on an API call |

All 11 tests pass in the final offline run (Section 4.3).

## 4.5 Demo video

`demo/animate_pass.py` renders the ISS pass of 2026-12-11 (maximum elevation 86°) as a
1920 × 1080, 24 fps, 75 s H.264 video (1800 frames, 1.3 MB, 0.42 s of pass time per frame) with three
synchronised panels: the ground track and visibility circle on a map, the sky plot, and the
Doppler curves in the three bands. Drawing the coastline as a single `LineCollection` instead of
thousands of separate lines reduced the rendering time from about 0.5 s to 0.11 s per frame.
