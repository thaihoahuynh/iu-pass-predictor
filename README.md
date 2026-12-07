# Pass Prediction Ground Tracks and Doppler for an IU Ground Station

PH035IU – Project 1. Research question: *can a low-cost ground station at IU (VNU-HCM) track
satellites in UHF, S and X band from public TLEs, and how old can a TLE be before the pointing
error exceeds the antenna beamwidth?* Plan and methodology: [PROJECT1_PLAN.md](PROJECT1_PLAN.md).

Station: φ = 10.877734° N, λ = 106.801854° E, h = 36 m, mask 10°. All computations in UTC;
tables also give Vietnam time (UTC+7).

## Install and reproduce

```powershell
python -m venv .venv
.venv\Scripts\python -m pip install -r requirements.txt pytest
.venv\Scripts\python run_all.py --tests --offline
```

`run_all.py` rebuilds every figure and table from the committed data in `data/raw/`
(no network access; ~12 min, of which ~10 min is rendering the 1080p demo video). With `--offline` any
cache miss is an error instead of a download. New data are fetched only by explicit commands:

| Command | What it does |
|---|---|
| `python -m iupass.fetch celestrak [--refresh]` | CelesTrak TLE snapshot → `data/raw/celestrak/`, `data/manifest.csv` (cached; `--refresh` only re-downloads files older than 2 h) |
| `python -m iupass.fetch spacetrack` | Space-Track `gp_history` (10 days) for `tle_age.satellites` – **one** login + **one** query; credentials from `.env` (`SPACETRACK_USER`, `SPACETRACK_PASS`, never committed) |
| `python -m iupass.fetch dedupe` | remove re-issued duplicate epochs from cached Space-Track files and the manifest |
| `python -m iupass.satnogs stations` / `candidates` / `select` | nearest online SatNOGS stations; `good` observations of the 3 nearest (one query per station, ≤ 5 pages, ≥ 2 s apart, counted per NORAD locally); newest 15 observations of the top-2 satellites + waterfalls of the 3 highest passes each, plus the 3 highest client-2.x (UTC-axis) passes of configured satellites with a near-continuous signal. All cached in `data/raw/satnogs/`; `--offline` forbids any request |
| `python -m iupass predict --norad 25544 --days 7` | pass table (AOS/TCA/LOS in UTC+7, max El, Doppler UHF/S/X) for any satellite |

## Repository layout

```
config.yaml          station, bands, satellite list (23: 6 VLEO, 7 LEO, 5 MEO, 5 GEO), time window, WP4 set
iupass/fetch.py      CelesTrak / Space-Track download with cache, manifest, de-duplication
iupass/frames.py     TEME→ECEF (GMST-82, ω×r), WGS-84, ENU, Az/El/range/range-rate  (own code)
iupass/kepler.py     two-body propagator (Kepler eq. by Newton, f-g functions), RIC errors, J2 rates  (own code)
iupass/passes.py     pass finder: coarse scan + Brent, TCA from ρ̇ = 0, max-El, Doppler  (own code)
iupass/tle_age.py    WP4: errors of old TLEs vs the newest one, manoeuvre detection
iupass/satnogs.py    WP5: SatNOGS Network API (stations, observations, waterfall download)
iupass/wp5.py        WP5: tier 1 (pass windows) and tier 2 (waterfall residual-Doppler fit)
iupass/plots.py      figures; iupass/cli.py  command-line predictor
tests/test_core.py   frames vs skyfield, passes vs find_events, GEO Doppler, periods, Kepler, de-dup,
                     waterfall axis calibration, SatNOGS offline guard
demo/animate_pass.py demo animation: 1080p, 24 fps, 75 s MP4 (system ffmpeg or imageio-ffmpeg; GIF fallback)
```

## Figures and tables ← script

| Output | Script | Report section |
|---|---|---|
| `outputs/figures/wp1_perigee_vs_inclination.png`, `data/manifest.csv` | `iupass.plots` / `iupass.fetch` | 3.1, App. A |
| `outputs/figures/frames_vs_skyfield_hist.png`, `outputs/tables/frames_vs_skyfield.csv` | `iupass.frames` | 5.1 |
| `outputs/figures/kepler_vs_sgp4_ric.png`, `outputs/tables/kepler_vs_sgp4.csv` | `iupass.kepler` | 5.2 |
| `outputs/pass_schedule_7d.csv` (the tool's product) | `iupass.passes` | 5.3 |
| `outputs/figures/wp3_pass_gantt_7d.png`, `wp3_skyplot.png`, `wp3_ground_track.png`, `wp3_doppler_curves.png`, `wp3_pass_histograms.png` | `iupass.passes` → `iupass.plots` | 5.3 |
| `outputs/tables/passes_vs_skyfield*.csv` | `iupass.passes` | 5.3 |
| `outputs/figures/wp4_pointing_error_vs_tle_age.png`, `wp4_ric_iss.png`, `outputs/tables/tle_age_*.csv` | `iupass.tle_age` | 5.4 |
| `outputs/tables/satnogs_candidates.csv` | `iupass.satnogs candidates` | 3.1, 5.5 |
| `outputs/figures/wp5_tier1_scatter.png`, `outputs/tables/wp5_tier1_windows.csv` | `iupass.wp5` | 5.5 |
| `outputs/figures/wp5_waterfall_<obs id>.png`, `outputs/tables/wp5_tier2_waterfall_fits.csv` | `iupass.wp5` | 5.5 |
| `outputs/figures/demo_pass.mp4` | `demo/animate_pass.py` | demo |
| `outputs/FIGURES.md` – captions, "what to notice" and key numbers for every figure/table | (hand-written from the outputs) | all |

## Main results (snapshot 2026-12-06, window 2026-12-07 → 12-14 UTC)

* **Coordinate chain vs skyfield** (23 satellites × 600 epochs): max difference 4·10⁻⁷ ° and
  4 mm in range when UT1−UTC is taken from IERS; 0.0056 ° / 39 m when UT1 = UTC is assumed.
* **Kepler vs SGP4** (initialised from the SGP4 state): 1 km exceeded after 7 min (ISS),
  8 min (VNREDSat-1), 1.8 h (GPS), 4.4 h (VINASAT-1). Initialising from TLE *mean* elements is
  already 6–15 km off at t = 0. ΔRAAN after 1 day: SGP4 −4.956°, J2 formula −4.954° (ISS).
* **Pass schedule**: 295 rows (290 passes + 5 GEO "always visible"). AOS/LOS agree with
  `skyfield.find_events` to ≤ 0.36 s (mean 0.07 s), max-El to ≤ 0.0033°; at our AOS skyfield's own
  altitude is 10.00000° vs 10.001° at its AOS, so the residual is skyfield's search tolerance.
  ISS Doppler ±10 kHz (UHF), ±50 kHz (S), ±187 kHz (X); X-band Doppler rate up to 3.4 kHz/s.
  VINASAT-1: Az 111.8°, El 58.2°, residual X-band Doppler ≤ 12 Hz.
* **TLE age (WP4)**, HPBW/2 = 17.5° (UHF Yagi), 1.99° (S, 2.4 m), 0.53° (X, 2.4 m):
  GPS and VINASAT-1 stay < 0.05° even with 9-day TLEs; ISS breaks X band at ≈ 4 days;
  SONATE-2 (335 km, strong drag) breaks X band within 0.5 day; VNREDSat-1 was manoeuvred
  (3 orbit-raising steps, 30 Nov – 3 Dec) and every pre-manoeuvre TLE is off by ~450 km / 25°.
  *TLE age alone does not bound the error – manoeuvres do.*

* **SatNOGS (WP5)**. Nearest online stations: Mahanakorn (Bangkok, 726 km, ID 3068), INSTED
  (Bangkok, 758 km, ID 5024), HS0ZQS (762 km, ID 4789). Most `good` observations among the 5 newest
  pages: KNACKSAT-2 (67683, 31 at INSTED, 2026) and NOAA 15 (25338, 19 at Mahanakorn, 2024–25).
  *Tier 1* (33 observations incl. 3 ISS, SatNOGS station coordinates + the TLE stored in each observation):
  AOS/LOS agree with the SatNOGS window to a median 0.5 s (NOAA 15 ≤ 1 s; KNACKSAT-2 ≤ 11 s),
  max El to ≤ 0.5°. The scheduler's horizon is not in the metadata and changed over time
  (Mahanakorn: 10° in 2024, 0° in 2025, 10° now); it is inferred from our elevation at the window
  edges. **SatNOGS start/end/max-El are predictions**, so tier 1 only shows that two predictors
  agree. *Tier 2* (the measurement): the client removes the TLE Doppler while recording, so the
  waterfall shows the residual `c0 + f_D(t+Δt) − f_D(t)`; fitting Δt to the extracted trace gives
  for NOAA 15 (137.62 MHz) Δt = +0.21 ± 0.43 s and +0.09 ± 0.57 s, i.e. measured TCA = TLE TCA
  within 1 s and an in-track error of +1.6 ± 3.2 (stat.) ± 14.9 (syst.) km / +0.7 ± 4.3 ± 14.9 km
  for 8–11 h old TLEs,
  consistent with WP4. KNACKSAT-2 (9k6 FSK bursts) leaves no continuous trace; the strong trace in
  obs 15490258 is rejected (rms 189 Hz, shape not an along-track shift – probably another object).
  Both WP5 satellites were added to `config.yaml` (comment "WP5 validation satellite") and are in
  the 7-day schedule.
  *UTC-axis check (no assumption on the recording start):* among the cached good observations of
  the 3 Bangkok stations (Mahanakorn's newest 125 cover 2024-03 → 2026-10, INSTED's 2026-10 → 12),
  there is **no METEOR-M2 3/4 pass** (INSTED is UHF-only, Mahanakorn has none) and the only
  client-2.x observations of a configured satellite with a near-continuous signal are 7 ISS SSTV
  passes (Robot-36, 437.55 MHz, Oct 2026). The 3 highest were downloaded (3 requests) and **none is
  usable**: SSTV is FM, so the strongest spectral component moves with the picture tones
  (1.2–2.3 kHz) rather than only with Doppler, and the signal comes in ~30 s image bursts with
  little or no data within ±60 s of TCA. The formal fits (Δt = −6.9 s and −9.8 s, i.e. −53/−75 km
  for a 12–36 h ISS TLE) are therefore rejected. **So no tier-2 result free of the start-time
  assumption exists in this data set**; the NOAA 15 results carry a ±2 s systematic (±14.9 km,
  column `sys_in_track_km`). Note that the UTC axes show recording lags of 1.5–2 s on KNACKSAT-2
  and 4.2–5.7 s on the ISS passes at INSTED, so ±2 s may be optimistic for other stations.

## Data sources and limitations

CelesTrak GP API, Space-Track `gp_history`, SatNOGS Network API, Natural Earth 1:110m coastline
(public domain, map background only). Provenance (URL, download time, TLE epoch) is in
`data/manifest.csv`. Polar motion is neglected; the newest TLE is used as "truth" in WP4 (itself
~1 km uncertain); atmospheric refraction is ignored.

**SatNOGS (WP5)**: the API throttles anonymous clients (~60 requests/hour), so only 3 stations ×
≤ 5 pages were queried (snapshot 2026-12-06; counts are capped at 125 per station, see `capped`).
Waterfall axes are calibrated from the PNG tick marks and the viridis colours are inverted to
relative power, so resolution is one pixel (~96 Hz × 0.36 s UHF, ~107 Hz × 0.4 s VHF).
Client 2.x waterfalls carry a UTC axis, which shows the recording starts 1.5–2 s after the
scheduled start; the NOAA 15 waterfalls (client 1.8) have no UTC axis and are assumed to start
at the scheduled time, so their Δt has an extra systematic uncertainty of up to ~2 s (≈ 15 km).
