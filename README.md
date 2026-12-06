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
.venv\Scripts\python run_all.py --tests
```

`run_all.py` rebuilds every figure and table from the committed data in `data/raw/`
(no network access; ~1.5 min). New data are fetched only by explicit commands:

| Command | What it does |
|---|---|
| `python -m iupass.fetch celestrak [--refresh]` | CelesTrak TLE snapshot → `data/raw/celestrak/`, `data/manifest.csv` (cached; `--refresh` only re-downloads files older than 2 h) |
| `python -m iupass.fetch spacetrack` | Space-Track `gp_history` (10 days) for `tle_age.satellites` – **one** login + **one** query; credentials from `.env` (`SPACETRACK_USER`, `SPACETRACK_PASS`, never committed) |
| `python -m iupass.fetch dedupe` | remove re-issued duplicate epochs from cached Space-Track files and the manifest |
| `python -m iupass.satnogs stations` / `candidates` | nearest online SatNOGS stations / count of `good` observations (responses cached in `data/raw/satnogs/`) |
| `python -m iupass predict --norad 25544 --days 7` | pass table (AOS/TCA/LOS in UTC+7, max El, Doppler UHF/S/X) for any satellite |

## Repository layout

```
config.yaml          station, bands, satellite list (21: 5 VLEO, 6 LEO, 5 MEO, 5 GEO), time window, WP4 set
iupass/fetch.py      CelesTrak / Space-Track download with cache, manifest, de-duplication
iupass/frames.py     TEME→ECEF (GMST-82, ω×r), WGS-84, ENU, Az/El/range/range-rate  (own code)
iupass/kepler.py     two-body propagator (Kepler eq. by Newton, f-g functions), RIC errors, J2 rates  (own code)
iupass/passes.py     pass finder: coarse scan + Brent, TCA from ρ̇ = 0, max-El, Doppler  (own code)
iupass/tle_age.py    WP4: errors of old TLEs vs the newest one, manoeuvre detection
iupass/satnogs.py    WP5: SatNOGS Network API (stations, observations)
iupass/plots.py      figures; iupass/cli.py  command-line predictor
tests/test_core.py   frames vs skyfield, passes vs find_events, GEO Doppler, periods, Kepler, de-dup
demo/animate_pass.py demo animation (MP4 with ffmpeg, otherwise GIF)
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
| `outputs/tables/satnogs_candidates.csv` | `iupass.satnogs candidates` | 5.5 (pending, see below) |
| `outputs/figures/demo_pass.gif` | `demo/animate_pass.py` | demo |

## Main results (snapshot 2026-12-06, window 2026-12-07 → 12-14 UTC)

* **Coordinate chain vs skyfield** (21 satellites × 600 epochs): max difference 4·10⁻⁷ ° and
  4 mm in range when UT1−UTC is taken from IERS; 0.0056 ° / 39 m when UT1 = UTC is assumed.
* **Kepler vs SGP4** (initialised from the SGP4 state): 1 km exceeded after 7 min (ISS),
  8 min (VNREDSat-1), 1.8 h (GPS), 4.4 h (VINASAT-1). Initialising from TLE *mean* elements is
  already 6–15 km off at t = 0. ΔRAAN after 1 day: SGP4 −4.956°, J2 formula −4.954° (ISS).
* **Pass schedule**: 259 rows (254 passes + 5 GEO "always visible"). AOS/LOS agree with
  `skyfield.find_events` to ≤ 0.36 s (mean 0.07 s), max-El to ≤ 0.0033°; at our AOS skyfield's own
  altitude is 10.00000° vs 10.001° at its AOS, so the residual is skyfield's search tolerance.
  ISS Doppler ±10 kHz (UHF), ±50 kHz (S), ±187 kHz (X); X-band Doppler rate up to 3.4 kHz/s.
  VINASAT-1: Az 111.8°, El 58.2°, residual X-band Doppler ≤ 12 Hz.
* **TLE age (WP4)**, HPBW/2 = 17.5° (UHF Yagi), 1.99° (S, 2.4 m), 0.53° (X, 2.4 m):
  GPS and VINASAT-1 stay < 0.05° even with 9-day TLEs; ISS breaks X band at ≈ 4 days;
  SONATE-2 (335 km, strong drag) breaks X band within 0.5 day; VNREDSat-1 was manoeuvred
  (3 orbit-raising steps, 30 Nov – 3 Dec) and every pre-manoeuvre TLE is off by ~450 km / 25°.
  *TLE age alone does not bound the error – manoeuvres do.*

## Data sources and limitations

CelesTrak GP API, Space-Track `gp_history`, SatNOGS Network API, Natural Earth 1:110m coastline
(public domain, map background only). Provenance (URL, download time, TLE epoch) is in
`data/manifest.csv`. Polar motion is neglected; the newest TLE is used as "truth" in WP4 (itself
~1 km uncertain); atmospheric refraction is ignored.

**SatNOGS (WP5)**: the API throttles anonymous clients (~60 requests/hour). The observation
filter is `norad_cat_id`; `satellite__norad_cat_id` is silently ignored by the API. The
candidate table has not been produced yet and will be added once the API is queried again.
