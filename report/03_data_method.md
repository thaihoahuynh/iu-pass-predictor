# 3. Data and Methodology

All computations are carried out in UTC; tables also give Vietnam time (UTC+7). The ground station
is IU: φ = 10.877734° N, λ = 106.801854° E, h = 36 m, elevation mask ε = 10°. The prediction window
is 2026-12-07 00:00 → 2026-12-14 00:00 UTC. All raw data are committed to the repository so that
every result can be reproduced after the public sources have been updated.

## 3.1 Data sources

### 3.1.1 CelesTrak GP data (current TLEs, WP1–WP3)

Current TLEs were downloaded from the CelesTrak general-perturbations service [10],
`https://celestrak.org/NORAD/elements/gp.php?CATNR=<NORAD id>&FORMAT=tle`, one request per
satellite, on 2026-12-06 between 07:15 and 10:54 UTC (the two WP5 satellites were added later the
same day). CelesTrak refuses repeated downloads of unchanged data within two hours, so the code
keeps a cache (`data/raw/celestrak/<norad>.tle`) and a download log with the time of each request;
a second run makes no request at all. Every satellite in the final list had a TLE less than
1.1 day old at download time (Appendix A).

### 3.1.2 Space-Track `gp_history` (old TLEs, WP4)

CelesTrak serves only the latest TLE, but WP4 needs TLEs of known age. These were obtained from
Space-Track.org [11] (free account) through its REST API, class `gp_history`, format `3le`,
for the last ten days (`EPOCH/>now-10`). The later query was ordered by `GP_ID`, so that
re-issued element sets appear in the order of publication. Credentials are read from a local `.env` file that is excluded from the
repository; they never appear in code or logs. The data were obtained with two logins and two
queries on 2026-12-06 – one for the ISS at 07:16 UTC and one for the other four objects
(SONATE-2, VNREDSat-1, GPS BIIF-7, VINASAT-1) at 08:11 UTC – far below the API limits
(30 requests per minute, 300 per hour). Files are named
`<norad>_gp_history_10d_20261206.tle`, and a second run with an existing file makes no request.

**De-duplication.** Space-Track sometimes re-issues an element set with an epoch that differs from
the earlier one by about a millisecond and identical elements. Such records would appear as two
TLEs of the same age. We round epochs to the nearest second and, for equal (satellite, epoch),
keep the most recently published record (the last one in `GP_ID` order). This removed 10 of the
38 ISS records; the final history contains 28 (ISS), 9 (SONATE-2), 38 (VNREDSat-1), 9 (GPS BIIF-7)
and 35 (VINASAT-1) TLEs, 119 in total; a regression test checks that no duplicate epoch remains.

### 3.1.3 SatNOGS Network (observations and waterfalls, WP5)

SatNOGS is a global network of amateur ground stations operated by the Libre Space Foundation;
its Network API [12] (`https://network.satnogs.org/api/`) exposes the list of stations and, for each
observation, its scheduled start and end, the station coordinates, the TLE used for scheduling,
the transmitter frequency, the vetting status (`good`, `bad`, `failed`) and links to the recorded
audio and the **waterfall** image (a time–frequency spectrogram of the recording).

Anonymous clients are throttled to roughly 60 requests per hour; a first, naïve attempt on day 1
(one query per station and satellite) was blocked for about 50 minutes. We also found that the
filter `satellite__norad_cat_id` is silently ignored by the API (it returns all observations of
the station), whereas `norad_cat_id` works. The final data set was therefore built with a strict
budget:

- 1 request for the station list (4619 stations, of which 310 online; fetched 2026-12-06 07:17 UTC);
- 1 query per station for the three online stations nearest to IU, `status=good`, all satellites,
  at most 5 pages of 25 observations, at least 2 s between requests (11 requests, 09:49 UTC);
  satellites are counted locally;
- 9 waterfall images, which are static files on SatNOGS object storage rather than API calls.

All responses are cached in `data/raw/satnogs/`, and the pipeline can be forced to fail on any
cache miss (`--offline`, Section 4.3).

### 3.1.4 Other data

The UT1 − UTC values come from the IERS table bundled with skyfield [13], [15]. The coastlines on
the maps are the Natural Earth 1:110m data set (public domain) [20], used only as a background.

## 3.2 Satellite set

The satellite set was chosen to cover the four orbit classes, using the definitions VLEO: perigee
< 450 km; LEO: 450–2000 km; MEO: 2000–35 000 km; GEO: ≈ 35 786 km. NORAD identifiers were checked
against CelesTrak, and satellites without a recent TLE were discarded. Table 3.1 summarises the
set; the full table with epochs and provenance is in Appendix A.

**Table 3.1.** Satellite set (23 satellites; elements from the CelesTrak snapshot of 2026-12-06).

| Class | Satellites (NORAD) | Perigee (km) | i (°) | Period (min) |
|---|---|---|---|---|
| VLEO (6) | ISS 25544, CSS Tianhe 48274, LilacSat-2 40908, UWE-4 43880, SONATE-2 59112, KNACKSAT-2 67683 | 309–413 | 41.5–97.6 | 90.8–92.9 |
| LEO (7) | VNREDSat-1 39160, Meteor-M2 3 57166, Meteor-M2 4 59051, HST 20580, FUNcube-1 39444, Diwata-2B 43678, NOAA 15 25338 | 468–811 | 28.5–98.7 | 94.0–101.2 |
| MEO (5) | GPS BIIF-7 40105, GPS BIII-1 43873, Galileo GSAT0203 40544, GLONASS Cosmos 2544 44850, BeiDou-3 M2 43002 | 19 093–23 203 | 55.5–65.7 | 675.7–844.7 |
| GEO (5) | VINASAT-1 32767, VINASAT-2 38332, Himawari-9 41836, Thaicom 6 39500, GEO-KOMPSAT-2A 43823 | 35 777–35 784 | 0.01–0.08 | 1436.1 |

VNREDSat-1 (Vietnam's first Earth-observation satellite) and VINASAT-1/2 give the study a local
relevance. KNACKSAT-2 and NOAA 15 were added as "WP5 validation satellites" because they have the
largest numbers of good SatNOGS observations at the stations near IU (Section 5.5). For WP4 one
satellite per class was selected – ISS (VLEO), VNREDSat-1 (LEO), GPS BIIF-7 (MEO), VINASAT-1
(GEO) – plus SONATE-2 (335 km) as an example of very strong drag.

## 3.3 Processing pipeline

**Figure 3.1** [to be drawn from this description] shows the data flow. Boxes and arrows:

1. *Inputs (left column):* CelesTrak GP (current TLEs) → `data/raw/celestrak/`; Space-Track
   `gp_history` (10-day history) → `data/raw/spacetrack/`; SatNOGS Network API (stations,
   observations, waterfall PNGs) → `data/raw/satnogs/`; `config.yaml` (station, bands, satellite
   list, window).
2. *Data layer:* `fetch.py` (cache, de-duplication, manifest) → `data/manifest.csv`.
3. *Physics layer (centre):* SGP4 (`sgp4` package) → TEME state → `frames.py` (GMST, ω⊕ × r, WGS-84,
   ENU) → Az, El, ρ, ρ̇. In parallel, `kepler.py` (two-body f–g propagator) fed with the SGP4 state.
4. *Products (right column):* `passes.py` → 7-day schedule CSV + WP3 figures; `tle_age.py` →
   WP4 tables and figures; `wp5.py` → tier-1 and tier-2 tables and waterfall figures; `cli.py` →
   command-line predictor; `demo/animate_pass.py` → demo video.
5. *Validation arrows (dashed):* skyfield → compared with `frames.py` and `passes.py`; SatNOGS
   observations → compared with `passes.py` (tier 1) and with the predicted Doppler (tier 2).
6. *Orchestration:* `run_all.py` drives steps 2–4 offline and runs the tests.

## 3.4 Method by work package

### WP1 – TLE data

For each TLE we compute a = (μ/n²)^{1/3} from the mean motion (equation (1)), the period, and
perigee and apogee altitudes a(1 ∓ e) − R_E, and write them with the epoch, the age at download,
the URL and the download time into `data/manifest.csv`. The orbit class given in the configuration
is checked against the computed perigee and period. As a sanity check the periods of the ISS, the
GPS satellites and the GEO satellites must be within 2 % of 92, 718 and 1436 min.

### WP2 – Coordinate chain and two-body propagation

*Coordinate chain.* SGP4 positions and velocities (TEME) are converted with equations (10)–(13)
by our own code. The chain is validated against skyfield [13], an independent, widely used
implementation, for all 23 satellites at 600 epochs spread over 24 h (all elevations, including
below the horizon), once with UT1 − UTC from the IERS table and once with UT1 = UTC. We compare the
pointing direction with equation (14), the range and the range-rate.

*Two-body propagation.* For one satellite per class (ISS, VNREDSat-1, GPS BIIF-7, VINASAT-1), the
SGP4 state at the TLE epoch is propagated with equations (4)–(5) over 7 days, and the difference
with SGP4 is expressed in the radial / in-track / cross-track (RIC) frame of the SGP4 orbit. A
second run initialises the Kepler orbit directly from the TLE mean elements (converted with
equations (2)–(3)) to illustrate Section 2.2.3. We record the time at which the error first
exceeds 1 km and the error after 1 h, 1 day and 7 days. For the J₂ check, the osculating RAAN is
averaged over one orbit at t = 0 and t = 1 day for both SGP4 and Kepler and compared with
equation (6).

### WP3 – Pass schedule and Doppler

Passes above ε = 10° are found for all non-GEO satellites in the 7-day window by the algorithm of
Section 4.2. For each pass we record AOS, TCA and LOS (UTC and UTC+7), duration, maximum elevation,
azimuth at AOS/TCA/LOS, the extreme range-rates, and the extreme Doppler shift and maximum Doppler
rate at 437 MHz, 2.2 GHz and 8.2 GHz (equation (17)). Geostationary satellites never cross the
mask; they are reported once as "always visible" with their fixed look angles and residual
Doppler. The pass finder is validated against `skyfield.find_events` with the same TLEs, station
and mask, by matching every predicted pass to the nearest skyfield rise/culmination/set event.

### WP4 – Pointing error versus TLE age

For each WP4 satellite, the newest TLE in the history (epoch t_ref) serves as the reference. Every
older TLE, with age t_ref − t_epoch between 0.1 and 9.5 days, is propagated with SGP4 to the same
times in the window t_ref ± 12 h (step 30 s), the interval in which the reference is most
reliable. For each old TLE we compute

- the position difference in the RIC frame of the reference orbit and its maximum magnitude;
- the timing error Δt = Δs_in-track / v (equation (20));
- the pointing error seen from IU, equation (14), **only at times when the reference satellite is
  above 10°** (the relevant error for an operator), and its maximum;
- the error in the X-band Doppler, Δf = f₀ Δρ̇ / c, and the pointing loss at X band, equation (22).

The maximum pointing error is compared with HPBW/2 of each band (equation (23)). The usable TLE age
for a band is reported as "< A" where A is the age of the youngest old TLE that violates HPBW/2, or
"≥ A_max" if none does. The TLEs closest to 1, 3 and 7 days old are singled out as the "nominal"
ages. Because a manoeuvre makes every earlier TLE wrong independently of its age, we also flag
suspected manoeuvres as steps in the mean semi-major axis between consecutive TLEs: a step is
flagged when |Δa| > max(0.05 km, 8 × median |Δa|), the median representing the TLE-to-TLE noise and
the smooth drag trend.

### WP5 – Validation against SatNOGS

*Tier 1 – pass windows.* For each selected observation, our pass finder is run with the SatNOGS
station's coordinates and **the TLE stored in the observation**, and the predicted AOS, LOS,
maximum elevation and rise/set azimuths are compared with the observation's start/end time and
`max_altitude`. These SatNOGS values are themselves **predictions** of the SatNOGS scheduler, not
measurements, so tier 1 tests whether two independent predictors agree when fed with the same TLE.
The horizon used by the scheduler is not recorded in the metadata and may have changed since the
observation; it is inferred from our elevation at the observation's start and end.

*Tier 2 – waterfall measurement.* The measured quantity is in the waterfall. SatNOGS clients tune
out the Doppler shift predicted from the observation TLE while recording, so a satellite whose
TLE is perfect appears as a straight vertical line, and the visible curvature is the residual

$$r(t) = c_0 + f_{D}(t + \Delta t) - f_{D}(t), \tag{24}$$

where f_D is the Doppler predicted with the observation TLE (equation (17)), c₀ a constant
transmitter/receiver frequency offset, and Δt the along-track time offset of the true satellite
with respect to its TLE. The waterfall PNG is converted back to data: the plot box is found from
its frame, the frequency axis is calibrated from the tick marks (every 10 kHz, centred on 0), the
time axis from the seconds ticks (and, for client version ≥ 2, from the UTC axis that gives the
absolute time), and the viridis colour map is inverted to relative power. A matched filter over
(Δt, c₀) locates the trace, the strongest pixel within ±3.5 frequency bins of the model curve is
taken in each row, and (Δt, c₀) are refined by robust least squares. The measured TCA is
TCA_TLE − Δt and the in-track error is v Δt. A fit is accepted only if (i) its rms residual is
below 1.5 frequency bins, (ii) the trace covers both sides of TCA, (iii) at least 20 points lie
within ±60 s of TCA, where the residual is most sensitive to Δt, and (iv) the modulation is not of
FM type (FM, FSK, SSTV), for which the strongest spectral component moves with the modulation.
Waterfalls without a UTC axis (client 1.x) require the assumption that recording started at the
scheduled time; this adds a systematic uncertainty of ±2 s, reported separately.
