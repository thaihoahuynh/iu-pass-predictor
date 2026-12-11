# 5. Results and Validation

All numbers in this chapter are taken from the tables in `outputs/tables/` and from
`outputs/pass_schedule_7d.csv`, produced by the final offline run of `run_all.py` (Section 4.3).
Times are UTC unless stated otherwise.

## 5.0 The satellite set (WP1)

The TLE snapshot of 2026-12-06 contains 23 satellites: 6 VLEO (perigee 309–413 km), 7 LEO
(468–811 km), 5 MEO (19 093–23 241 km) and 5 GEO. Every TLE was less than 1.1 day old at download.
The periods computed from the mean motion pass the sanity check of Section 3.4: 92.92 min for the
ISS, 717.96 min for both GPS satellites (exactly half a sidereal day) and 1436.1 min for all
geostationary satellites.

[Figure 5.1: wp1_perigee_vs_inclination.png]

**Figure 5.1.** Perigee altitude (logarithmic) versus inclination of the 23 satellites, coloured by
orbit class. *What to notice:* the four classes are separated by more than an order of magnitude
in altitude, and the LEO/VLEO group splits into sun-synchronous orbits near 98° and
low-inclination orbits (HST 28.5°, CSS 41.5°, ISS and KNACKSAT-2 51.6°), which determines which
passes IU sees.

## 5.1 Coordinate chain versus skyfield (WP2)

Our TEME → ECEF → ENU chain was compared with skyfield for all 23 satellites at 600 epochs over
24 h. Table 5.1 gives the largest differences over all satellites and epochs.

**Table 5.1.** Largest difference between our chain and skyfield (23 satellites × 600 epochs).

| Configuration | Direction | Range | Range-rate |
|---|---|---|---|
| UT1 − UTC from the IERS table | 3.8·10⁻⁷° | 4.2 mm | 0.045 mm s⁻¹ |
| UT1 = UTC (ΔUT1 neglected) | 0.0056° | 39 m | 0.45 m s⁻¹ |

[Figure 5.2: frames_vs_skyfield_hist.png]

**Figure 5.2.** Distribution over the 23 satellites of the largest difference with skyfield in
pointing direction (left, log scale), range (centre) and range-rate (right), with UT1 − UTC from the
IERS table (blue) and with UT1 = UTC (orange).
*What to notice:* with ΔUT1 the two implementations agree to numerical precision; without it the
differences grow by four orders of magnitude, to tens of metres, and become the dominant error of
the chain.

With the IERS correction, the two independent implementations agree to 3.8·10⁻⁷° in direction and
4.2 mm in range, i.e. at the level of floating-point rounding over 36 000 km. This means that our
GMST-82 rotation, the ω⊕ × r velocity term, the WGS-84 station position and the ENU rotation are
all implemented correctly. Skyfield also neglects polar motion unless it is explicitly loaded, so
this comparison does not test polar motion; its effect, about 10 m at the surface (Section 2.3.2),
is far below every other error in this study.

With UT1 = UTC the maximum difference is 39 m in range and 0.0056° in direction. During the window
UT1 − UTC was +0.084 s, and the station moves by ω⊕ R_E cos φ × 0.084 s ≈ 38 m in that time
(Section 2.3.2), which explains the range difference exactly. For pointing, 0.0056° is a hundred
times smaller than the X-band HPBW/2 (0.53°), so ΔUT1 is irrelevant for antenna pointing, but it is
the largest error of the chain and it would matter for precise ranging.

The GEO sanity check of the plan is also met: VINASAT-1 is seen from IU at Az 111.8°, El 58.2°
(Section 5.3.4), in agreement with the hand calculation of Lecture 3 (Az ≈ 112°, El ≈ 58°).

## 5.2 Two-body (Kepler) propagation versus SGP4 (WP2)

### 5.2.1 Growth of the error

The SGP4 state at the TLE epoch was propagated with the two-body f–g propagator for 7 days and
compared with SGP4 (Section 3.4). Table 5.2 summarises the result.

**Table 5.2.** Position difference |r_Kepler − r_SGP4| for one satellite per orbit class.

| Satellite (class) | Time to exceed 1 km | after 1 h | after 1 day | after 7 days | Error at t = 0 if started from TLE mean elements |
|---|---|---|---|---|---|
| ISS (VLEO) | 7 min | 53.7 km | 1121 km | 7376 km | 11.75 km |
| VNREDSat-1 (LEO) | 8 min | 25.1 km | 468 km | 3246 km | 15.1 km |
| GPS BIIF-7 (MEO) | 1.8 h | 0.33 km | 34.7 km | 233 km | 5.6 km |
| VINASAT-1 (GEO) | 4.4 h | 0.18 km | 15.3 km | 83 km | 14.6 km |

[Figure 5.3: kepler_vs_sgp4_ric.png]

**Figure 5.3.** Difference between the two-body propagator and SGP4 over 7 days in the radial,
in-track and cross-track components, for the ISS, VNREDSat-1, GPS BIIF-7 and VINASAT-1 (log scale);
the Kepler orbit starts from the SGP4 state at epoch. Grey dashed: total error when Kepler is
(wrongly) started from the TLE mean elements; dotted magenta: 1 km.
*What to notice:* in LEO the error passes 1 km within minutes and is dominated by the in-track and
cross-track components, whereas in MEO and GEO it takes hours; the radial component stays the
smallest in every case.

For LEO and VLEO the two-body model is useless for operations after a few minutes: it exceeds 1 km
after 7–8 min and reaches hundreds to thousands of kilometres after a day. The dominant components
are in-track and cross-track. The cross-track error is the signature of the J₂ nodal regression
(the real orbital plane rotates while the Kepler plane stays fixed); the in-track error comes from
the J₂ secular change of the mean motion and the drift of the argument of latitude (equation (7)),
and for the ISS also from drag. In MEO and GEO J₂ is weaker by the factor (R_E/p)², so the error
grows much more slowly, and the remaining 15 km per day for VINASAT-1 are mostly due to luni-solar
perturbations, which are included in SDP4 but not in the two-body model.

### 5.2.2 Mean versus osculating elements

The last column of Table 5.2 shows what happens if the TLE mean elements are fed directly into the
two-body propagator: the two orbits already differ by 5.6–15.1 km at t = 0. This is the
short-periodic J₂ correction (and, for GEO, the luni-solar terms) that SGP4 adds to the mean
elements (Section 2.2.3). It confirms the theoretical point that TLE elements are not osculating
elements and that the fair comparison must start from the SGP4 state vector.

### 5.2.3 Quantitative check of the J₂ nodal rate

The change of the right ascension of the ascending node over one day, as propagated by SGP4, is
compared with the J₂ formula, equation (6), in Table 5.3. The two-body propagator has ΔΩ = 0 by
construction.

**Table 5.3.** Change of RAAN after 1 day: SGP4 versus equation (6).

| Satellite | SGP4 (°) | J₂ formula (°) | Difference |
|---|---|---|---|
| ISS | −4.9555 | −4.9541 | 0.03 % |
| VNREDSat-1 | +0.9583 | +0.9599 | 0.17 % |
| GPS BIIF-7 | −0.0384 | −0.0383 | 0.3 % |
| VINASAT-1 | (not meaningful) | −0.013 | – |

The agreement for the ISS, VNREDSat-1 and GPS is within a few tenths of a percent; the remaining
difference is due to higher zonal harmonics and drag, which SGP4 includes. For VNREDSat-1 the
positive rate of +0.96° per day is the designed sun-synchronous precession (the Sun moves by
+0.986° per day). For VINASAT-1, with i = 0.02°, the node is geometrically ill-defined and the
osculating RAAN jumps by large amounts, so the comparison is not meaningful. For the ISS the
apsidal rate from equation (7) is +3.70° per day. This result is the quantitative link between the
code and the theory of Lecture 2: the error of the Kepler model in Figure 5.3 is explained, in
size and direction, by the J₂ secular rates.

## 5.3 Seven-day pass schedule and Doppler (WP3)

### 5.3.1 The schedule

The schedule for 2026-12-07 → 2026-12-14 contains 295 rows: 290 passes of the 18 non-geostationary
satellites and 5 "always visible" rows for the geostationary satellites. Table 5.4 summarises them
by class.

**Table 5.4.** Passes above 10° at IU in 7 days.

| Class | Passes | Median duration (max) | Median max El |
|---|---|---|---|
| VLEO | 95 | 5.1 min (6.7 min) | 30.6° |
| LEO | 148 | 7.3 min (10.7 min) | 31.1° |
| MEO | 47 | 327 min (686 min) | 49.2° |
| GEO | 5 satellites | always visible | 48.9°–62.0° |

Fifty-five passes reach 60° or more; 8 passes are truncated by the edges of the window. The number
of passes per satellite ranges from 28 (HST, whose 28.5° inclination keeps it close to IU's
latitude) over 21–23 for the sun-synchronous LEO satellites (Meteor-M2 4: 23; NOAA 15 and
Meteor-M2 3: 22; VNREDSat-1: 21) and 21 for CSS, to 18 for the ISS (about 2.6 per day), 13–15 for
the VLEO cubesats, 14 for GPS BIIF-7, 10 for GLONASS, 8 each for Galileo and BeiDou and 7 for
GPS III.

[Figure 5.4: wp3_pass_gantt_7d.png]

**Figure 5.4.** Gantt chart of all passes above 10° at IU between 2026-12-07 and 2026-12-14; one row
per satellite, bars coloured by maximum elevation; hatched bars are the GEO satellites, visible all
the time. *What to notice:* LEO and VLEO passes are short and occur in clusters a few times per day,
MEO passes last for hours and overlap, and GEO is continuous – the three regimes need different
operations, and a single antenna must choose between overlapping satellites.

[Figure 5.5: wp3_pass_histograms.png]

**Figure 5.5.** Distributions of the maximum elevation and duration of the passes, by orbit class.
*What to notice:* most LEO passes are low (median max El ≈ 31°) and last 5–7 minutes; high passes,
which give the best link but the largest Doppler rate, are a minority.

The duration statistics agree with the expectation of the plan for the ISS (at most 6.7 min) and
with the visibility geometry of Section 2.4: the higher the orbit, the larger the visibility circle
and the longer the pass.

### 5.3.2 Validation against `skyfield.find_events`

Our pass finder was run with the same TLEs, station and mask as `skyfield.find_events`, and 287
passes of 18 satellites were matched (95 VLEO, 148 LEO, 44 MEO).

**Table 5.5.** Difference between our pass finder and `skyfield.find_events` (287 passes).

| Quantity | Mean | Max |
|---|---|---|
| \|ΔAOS\| | 0.067 s | 0.275 s |
| \|ΔLOS\| | 0.069 s | 0.361 s |
| \|Δt(max El)\| | 0.053 s | 0.109 s |
| \|Δ max El\| | 0.00006° | 0.0033° |

All differences are well below the acceptance limits of the plan (1–2 s and 0.01°). The residual
differences of a few tenths of a second come from the different root-finding tolerances of the two
codes, and from skyfield's handling of time scales. No pass found by skyfield was missed by our
coarse scan.

### 5.3.3 Sky plots and ground tracks

[Figure 5.6: wp3_skyplot.png]

**Figure 5.6.** Sky plots (polar azimuth–elevation; zenith at the centre) of all passes of the ISS
and VNREDSat-1 in the 7-day window. *What to notice:* the ISS passes cross the sky in many
directions because of its 51.6° inclination, whereas VNREDSat-1 always crosses roughly north–south
(descending in the morning, ascending in the evening), as expected for a sun-synchronous orbit.

[Figure 5.7: wp3_ground_track.png]

**Figure 5.7.** Ground tracks of the ISS (top) and VNREDSat-1 (bottom) over the first 24 h of the
window, with IU (star), the 10° visibility circle (central angle λ_c = 12.6° for the ISS and 17.3°
for VNREDSat-1, equation (15)) and, in red, the track segments where the satellite is above 10° at IU.
*What to notice:* a pass occurs exactly when the ground track enters the circle, and the higher
VNREDSat-1 has a visibility circle almost 40 % larger in radius than the ISS.

The highest passes in the window are 86.45° for the ISS (2026-12-11 08:29 UTC, the pass used in the
demo video) and 80.7° for VNREDSat-1.

### 5.3.4 Doppler shift and Doppler rate

The Doppler shift is proportional to the carrier frequency (equation (17)). For the ISS the extreme
shifts over the 7 days are ±9.93 kHz at 437 MHz, ±50 kHz at 2.2 GHz and ±186.3 kHz at 8.2 GHz,
matching the order of magnitude expected in the plan (±10, ±48, ±180 kHz). The rate of change of
the Doppler shift depends strongly on the pass geometry, as Table 5.6 shows.

**Table 5.6.** Maximum Doppler rate of the ISS for a high and a low pass.

| Pass (TCA) | Max El | Duration | UHF 437 MHz | S 2.2 GHz | X 8.2 GHz |
|---|---|---|---|---|---|
| 2026-12-11 08:29 | 86.5° | 6.6 min | 179 Hz s⁻¹ | 903 Hz s⁻¹ | 3365 Hz s⁻¹ |
| 2026-12-10 20:58 | 14.3° | 3.8 min | 58 Hz s⁻¹ | 294 Hz s⁻¹ | 1095 Hz s⁻¹ |

[Figure 5.8: wp3_doppler_curves.png]

**Figure 5.8.** Doppler shift (top) and Doppler rate (bottom) during a high (86°) and a low (14°)
ISS pass in UHF, S and X band. *What to notice:* the S-curve is much steeper for the high pass – the
rate at TCA is three times larger – and every value scales with the carrier frequency, so the X-band
receiver must track more than 3 kHz s⁻¹ at TCA of an overhead pass.

The maximum rate of the high pass, 179 Hz s⁻¹ at UHF, agrees with the estimate of equation (18).
Operationally, Table 5.6 means that a UHF receiver with a few kilohertz of bandwidth can tolerate a
fixed frequency for tens of seconds, whereas an X-band receiver must update its frequency several
times per second near TCA, using exactly the predicted curve of Figure 5.8.

**Geostationary satellites.** The five GEO satellites are always visible from IU with almost
constant look angles (Table 5.7), and their residual Doppler shift, caused by the small eccentricity
and inclination of their orbits, stays below 18 Hz even at X band.

**Table 5.7.** Geostationary satellites seen from IU.

| Satellite | Azimuth | Elevation | Max \|f_D\| at 8.2 GHz |
|---|---|---|---|
| VINASAT-1 | 111.8° | 58.2° | 12 Hz |
| VINASAT-2 | 112.0° | 58.4° | 17 Hz |
| Himawari-9 | 105.7° | 48.9° | 15 Hz |
| Thaicom 6 | 250.8° | 54.8° | 18 Hz |
| GEO-KOMPSAT-2A | 115.5° | 62.0° | 6 Hz |

If the velocity is transformed without the ω⊕ × r term, VINASAT-1 instead appears to have a
range-rate of about 0.22 km s⁻¹, i.e. a false Doppler shift of about 6 kHz at X band – more than
400 times the real value. Our regression test (Section 4.4) protects against this error.

## 5.4 Pointing error versus TLE age (WP4)

This section answers the research question. For each WP4 satellite, older TLEs from the Space-Track
history were compared with the newest TLE during the 24 h around its epoch (Section 3.4).

### 5.4.1 Errors at the nominal ages of 1, 3 and 7 days

**Table 5.8.** Largest errors of the TLE nearest to 1, 3 and 7 days of age (pointing error only
while the satellite is above 10° at IU).

| Satellite | Age (d) | Position (km) | In-track (km) | Timing (s) | Pointing (°) | X-band Doppler (Hz) |
|---|---|---|---|---|---|---|
| ISS | 0.97 | 2.04 | 2.03 | 0.27 | 0.098 | 317 |
| ISS | 3.10 | 1.82 | 1.79 | 0.23 | 0.061 | 189 |
| ISS | 7.03 | 12.40 | 12.40 | 1.62 | 0.707 | 2298 |
| SONATE-2 | 0.51 | 5.37 | 5.37 | 0.70 | 0.769 | 2649 |
| SONATE-2 | 2.92 | 42.78 | 42.78 | 5.56 | 6.551 | 22 789 |
| SONATE-2 | 6.22 | 147.3 | 147.3 | 19.1 | 23.03 | 80 536 |
| VNREDSat-1 | 0.96 | 1.06 | 1.06 | 0.14 | 0.043 | 138 |
| VNREDSat-1 * | 3.14 | 130.4 | 130.4 | 17.3 | 7.14 | 23 180 |
| VNREDSat-1 * | 7.04 | 459.3 | 459.1 | 61.1 | 25.13 | 80 981 |
| GPS BIIF-7 | 1.50 | 0.31 | 0.30 | 0.08 | 0.001 | 0.6 |
| GPS BIIF-7 | 2.49 | 0.97 | 0.97 | 0.25 | 0.002 | 1.2 |
| GPS BIIF-7 | 6.98 | 4.68 | 4.67 | 1.21 | 0.010 | 4.1 |
| VINASAT-1 | 1.00 | 1.60 | 0.57 | 0.19 | 0.002 | 0.4 |
| VINASAT-1 | 2.63 | 5.23 | 3.05 | 0.99 | 0.008 | 1.3 |
| VINASAT-1 * | 7.00 | 26.55 | 24.68 | 8.03 | 0.042 | 3.8 |

\* TLE older than a detected manoeuvre (Section 5.4.3).

[Figure 5.9: wp4_pointing_error_vs_tle_age.png]

**Figure 5.9.** Left: largest pointing error seen from IU versus TLE age for the five satellites,
with horizontal lines at HPBW/2 for UHF (17.5°), S band (1.99°) and X band (0.53°). Right: largest
position error over t_ref ± 12 h versus TLE age. Circles mark the TLEs closest to the nominal ages of
1, 3 and 7 days; vertical lines mark suspected manoeuvres. *What to notice:*
this is the answer to the research question – the GPS and GEO curves stay two orders of magnitude
below even the X-band line, the ISS crosses the X-band line only after about 4 days, and SONATE-2
and the pre-manoeuvre VNREDSat-1 TLEs cross even the S-band line.

The errors are almost entirely in-track: for every LEO case the in-track component equals the total
position error to within 1 %. Figure 5.10 shows this decomposition for the ISS.

[Figure 5.10: wp4_ric_iss.png]

**Figure 5.10.** Radial, in-track and cross-track difference between ISS TLEs of 1, 3 and 7 days of
age and the reference TLE, during the 24 h around the reference epoch. *What to notice:* the in-track
error of the 7-day TLE drifts from −5 to −12.4 km within the day, whereas the cross-track error
stays within ±1.4 km and the radial within ±0.3 km – TLE ageing is essentially a timing error.

An in-track error is equivalent to a timing error, equation (20): the 12.4 km of the 7-day ISS TLE
correspond to 1.62 s. The error is also not monotonic in age: the 3-day ISS TLE (1.82 km) is
slightly better than the 1-day one (2.04 km), which shows that the quality of an individual TLE fit
varies by about a kilometre, as reported by Flohrer et al. [9]. The drag-dominated SONATE-2 at
335 km is very different: its error grows from 5.4 km at 0.5 day to 42.8 km at 2.9 days and 147 km
at 6.2 days, i.e. faster than linearly, as expected for a drag-induced along-track error that grows
quadratically with time (Section 2.2.2).

### 5.4.2 Usable TLE age

Comparing the maximum pointing error with HPBW/2 gives the usable age per band (Table 5.9).

**Table 5.9.** Usable TLE age: largest age at which the pointing error stays below HPBW/2. "< A"
means that the youngest TLE that fails is A days old; "≥ A" means that even the oldest TLE tested
(A days) passes.

| Satellite | UHF (17.5°) | S band (1.99°) | X band (0.53°) |
|---|---|---|---|
| ISS (VLEO) | ≥ 8.96 d | < 4.58 d | < 4.00 d |
| SONATE-2 (VLEO, 335 km) | < 3.49 d | < 2.03 d | < 0.51 d |
| VNREDSat-1 (LEO) | < 5.12 d * | < 3.14 d * | < 3.14 d * |
| GPS BIIF-7 (MEO) | ≥ 8.97 d | ≥ 8.97 d | ≥ 8.97 d |
| VINASAT-1 (GEO) | ≥ 9.54 d | ≥ 9.54 d | ≥ 9.54 d |

\* limited by the manoeuvres of 2026-11-30 to 2026-12-03, not by age.

The UHF Yagi with its 35° beam tolerates almost any TLE of the ISS within the tested 9 days; only
the strongly drag-affected SONATE-2 needs a TLE younger than about 3.5 days. For a 2.4 m dish, the
ISS needs a TLE younger than about 4 days in both S and X band, and SONATE-2 needs a TLE younger
than about 2 days in S band and younger than half a day in X band. The 7-day ISS TLE, with its
0.707° error, would cost 5.3 dB of pointing loss at X band (equation (22)) – a significant part of a
typical link margin. MEO and GEO satellites stay below 0.05° (below 0.25° at 9.5 days) and are
therefore never limited by TLE age in this study.

### 5.4.3 Manoeuvres: VNREDSat-1 and VINASAT-1

The manoeuvre detector (Section 3.4) flags three consecutive steps of the mean semi-major axis of
VNREDSat-1: between 11-30 20:00 and 12-02 01:31 UTC (Δa = +0.22 km), between 12-02 01:31 and 16:16
(+0.23 km) and between 12-02 19:33 and 12-03 13:35 (+0.26 km). Over these four days the mean motion
in the TLEs **decreases** from 14.64790 rev/day (TLEs of 11-26 to 11-30) to 14.64567 rev/day
(TLEs from 12-03 13:35 on), and the mean semi-major axis increases from 7055.88 km to 7056.60 km,
i.e. by 0.72 km – a sequence of small orbit-raising burns, consistent with orbit maintenance against
drag. Before the manoeuvres the mean semi-major axis was constant to within ±0.005 km, so the steps
are about fifty times larger than the TLE-to-TLE noise.

Every TLE issued before the manoeuvres describes the old orbit. Propagated to the reference window,
they are wrong by about 450 km in position and 25° in pointing, whatever their age (Table 5.8 and
Figure 5.9). The 1-day-old VNREDSat-1 TLE, issued after the last burn, has only 1.06 km and 0.043° of
error – the best of all LEO cases. For VNREDSat-1 the usable age of Table 5.9 is therefore not a
property of the TLE but of the satellite's operations: **any TLE older than the last manoeuvre is
unusable even in UHF**.

For VINASAT-1 the detector finds three station-keeping manoeuvres (Δa = −1.27, +0.87 and
−1.59 km). Because the satellite is 36 000 km away and the manoeuvres change mainly the drift
along the geostationary arc, the 7-day pre-manoeuvre TLE still has only 0.042° of pointing error
despite 26.5 km of position error.

## 5.5 Validation with SatNOGS observations (WP5)

### 5.5.1 Choice of station and satellites

The three online SatNOGS stations nearest to IU are Mahanakorn (Bangkok, ID 3068, 726 km, VHF and
UHF eggbeater, horizon 10°), INSTED (ID 5024, 758 km, UHF Yagi, horizon 0°) and HS0ZQS (ID 4789,
762 km, only 6 good observations in total). The number of good observations per satellite was
counted from the cached station listings (at most 125 per station, Section 3.1.3). The best
candidates were KNACKSAT-2 (31 good observations at INSTED, 2026-10-11 → 2026-12-05), NOAA 15
(19 at Mahanakorn, 2024-03 → 2025-08), HADES-SA (16) and the ISS (13 at Mahanakorn, 7 at INSTED);
these satellites were added to the configuration where they were missing. No good Meteor-M2 3/4
observation was available: INSTED is UHF-only, and Mahanakorn has none in its listings.

### 5.5.2 Tier 1: pass windows

For 33 observations (15 of KNACKSAT-2 and 3 of the ISS at INSTED, 15 of NOAA 15 at Mahanakorn), our pass
finder was run with each observation's station coordinates and TLE, and the predicted AOS/LOS and
maximum elevation were compared with the observation metadata.

**Table 5.10.** Tier 1: our predictions versus SatNOGS observation windows (same TLE).

| Satellite | \|ΔAOS\| median | \|ΔAOS\| max | \|Δ max El\| |
|---|---|---|---|
| NOAA 15 | 0.47 s | 0.92 s | ≤ 0.49° (all satellites) |
| ISS | 0.50 s | 1.16 s | |
| KNACKSAT-2 | 1.72 s | 11.3 s | |

[Figure 5.11: wp5_tier1_scatter.png]

**Figure 5.11.** Differences between our AOS/LOS and the SatNOGS observation start/end times, and
between our maximum elevation and the SatNOGS value, for the 33 observations. *What to notice:*
the two predictors agree to about one second, which validates the pass finder against an
independent operational scheduler – but **not** against the satellite itself, since both use the
same TLE.

It is essential to state what tier 1 does and does not show. The start and end times and the
maximum altitude of a SatNOGS observation are produced by the SatNOGS scheduler **before** the pass,
from the same TLE; they are predictions, not measurements. Agreement therefore validates our
implementation and our handling of the station geometry, not the accuracy of the TLE. During the
analysis we found that the 2025 NOAA 15 observations were off by ±145 s: the scheduler of
Mahanakorn used a 0° horizon at that time (10° in 2024 and today). After the horizon was inferred
per observation (Section 3.4), these offsets disappeared. KNACKSAT-2, a newly deployed and fast-decaying object, shows larger
differences (median 1.72 s, up to 11.3 s, with both signs); we have not identified their cause, and
they do not affect tier 2, which uses the waterfall itself.

### 5.5.3 Tier 2: residual Doppler on waterfalls

Tier 2 measures the satellite. Nine waterfalls were analysed (Table 5.11): the three highest
observations of each of the two main satellites, and three recent ISS observations from a client
version that draws a UTC time axis.

**Table 5.11.** Tier 2: Doppler fits to SatNOGS waterfalls.

| Observation | Satellite, station, date | Mode | Max El | Result |
|---|---|---|---|---|
| 9395722 | NOAA 15, Mahanakorn, 2024-04-20 | APT 137.62 MHz | 73° | **accepted**: Δt = +0.21 ± 0.43 s, rms 58 Hz |
| 9395723 | NOAA 15, Mahanakorn, 2024-04-21 | APT 137.62 MHz | 81° | **accepted**: Δt = +0.09 ± 0.57 s, rms 49 Hz |
| 12156262 | NOAA 15, Mahanakorn, 2025-08-12 | APT 137.62 MHz | 80° | rejected: no continuous trace |
| 15490258 | KNACKSAT-2, INSTED, 2026-11-20 | 9k6 FSK, 400.63 MHz | 65° | rejected: Δt = −57.2 s, rms 189 Hz; shape not an along-track shift |
| 15514919 | KNACKSAT-2, INSTED, 2026-11-23 | 9k6 FSK, 400.63 MHz | 73° | rejected: no continuous trace (bursts / weak) |
| 15532982 | KNACKSAT-2, INSTED, 2026-11-27 | 9k6 FSK, 400.63 MHz | 65° | rejected: no continuous trace (bursts / weak) |
| 15288710 | ISS, INSTED, 2026-10-25 | SSTV (Robot-36), 437.55 MHz | 87° | rejected: FM modulation (Δt = −6.9 s) |
| 15271942 | ISS, INSTED, 2026-10-24 | SSTV (Robot-36), 437.55 MHz | 38° | rejected: FM modulation, few points near TCA (Δt = −9.8 s) |
| 15288712 | ISS, INSTED, 2026-10-26 | SSTV (Robot-36), 437.55 MHz | 35° | rejected: no trace |

For the two accepted NOAA 15 passes the trace of the APT carrier is continuous and covers both sides
of TCA (Figure 5.12). The pixel size of the waterfalls is 107 Hz × about 0.4 s at VHF (96 Hz × 0.36 s
for the UHF images). The fitted time offsets convert, with v ≈ 7.4–7.7 km s⁻¹, into in-track errors of

- obs. 9395722 (TLE 8.5 h old): **+1.6 ± 3.2 (stat.) ± 14.9 (syst.) km**;
- obs. 9395723 (TLE 10.9 h old): **+0.7 ± 4.3 (stat.) ± 14.9 (syst.) km**.

[Figure 5.12: wp5_waterfall_9395722.png]

**Figure 5.12.** SatNOGS waterfall of NOAA 15 at Mahanakorn on 2024-04-20 (max El 73°) with the
Left: waterfall recovered from the PNG with the extracted trace (orange), the Δt = 0 prediction
(white dashed) and the fitted residual c₀ + f_D(t + Δt) − f_D(t) of equation (24) (red). Right: the
full predicted Doppler curve that the client removed, with the TCA from the TLE and the measured TCA.
*What to notice:* the APT carrier stays a straight line, i.e. the satellite passed within a fraction
of a second of its TLE prediction; an offset of a few seconds would bend the trace into a visible
S-shape around TCA.

[Figure 5.13: wp5_waterfall_9395723.png]

**Figure 5.13.** As Figure 5.12 for NOAA 15 on 2024-04-21 (max El 81°). *What to notice:* the second
independent pass gives a consistent result, Δt = +0.09 ± 0.57 s.

The statistical uncertainty (±0.4–0.6 s, i.e. ±3–4 km) comes from the pixel size and the scatter of
the trace. The systematic uncertainty dominates: these waterfalls come from client 1.8.1, which does
not draw a UTC axis, so we must assume that the recording started at the scheduled time. Where a UTC
axis is available (client 2.x), we measured the actual recording lag: 1.5–2.0 s for the KNACKSAT-2
recordings and 4.2–5.7 s for the ISS recordings. We therefore assign ±2.0 s (±14.9 km) to the
timing of the client-1.x waterfalls. Within this systematic uncertainty, the measurement shows that
the 8–11-hour-old NOAA 15 TLEs were correct to better than about 15 km along track, which is
consistent with the WP4 results for TLEs less than a day old (1–2 km for the ISS and VNREDSat-1).

[Figure 5.14: wp5_waterfall_15490258.png]

**Figure 5.14.** Rejected fit: KNACKSAT-2 at INSTED (client 2.x, with UTC axis). *What to notice:*
the strongest trace does not follow the residual shape of an along-track shift (rms 189 Hz and no
coverage of both sides of TCA), so the formal result Δt = −57.2 s is not physical; the trace is most
likely another transmitter or object in the passband.

[Figure 5.15: wp5_waterfall_15288710.png]

**Figure 5.15.** Rejected fit: ISS SSTV transmission at 437.55 MHz (max El 87°). *What to notice:*
the SSTV signal is frequency-modulated, so the strongest frequency in each row follows the image
content rather than the Doppler residual; the formal result of −6.9 s is therefore rejected by the
modulation gate, although the trace looks continuous.

The rejected fits are as informative as the accepted ones. Before the FM gate was introduced, the
ISS SSTV fits returned apparently precise offsets of −6.9 s and −9.8 s (−75 km), which would have
been reported as a large TLE error. They are artefacts: in FM or FSK modes the frequency with the
strongest power changes with the modulation, and the "trace" is not the carrier. Only modes with a
continuous, unmodulated carrier component (here NOAA APT) are suitable for this method. The
remaining waterfalls (`wp5_waterfall_15514919.png`, `…15532982.png`, `…12156262.png`,
`…15271942.png`, `…15288712.png`) are kept in `outputs/figures/` as evidence for the rejections.
