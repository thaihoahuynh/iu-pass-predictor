# 6. Discussion

## 6.1 Answer to the research question

*Can a low-cost ground station at IU track satellites in UHF, S and X band using public TLEs?*
Yes, provided that the TLEs are refreshed at a rate that depends on the orbit and on the band.
The prediction chain itself is not the limiting factor: it agrees with an independent
implementation to 4·10⁻⁷° (Section 5.1) and predicts pass times to a few tenths of a second
(Section 5.3.2), and a fresh TLE (less than about one day old) gave pointing errors of at most 0.1°
for the ISS and VNREDSat-1 – five times smaller than the X-band HPBW/2 of a 2.4 m dish. The limiting
factor is the age of the TLE, or more precisely the time since the last event that the TLE does not
model.

*How old may a TLE be before the pointing error exceeds HPBW/2?* Our measurements give the
following operational rules for IU (Table 5.9):

| Orbit | UHF Yagi (HPBW/2 = 17.5°) | S band, 2.4 m (1.99°) | X band, 2.4 m (0.53°) |
|---|---|---|---|
| VLEO ≈ 400 km (ISS) | ≥ 9 days | < 4.6 days | < 4.0 days |
| VLEO ≈ 335 km (SONATE-2, strong drag) | < 3.5 days | < 2.0 days | < 0.5 day |
| LEO ≈ 680 km (VNREDSat-1) | since last manoeuvre | since last manoeuvre | since last manoeuvre |
| MEO (GPS) | ≥ 9 days | ≥ 9 days | ≥ 9 days |
| GEO (VINASAT-1) | ≥ 9.5 days | ≥ 9.5 days | ≥ 9.5 days |

Three conclusions follow. First, **the beamwidth matters more than the orbit for UHF**: a 35° Yagi
can use week-old TLEs for almost everything, which is why amateur cubesat stations work well with
TLEs updated irregularly. Second, **X-band reception of VLEO satellites with a dish requires a daily
TLE update**: the ISS crosses the X-band limit after about 4 days and a 335 km satellite after half a
day, and well before that point the pointing loss, 5.3 dB for a 7-day ISS TLE, already eats into the
link budget. Third, **manoeuvres dominate over age for actively controlled satellites**: the
VNREDSat-1 orbit-raising sequence of 2026-11-30 to 2026-12-03 (mean motion 14.64790 → 14.64567
rev/day, Δa = +0.72 km) made every earlier TLE wrong by about 25°, which no age rule can capture.
An operator should therefore fetch the newest TLE before every LEO pass, which is cheap with the
cache of Section 3.1.1, and treat a jump in the mean semi-major axis as an alarm.

The in-track nature of the error (Figure 5.10) suggests a practical mitigation that the analysis
supports directly: since an old TLE mostly predicts the right path at the wrong time, a station that
can measure the timing offset during a pass – for example with the residual Doppler method of
Section 5.5.3 – could correct the pointing by shifting the prediction in time.

## 6.2 Comparison with the literature

The size of our TLE errors is consistent with published assessments. Flohrer et al. [9] report
typical LEO TLE position errors of the order of one kilometre at epoch, dominated by the along-track
component, and Kelso [8] used GPS precise ephemerides as an independent truth to quantify how
SGP4/TLE errors grow with propagation time. Our ISS and VNREDSat-1 one-day differences (1–2 km) are
of the order of magnitude reported in [9], the GPS differences stay at 0.3–4.7 km for 1.5–7 days,
and the in-track dominance of Figure 5.10 is the behaviour described in both studies. Our numbers are, however, *differences between TLEs*
and not errors with respect to the true orbit (Section 6.3).

## 6.3 Limitations

**The reference TLE is not the truth.** In WP4 the newest TLE serves as the reference, but it has its
own error of the order of 1 km at epoch [9]. The quantity we measure is therefore the growth of the
difference between an old and a new TLE, which is a good proxy for the growth of the true error
when the old error is much larger than the new one (ages of several days) but underestimates or
overestimates the true error for ages below one day. The 3-day ISS TLE being better than the 1-day
one (Table 5.8) is a symptom: at these ages the TLE-to-TLE scatter is as large as the ageing effect.
Precise ephemerides would remove this limitation (Chapter 7).

**Small sample.** The usable-age table is based on one TLE history of ten days for each of five
satellites. Solar and geomagnetic activity, which drive the drag error, vary from week to week, so
the VLEO numbers (ISS, SONATE-2) should be read as typical values for December 2026, not as
guarantees.

**Assumed antenna parameters.** The thresholds of equation (23) use θ₃dB ≈ 70λ/D for an assumed
2.4 m dish and an assumed 35° beamwidth for the UHF Yagi. A different dish diameter scales the S- and
X-band thresholds proportionally, and the real beam has sidelobes and a non-Gaussian shape. The
HPBW/2 criterion is itself a choice: a link with a large margin may accept more than 3 dB of loss.

**Height above mean sea level used as ellipsoidal height.** The station height (36 m) comes from an
elevation service that gives the height above mean sea level, whereas equation (9) needs the height
above the WGS-84 ellipsoid. The geoid undulation at IU is a few tens of metres, so the station
position is uncertain by this amount in the vertical. Seen from a satellite at 400 km or more, this
corresponds to a direction change of a few thousandths of a degree, far below every threshold used
here.

**No atmospheric refraction.** All elevations are geometric. Tropospheric refraction raises the
apparent elevation by about 0.1° at 10° elevation and by more than 0.4° near the horizon, so real
passes start slightly earlier and end slightly later than predicted; at X band near the mask this is
comparable to HPBW/2. Refraction does not affect the comparisons in this report, which are all
between geometric predictions, but it would have to be added for real tracking at low elevation.

**Neglected polar motion and the simplified Earth rotation model.** The TEME → ECEF transformation
uses GMST-82 without polar motion and without the equation of the equinoxes (Section 2.3.2). Polar
motion amounts to about 10 m on the ground, and the comparison with skyfield (Section 5.1) shows that
the chain is consistent with the standard practice for SGP4 [5]. These approximations are irrelevant
compared with TLE errors of kilometres.

**SatNOGS metadata are predictions.** Tier 1 compares two predictors that use the same TLE; it
validates the implementation, not the TLE (Section 5.5.2). Only tier 2 measures the satellite.

**Waterfalls without a UTC axis.** The two accepted tier-2 measurements come from client 1.8.1
waterfalls, which have no absolute time axis. We had to assume that recording started at the
scheduled time, and the recording lags measured on client-2.x waterfalls (1.5–5.7 s) show that this
assumption is uncertain by seconds. The resulting systematic uncertainty, ±14.9 km, is four times
larger than the statistical one, so tier 2 can confirm that the TLE was good to about 15 km but cannot
resolve the 1–2 km level of WP4. Recent waterfalls with a UTC axis were available only for FSK and
SSTV transmissions, which our method cannot use.

**Distance to the SatNOGS stations.** The nearest stations with usable observations are in Bangkok
and its surroundings, 726–762 km from IU. Pass geometry, elevation and timing are therefore those of
Bangkok, not of IU. This does not affect the validation of the TLE (the in-track error of the
satellite is the same for every observer), but the tier-1 comparison tests our code at a different
site and with the station coordinates published by SatNOGS, whose accuracy we cannot check.

**Few accepted measurements.** Only 2 of 9 waterfalls passed the acceptance gates, both of the same
satellite and from 2024. The tier-2 result is a demonstration of the method and an independent
check of order of magnitude, not a statistical study.

## 6.4 Error budget

The error sources of the study, ordered by size, are summarised below.

| Source | Typical size | Affects | Treatment |
|---|---|---|---|
| Manoeuvre not in the TLE | 450 km, 25° (VNREDSat-1) | WP3/WP4 | detected from steps in a; use newest TLE |
| Drag mis-modelled in old TLE (VLEO) | 5–150 km, 0.8–23° (SONATE-2, 0.5–6 d) | WP4 | main subject of WP4 |
| Two-body model instead of SGP4 | 25–54 km after 1 h (LEO) | WP2 | shown only for comparison |
| SatNOGS recording-start uncertainty | ±2 s, ±14.9 km | WP5 | reported as systematic error |
| TLE accuracy at epoch | ~1 km | WP4 reference | limitation, Section 6.3 |
| Atmospheric refraction | 0.1–0.5° near the mask | real tracking | not modelled |
| ΔUT1 neglected | 39 m, 0.0056° | WP2 | IERS table used |
| Station height: MSL vs ellipsoid | tens of metres vertically | WP2–WP3 | limitation |
| Polar motion neglected | ~10 m | WP2 | neglected |
| Root-finding tolerance | 1 ms (AOS/LOS), 0.1 ms (max El) | WP3 | negligible after the fix of Section 4.2 |

The table makes the main message of the study explicit: once the coordinate chain is correct, every
modelling simplification is at least two orders of magnitude smaller than the error of an old or
pre-manoeuvre TLE. For a station like IU, effort should go into obtaining fresh orbital data, not
into refining the reference frames.
