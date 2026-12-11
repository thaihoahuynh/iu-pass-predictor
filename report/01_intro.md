# 1. Introduction

## 1.1 Context

A satellite ground station has to know, before every contact, when the satellite will rise above
the local horizon, where in the sky it will be at each instant, and how much the carrier frequency
will be shifted by the Doppler effect. For an amateur or university station this information comes
almost always from the same public source: the two-line element sets (TLEs) published by the
United States Space Force through Space-Track [11] and redistributed by CelesTrak [10], propagated
with the SGP4 analytical model [4], [5]. TLEs are free, cover tens of thousands of objects and are
updated roughly daily, but they are also known to be accurate only to about a kilometre at epoch
and to degrade with age [8], [9].

International University (IU, VNU-HCM, Linh Trung, Thu Duc) is a natural site for a low-cost
teaching and research ground station: it lies at φ = 10.877734° N, λ = 106.801854° E, h = 36 m,
close to the equator, so it sees low-inclination orbits such as the ISS and the Hubble Space
Telescope, the sun-synchronous Earth-observation satellites including Vietnam's own VNREDSat-1,
the navigation constellations in medium Earth orbit, and the geostationary arc that carries
VINASAT-1 and VINASAT-2. A realistic station would combine a cheap UHF Yagi antenna for amateur
cubesats with one or more dishes for S band (telemetry and command) and X band (payload downlink).
The beamwidth of these antennas spans more than an order of magnitude, from tens of degrees for
the Yagi to about one degree for a 2.4 m dish at 8.2 GHz, so the same TLE error can be harmless in
one band and fatal in another.

The lectures of PH035IU introduced two-body orbits and Kepler's equation, the orbital elements,
perturbations, reference frames and look angles, and the link geometry of a ground station
[1]–[3]. This project applies those tools to a concrete operational question for IU.

## 1.2 Research question

> *Can a low-cost ground station at IU track satellites in UHF, S and X band using public TLEs,
> and how old may a TLE be before the antenna pointing error exceeds half the antenna beamwidth?*

The threshold "half the half-power beamwidth" (HPBW/2) is used because a pointing error of
HPBW/2 places the satellite at the −3 dB edge of the main beam; beyond it, the link loses more than
half of its received power. The question is answered per orbit class and per band, with numbers
that an operator can use directly ("refresh the TLE at least every N days").

## 1.3 Objectives and work packages

The question is broken into five objectives, each addressed by one work package (WP). Together
they form one chain: data → physical model → operational product → answer → validation.

| Objective | Work package | Output used in this report |
|---|---|---|
| O1. Assemble a traceable data set of current TLEs for ≥ 20 satellites in all four orbit classes | **WP1 – TLE data** | 23-satellite snapshot, `data/manifest.csv` with provenance (Section 3.1, Appendix A) |
| O2. Implement and validate the physical model: SGP4 + our own TEME → ECEF → ENU chain, and a two-body Kepler propagator to show where and why the simple model fails | **WP2 – Frames and Kepler** | Comparison with skyfield; Kepler vs SGP4 in RIC; J2 check (Sections 5.1, 5.2) |
| O3. Produce the station's operational product: a seven-day pass schedule with Doppler in three bands | **WP3 – Pass schedule and Doppler** | `pass_schedule_7d.csv`, Gantt chart, sky plots, ground tracks, Doppler curves (Section 5.3) |
| O4. Answer the research question: pointing error versus TLE age compared with HPBW/2 | **WP4 – TLE age** | Pointing and position error versus age; usable-age table (Section 5.4) |
| O5. Validate against real observations | **WP5 – SatNOGS** | Pass windows vs SatNOGS metadata; residual Doppler measured on waterfalls (Section 5.5) |

## 1.4 Main contributions

1. **An own, validated coordinate and pass-prediction chain.** The TEME → ECEF → ENU conversion,
   the Kepler propagator and the pass finder are written by the group; the coordinate chain agrees
   with skyfield [13] to 4·10⁻⁷° when UT1 − UTC is taken from the IERS table, and the pass finder
   agrees with skyfield's `find_events` to 0.36 s over 287 passes. We also quantify the effect of
   the common shortcut UT1 = UTC (0.0056°, 39 m) and of the classic mistake of forgetting the
   ω⊕ × r term in the velocity transformation (≈ 0.22 km/s of false range-rate for VINASAT-1, i.e.
   about 6 kHz of false Doppler at X band).
2. **A quantitative answer to the research question.** From ten days of TLE history we derive, for
   one satellite per orbit class plus a strongly drag-affected cubesat, the maximum usable TLE age
   in UHF, S and X band, and show that a manoeuvre can make a TLE unusable regardless of its age
   (VNREDSat-1).
3. **A validation that uses the measurement, not the metadata.** We show that the SatNOGS
   observation windows are themselves predictions, and that the information that is really
   measured is the residual Doppler in the waterfall, because SatNOGS clients remove the predicted
   Doppler while recording. Fitting a time offset to that residual gives an independent estimate
   of the in-track error of the TLE.
4. **A reproducible package.** Every figure and table in this report is regenerated by a single
   command (`python run_all.py --tests --offline`) from the data committed to the repository, with
   11 regression tests.

## 1.5 Structure of the report

Chapter 2 summarises the theory used by the code. Chapter 3 describes the data and the method of
each WP, and Chapter 4 the implementation. Chapter 5 presents the results and their validation.
Chapter 6 answers the research question and discusses limitations and error sources, and Chapter 7
concludes. The appendices list the satellite set with its provenance and the contribution of each
member.
