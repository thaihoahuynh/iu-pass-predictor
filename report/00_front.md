# Pass Prediction, Ground Tracks and Doppler for a Low-Cost Ground Station at IU (VNU-HCM): How Old May a TLE Be?

PH035IU – Project 1

[Group number] · [Member 1 – student ID] · [Member 2 – student ID] · [Member 3 – student ID]

Instructor: [name] · International University – VNU-HCM · December 2026

Code and data: [repository URL], branch `day1-data`

---

## Abstract

Can a low-cost ground station at International University (IU, VNU-HCM) track satellites in UHF,
S and X band using only public two-line element sets (TLEs), and how old may a TLE be before the
antenna pointing error exceeds half the beamwidth? We built a Python tool that propagates TLEs with
SGP4, converts the TEME state to station azimuth, elevation, range and range-rate with our own
coordinate chain, and predicts seven-day pass schedules with Doppler for 23 satellites in VLEO, LEO,
MEO and GEO. Our coordinate chain agrees with the skyfield library to 4·10⁻⁷° and 4 mm, and our
pass finder reproduces `skyfield.find_events` to 0.36 s in AOS/LOS and 0.0033° in maximum
elevation over 287 passes. Using ten days of TLE history from Space-Track, we find that GPS and
VINASAT-1 stay below 0.05° of pointing error even with 9-day-old TLEs, the ISS exceeds the X-band
half-beamwidth (0.53° for a 2.4 m dish) after about 4 days, and the 335 km SONATE-2 exceeds it
within half a day. A sequence of orbit-raising manoeuvres of VNREDSat-1 (mean motion 14.6479 →
14.6457 rev/day, semi-major axis +0.72 km) made every older TLE wrong by about 450 km and 25°,
showing that manoeuvres, not age alone, bound TLE usability. Finally, residual Doppler measured on
SatNOGS waterfalls of NOAA 15 places the true time of closest approach within 0.2 s of the TLE
prediction, an in-track error of +1.6 ± 3.2 (statistical) ± 14.9 (systematic) km.

**Keywords:** TLE, SGP4, pass prediction, Doppler, pointing error, beamwidth, SatNOGS, ground station

---

## Statement on the use of generative AI

Generative AI (Claude, Anthropic, used through the Claude Code tool) was used to assist in writing
the Python code of this project and in drafting the text of this report. The group specified the
research question, the methods and the validation tests; reviewed every line of code and every
paragraph; ran all computations; and checked every number in the report against the generated
tables in `outputs/`. Every group member can explain every part of the code. Data were downloaded
by the group from the public sources listed in Chapter 3. The group takes full responsibility for
the content of this report.

---

## Declaration

We declare that this report and the accompanying code are our own work, carried out for the course
PH035IU at International University – VNU-HCM, except where explicitly acknowledged. All sources of
data, software and literature are cited. Generative AI was used only as described in the statement
above. This work has not been submitted for assessment in any other course.

Signed: ____________________  ____________________  ____________________

Date: ____ December 2026
