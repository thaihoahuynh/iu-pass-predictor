# 7. Conclusions and Future Work

## 7.1 Conclusions

This project built and validated a pass-prediction tool for a ground station at International
University (VNU-HCM) and used it to answer how old a public TLE may be before antenna pointing
fails. The main results are:

1. **The prediction chain is correct.** Our own TEME → ECEF → ENU implementation agrees with skyfield
   to 3.8·10⁻⁷° and 4.2 mm when UT1 − UTC is applied; neglecting UT1 − UTC costs 39 m and 0.0056°.
   Our pass finder agrees with `skyfield.find_events` to 0.36 s in AOS/LOS and 0.0033° in maximum
   elevation over 287 passes, and with the SatNOGS scheduler to about one second.
2. **A two-body model is not enough in LEO.** It departs from SGP4 by more than 1 km after 7–8 min
   in LEO, and the nodal drift it misses matches the J₂ formula to within 0.03–0.3 %.
3. **The station's operating picture.** Over 7 days IU sees 290 passes of 18 non-geostationary
   satellites above 10°, plus 5 geostationary satellites at fixed look angles (VINASAT-1: Az 111.8°,
   El 58.2°). ISS Doppler reaches ±9.93 kHz at UHF and ±186 kHz at X band, with a rate of up to
   3.4 kHz s⁻¹ at X band on an overhead pass.
4. **Usable TLE age.** With a UHF Yagi, TLEs of a week or more are usable except for the lowest
   satellites. With a 2.4 m dish, the ISS needs a TLE younger than about 4 days and a 335 km satellite
   younger than half a day at X band; GPS and GEO satellites stay below 0.05° even after 9 days.
   A manoeuvre (VNREDSat-1, Δa = +0.72 km) makes every older TLE unusable, regardless of its age.
5. **Independent measurement.** The residual Doppler on two SatNOGS waterfalls of NOAA 15 places the
   satellite within +1.6 ± 3.2 (statistical) ± 14.9 (systematic) km of its 8.5-hour-old TLE along
   track, consistent with the WP4 results.

In short, a low-cost station at IU can track satellites in all three bands with public TLEs, if it
downloads the newest TLE before each LEO pass and treats a step in the mean semi-major axis as a
manoeuvre warning. For S and X band this is necessary; for UHF it is good practice.

## 7.2 Future work

- **Precise ephemerides as ground truth.** Replace the newest-TLE reference of WP4 with precise
  orbits: IGS SP3 final orbits for the GPS satellites [19], following Kelso [8], and published
  precise orbits for missions that provide them. This would turn the TLE-to-TLE differences into
  true errors.
- **Own reception with an RTL-SDR.** A UHF/VHF antenna and an RTL-SDR receiver at IU would allow
  recording NOAA APT and cubesat beacons with a GPS-disciplined clock. Absolute timing would remove
  the ±2 s systematic error of the SatNOGS waterfalls and would test predictions at IU itself.
- **Refraction model.** Add a standard tropospheric refraction correction to the elevation, which
  matters near the mask and for narrow beams.
- **Longer and broader statistics.** Repeat the TLE-age study over several months and more
  satellites, covering different solar activity levels, and automate the detection of manoeuvres
  as an operational warning.
- **Full ITRF transformation.** Add polar motion and the IAU-2006/2000 precession–nutation model,
  mainly for teaching completeness, since Section 6.4 shows that the effect is small.
