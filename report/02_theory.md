# 2. Background Theory

This chapter summarises only the theory that the code actually uses. Each section names the
lecture of PH035IU in which the topic was introduced [1]–[3] and the textbook treatment that we
followed [6], [7]. Equations are numbered and referred to in later chapters.

## 2.1 Two-body motion and Kepler's equation

Under the gravity of a spherical Earth alone, a satellite moves on a conic section with the
Earth's centre at one focus (two-body problem, Lecture 1 [1]). A closed orbit is described by six
classical elements: semi-major axis a, eccentricity e, inclination i, right ascension of the
ascending node Ω, argument of perigee ω, and an angle that fixes the position along the orbit,
here the mean anomaly M. The orbital period and the mean motion follow from Kepler's third law,

$$T = 2\pi\sqrt{\frac{a^{3}}{\mu}}, \qquad n = \sqrt{\frac{\mu}{a^{3}}}, \tag{1}$$

with μ = 398 600.4418 km³ s⁻². Equation (1) is used in WP1 as a sanity check of the data: a TLE
gives n directly, so a = (μ/n²)^{1/3} and T can be compared with the known periods of the ISS
(≈ 92 min), GPS (≈ 718 min, half a sidereal day) and GEO (≈ 1436 min, one sidereal day).

The mean anomaly grows linearly in time, M = M₀ + n(t − t₀), while the position is given by the
eccentric anomaly E through Kepler's equation

$$M = E - e\sin E. \tag{2}$$

Equation (2) is transcendental in E and is solved by Newton's method,

$$E_{k+1} = E_k - \frac{E_k - e\sin E_k - M}{1 - e\cos E_k}, \tag{3}$$

starting from E₀ = M (or E₀ = π for e ≥ 0.8). Convergence is quadratic; our solver stops when the
correction falls below 10⁻¹³ rad and is tested to reproduce M to 10⁻¹² rad for e = 0, 0.1 and 0.7.
In the perifocal frame the position is r = a(cos E − e, √(1 − e²) sin E, 0) and r = a(1 − e cos E);
three rotations R₃(−Ω) R₁(−i) R₃(−ω) bring it to the inertial frame [6, Ch. 2].

For propagation from a state vector (r₀, v₀) we use the Lagrange f and g functions, which avoid
the singularities of the classical elements for circular or equatorial orbits (GEO has e ≈ 2·10⁻⁴
and i ≈ 0.02°):

$$\mathbf r = f\,\mathbf r_0 + g\,\mathbf v_0,\qquad \mathbf v = \dot f\,\mathbf r_0 + \dot g\,\mathbf v_0, \tag{4}$$

$$f = 1 - \frac{a}{r_0}(1-\cos\Delta E),\quad g = \Delta t - \sqrt{\frac{a^{3}}{\mu}}(\Delta E - \sin\Delta E),\quad
\dot f = -\frac{\sqrt{\mu a}}{r\,r_0}\sin\Delta E,\quad \dot g = 1 - \frac{a}{r}(1-\cos\Delta E),$$

where the change of eccentric anomaly ΔE over Δt solves the difference form of Kepler's equation

$$n\,\Delta t = \Delta E + \frac{\mathbf r_0\cdot\mathbf v_0}{\sqrt{\mu a}}\,(1-\cos\Delta E) - \Big(1-\frac{r_0}{a}\Big)\sin\Delta E, \tag{5}$$

again solved by Newton's method. Equations (4)–(5) are the two-body propagator of WP2.

## 2.2 Perturbations, TLEs and SGP4

### 2.2.1 Earth oblateness (J2)

The Earth is flattened; the dominant term of its gravity field beyond the point mass is the
second zonal harmonic J₂ = 1.082 627·10⁻³ (Lecture 2 [2]). Averaged over one orbit, J₂ does not
change a, e or i but makes the orbital plane precess and the line of apsides rotate at the secular
rates [6, Ch. 9]

$$\dot\Omega = -\frac{3}{2}\,n\,J_2\Big(\frac{R_E}{p}\Big)^{2}\cos i, \tag{6}$$

$$\dot\omega = \frac{3}{4}\,n\,J_2\Big(\frac{R_E}{p}\Big)^{2}\,(5\cos^{2}i - 1), \tag{7}$$

with p = a(1 − e²) and R_E = 6378.137 km. For the ISS (a ≈ 6795 km, i = 51.6°) equation (6) gives
about −5° per day, i.e. the orbital plane drifts westward by one full turn in roughly 72 days; for
a sun-synchronous orbit (i ≈ 98°) the inclination is chosen so that Ω̇ ≈ +0.986° per day, matching
the apparent motion of the Sun. Equation (6) is the quantitative check in WP2: a two-body
propagator has Ω̇ = 0, so the RAAN difference between SGP4 and Kepler after one day must equal
the J₂ prediction.

### 2.2.2 Atmospheric drag and B*

Below roughly 600 km the residual atmosphere removes orbital energy; the orbit shrinks, the mean
motion increases and the satellite runs ahead of any prediction that underestimates the drag.
Drag acts almost entirely along the track, so its main signature is an in-track (timing) error
that grows quadratically with time. In a TLE, drag is represented by the single parameter

$$B^{*} = \frac{\rho_0}{2}\,\frac{C_D A}{m}, \tag{8}$$

where C_D A/m is the ballistic coefficient and ρ₀ = 2.461·10⁻⁵ kg m⁻² R_E is a reference density;
B* is fitted together with the other elements and absorbs any unmodelled along-track force [5].
Because the real density varies with solar and geomagnetic activity, B* fitted over the past few
days is an imperfect predictor of the next few days, which is the main reason why TLE accuracy
degrades with age for VLEO satellites [9].

### 2.2.3 TLEs and SGP4; mean versus osculating elements

A TLE contains an epoch, i, Ω, e, ω, M, the mean motion n and B*. These elements are **mean
elements** in the sense of the SGP4 theory: they are not the instantaneous (osculating) elements
of the satellite at epoch, but parameters from which SGP4 reconstructs the osculating state by
adding the secular and periodic perturbations of J₂–J₄, atmospheric drag and, for periods longer
than 225 min, the deep-space luni-solar terms (SDP4) [4], [5]. The original theory is documented in
Spacetrack Report No. 3 [4]; we use the revised and corrected implementation of Vallado et al. [5]
through the `sgp4` Python package [14]. SGP4 outputs position and velocity in the True Equator,
Mean Equinox (TEME) frame.

A direct consequence, important for WP2, is that **TLE mean elements must not be fed into a
two-body propagator as if they were osculating elements**. The two element sets differ by the
short-periodic J₂ terms, which reach several kilometres in LEO. The fair way to compare a two-body
propagator with SGP4 is to take the SGP4 state vector at epoch and propagate it with equations
(4)–(5); we show both initialisations in Section 5.2. TLE accuracy at epoch is itself about one
kilometre for LEO objects and grows with age by up to several kilometres per day, mostly along
track [8], [9].

## 2.3 Reference frames and station coordinates

### 2.3.1 Station position on the WGS-84 ellipsoid

The station is given by geodetic latitude φ, longitude λ and height h above the WGS-84 ellipsoid
(a_E = 6378.137 km, f = 1/298.257 223 563, e_E² = f(2 − f)) [16]. Its Earth-fixed (ECEF) position is
(Lecture 3 [3])

$$\mathbf r_{st} = \begin{pmatrix}(N+h)\cos\varphi\cos\lambda\\ (N+h)\cos\varphi\sin\lambda\\ \big(N(1-e_E^{2})+h\big)\sin\varphi\end{pmatrix},\qquad
N = \frac{a_E}{\sqrt{1-e_E^{2}\sin^{2}\varphi}}. \tag{9}$$

The inverse conversion (ECEF → geodetic), used for ground tracks, is solved iteratively.

### 2.3.2 TEME → ECEF: Earth rotation, ΔUT1 and polar motion

The TEME frame of SGP4 is quasi-inertial. To obtain Earth-fixed coordinates we rotate about the z
axis by the Greenwich mean sidereal time θ_GMST, computed with the IAU-1982 expression [6, Eq. 3-45]

$$\theta_{GMST} = 67310.54841^{s} + (876600^{h} + 8640184.812866^{s})\,T_{UT1} + 0.093104\,T_{UT1}^{2} - 6.2\cdot10^{-6}\,T_{UT1}^{3}, \tag{10}$$

where T_UT1 is the number of Julian centuries of UT1 since J2000.0. The argument is **UT1**, the
time scale that follows the actual rotation of the Earth, not UTC; the difference ΔUT1 = UT1 − UTC
is kept below 0.9 s by leap seconds and is published by the IERS [15]. Position and velocity
transform as

$$\mathbf r_{ECEF} = R_3(\theta_{GMST})\,\mathbf r_{TEME}, \qquad
\mathbf v_{ECEF} = R_3(\theta_{GMST})\,\mathbf v_{TEME} - \boldsymbol\omega_\oplus\times\mathbf r_{ECEF}, \tag{11}$$

with ω⊕ = 7.292 115·10⁻⁵ rad s⁻¹ along z. The second term of (11) is the transport velocity of the
rotating frame; Section 2.5 shows why it must not be forgotten. Strictly, (11) yields the
pseudo-Earth-fixed frame; the full ITRF also requires the polar-motion rotation W(x_p, y_p) [15].
Polar motion amounts to a few tenths of an arcsecond (≈ 10 m at the Earth's surface) and is
neglected here; Section 5.1 shows that this omission is invisible at our level of comparison.

A useful order of magnitude for ΔUT1: an error δt in the rotation angle moves the station by
v_st δt, where v_st = ω⊕ R_E cos φ ≈ 457 m s⁻¹ at IU. With ΔUT1 = +0.084 s during our window, the
shortcut UT1 = UTC displaces the station by about 38 m – the size of the range difference found in
Section 5.1.

### 2.3.3 Topocentric frame and look angles

The vector from the station to the satellite, ρ = r_sat − r_st (both in ECEF), is rotated into the
local East–North–Up frame

$$\begin{pmatrix}\rho_E\\ \rho_N\\ \rho_U\end{pmatrix} =
\begin{pmatrix}-\sin\lambda & \cos\lambda & 0\\
-\sin\varphi\cos\lambda & -\sin\varphi\sin\lambda & \cos\varphi\\
\cos\varphi\cos\lambda & \cos\varphi\sin\lambda & \sin\varphi\end{pmatrix}\boldsymbol\rho, \tag{12}$$

from which azimuth, elevation and range follow (Lecture 3 [3]):

$$Az = \operatorname{atan2}(\rho_E, \rho_N),\qquad El = \arcsin\frac{\rho_U}{|\boldsymbol\rho|},\qquad \rho = |\boldsymbol\rho|. \tag{13}$$

To compare two predicted directions (WP4) we do not subtract azimuths and elevations, which is
ill-conditioned near the zenith; instead we use the angle between the two unit line-of-sight
vectors û and ŵ,

$$\Delta\theta = \operatorname{atan2}\big(|\hat{\mathbf u}\times\hat{\mathbf w}|,\ \hat{\mathbf u}\cdot\hat{\mathbf w}\big), \tag{14}$$

which is accurate also for very small angles.

## 2.4 Visibility geometry

A satellite at altitude h is visible above the elevation mask ε from all points within an Earth
central angle λ_c of its sub-satellite point,

$$\lambda_c = \arccos\Big(\frac{R_E\cos\varepsilon}{R_E + h}\Big) - \varepsilon. \tag{15}$$

For ε = 10°, equation (15) gives λ_c = 12.6° for the ISS (h ≈ 424 km) and 17.3° for VNREDSat-1
(h ≈ 691 km). The circle of radius λ_c around IU is drawn on the ground-track maps: a pass occurs
only when the ground track crosses it. The maximum time above the mask also follows from λ_c and the
orbital period; for LEO it is a few minutes to about ten minutes, which sets the coarse time step of
the pass finder (Section 4.2).

## 2.5 Range-rate and Doppler shift

The range-rate is the projection of the satellite velocity relative to the station onto the line
of sight. In ECEF the station is at rest, so

$$\dot\rho = \frac{\boldsymbol\rho\cdot\mathbf v_{ECEF}}{|\boldsymbol\rho|}. \tag{16}$$

For a carrier of frequency f₀ the received frequency is shifted by (first order in v/c)

$$f_D = -\frac{f_0\,\dot\rho}{c}, \tag{17}$$

positive while the satellite approaches (ρ̇ < 0). The Doppler rate is ḟ_D = −f₀ ρ̈/c; it is largest
at the time of closest approach (TCA), where ρ̇ = 0, and for a pass close to the zenith it is
approximately

$$|\dot f_D|_{max} \approx \frac{f_0}{c}\,\frac{v_{rel}^{2}}{\rho_{min}}. \tag{18}$$

For the ISS (v_rel ≈ 7.2 km s⁻¹, ρ_min ≈ 420 km) at 437 MHz, (18) gives ≈ 180 Hz s⁻¹, and the value
scales linearly with f₀ – almost 19 times larger at 8.2 GHz. Equation (17) shows that the Doppler
shift itself also scales with f₀: about ±10 kHz in UHF but ±190 kHz in X band for a LEO satellite.

**The ω⊕ × r term.** If the TEME velocity is rotated into ECEF without subtracting ω⊕ × r in (11),
the satellite appears to move with the Earth's rotation added. For a geostationary satellite, which
is at rest in ECEF, the error in the velocity is the full |ω⊕ × r| = ω⊕ · 42 164 km ≈ 3.07 km s⁻¹;
only its projection onto the line of sight enters (16), giving a false range-rate

$$\Delta\dot\rho = \frac{\omega_\oplus\,\hat{\mathbf z}\cdot(\mathbf r_{st}\times\mathbf r_{sat})}{\rho}. \tag{19}$$

For VINASAT-1 (132° E) seen from IU the longitude difference is about 25°, and (19) evaluates to
≈ 0.22 km s⁻¹, i.e. a false Doppler of about 6 kHz at 8.2 GHz, whereas the true residual Doppler of
a geostationary satellite is a few tens of hertz. A regression test in our code checks both numbers
(Section 4.4). (The statement sometimes made that the error is "≈ 3 km/s of Doppler" confuses the
velocity error with its line-of-sight projection.)

**In-track error as a timing error.** Because TLE errors are dominated by the along-track
component (Section 2.2.2), it is convenient to express an in-track error Δs as a timing error

$$\Delta t \approx \frac{\Delta s}{v}, \tag{20}$$

with v ≈ 7.7 km s⁻¹ in LEO, i.e. about 7.7 km per second of timing error. The SatNOGS analysis
(WP5) measures Δt directly from the Doppler curve and converts it to Δs with (20).

## 2.6 Antenna beamwidth and pointing loss

For a parabolic dish of diameter D, the half-power (−3 dB) beamwidth is approximately [17], [18]

$$\theta_{3dB} \approx 70\,\frac{\lambda}{D}\ \text{degrees}, \qquad \lambda = \frac{c}{f_0}. \tag{21}$$

For D = 2.4 m this gives θ₃dB = 3.97° at 2.2 GHz (S) and 1.07° at 8.2 GHz (X). For the UHF cross-Yagi
we assume θ₃dB = 35°, a typical datasheet value for amateur satellite Yagis. With a Gaussian
approximation of the main lobe, a pointing error Δθ costs [18]

$$L_{p} \approx 12\left(\frac{\Delta\theta}{\theta_{3dB}}\right)^{2}\ \text{dB}, \tag{22}$$

so that Δθ = θ₃dB/2 corresponds to the −3 dB edge of the beam. We therefore use

$$\Delta\theta < \frac{\theta_{3dB}}{2} = 17.5^\circ\ (\text{UHF}),\quad 1.99^\circ\ (\text{S}),\quad 0.53^\circ\ (\text{X}) \tag{23}$$

as the criterion "the station can still track the satellite with this TLE". Equation (22) also
lets us translate the pointing errors of Section 5.4 into link-budget losses.

## 2.7 Summary of the theory used by each work package

| WP | Equations | Purpose |
|---|---|---|
| WP1 | (1) | period sanity check of the TLE snapshot |
| WP2 | (2)–(7), (9)–(14) | Kepler propagator; J₂ check; TEME → ECEF → ENU chain |
| WP3 | (13), (15)–(18) | pass finding, visibility circle, Doppler and Doppler rate |
| WP4 | (14), (20)–(23) | pointing error vs TLE age, timing error, HPBW/2 threshold, pointing loss |
| WP5 | (16)–(17), (20) | residual Doppler on SatNOGS waterfalls, in-track error |
