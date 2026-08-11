# Satellite Simulation — Concept Map

Everything you need to understand to build this project, grouped by layer.
Each section says **what it is**, **why it matters**, and **what you'll actually implement**.

Read the "Suggested learning order" at the bottom first if you want a path rather than a reference.

---

## 0. The one-sentence version

A satellite simulator numerically integrates Newton's second law for a body in orbit:
you compute the total acceleration acting on the spacecraft at its current position and
velocity, step forward a small amount of time, and repeat. Everything else in this document
is either (a) a better model of that acceleration, (b) a better way to take the step,
(c) bookkeeping about *which frame and which clock* your numbers are expressed in, or
(d) software structure to keep all of it manageable.

---

## 1. Time

This looks like boring bookkeeping. It is not — it's a top-3 source of silent bugs.

### Time scales

| Scale | What it is | Use for |
|---|---|---|
| **UTC** | Civil time. Has *leap seconds*, so it is not continuous. | Human I/O only |
| **TAI** | Atomic time, continuous. `TAI = UTC + leap seconds` (37 s currently) | Internal clock |
| **TT** | Terrestrial Time, `TT = TAI + 32.184 s` | Ephemerides, dynamics |
| **UT1** | Tied to Earth's actual rotation angle; drifts from UTC by <0.9 s | Earth orientation |
| **GPS** | `GPS = TAI − 19 s` | GNSS data |

**Key insight:** dynamics (integration) should run on a *continuous, uniform* scale — TT or TAI.
Never integrate on UTC; a leap second inserts a discontinuity into your independent variable.
Earth *rotation* (needed for ECI↔ECEF) depends on UT1, not TT. The difference (ΔUT1, up to
0.9 s) corresponds to ~400 m of position error on the ground.

### Representations

- **Julian Date (JD):** days since 4713 BC. ~2.46e6 today. In float64 this leaves ~10 µs
  resolution — usually fine, but for precise work people split it into two floats
  (`jd1 + jd2`) to keep precision.
- **Modified Julian Date (MJD):** `JD − 2400000.5`. Smaller number, better conditioned.
- **J2000 epoch:** 2000-01-01 12:00:00 TT = JD 2451545.0. The reference for most frames.
- **Seconds since epoch:** what your integrator should actually use internally.

**What you'll implement:** an `Epoch` type that stores a continuous scale (e.g. seconds since
J2000 TT) and converts to/from UTC calendar dates and Julian dates. Do this once, early.

---

## 2. Reference frames

A vector `[x, y, z]` is meaningless without knowing the frame. This is the single most common
source of bugs in this kind of code.

### The frames you need

- **Inertial (ECI):** non-rotating, origin at Earth's centre. Newton's laws hold here, so
  this is where you integrate. Practical versions:
  - **GCRF** — the modern standard (Geocentric Celestial Reference Frame).
  - **J2000 / EME2000** — mean equator and equinox of J2000. Differs from GCRF by ~20 mas.
  - For a learning project, treating them as identical is fine. Just be explicit.
- **Earth-fixed (ECEF / ITRF):** rotates with Earth. Origin at centre, z through the pole,
  x through the Greenwich meridian. Use for: ground stations, geodetic lat/lon/alt, gravity
  field coefficients, atmosphere co-rotation.
- **Perifocal (PQW):** in the orbit plane, x toward perigee. Handy for orbital-element math.
- **RIC / RSW / LVLH:** Radial–In-track–Cross-track, attached to the satellite. Use for
  expressing orbit *errors*, relative motion, and thrust directions. In-track error dominates
  in practice, which is why this frame is the right place to look at accuracy.
- **SEZ / topocentric:** South–East–Zenith, at a ground station. Use for azimuth/elevation
  and access calculations.
- **Body frame:** fixed to the spacecraft structure. Where sensors, actuators, and the
  inertia tensor live.

### ECI ↔ ECEF

The rigorous transformation (IAU 2006/2000A) is a chain of four rotations:

```
ITRF → polar motion → Earth rotation angle → nutation → precession → GCRF
```

- **Precession/nutation:** the pole wanders relative to the stars (26,000-year precession,
  plus 18.6-year nutation). Slow, well modelled by series expansions.
- **Earth rotation angle (ERA/GMST):** the big one, 360°/sidereal day.
  ω_earth = 7.2921159e-5 rad/s. A **sidereal day is 23h56m04s**, not 24h.
- **Polar motion:** metre-level wobble of the rotation axis. Measured, not predicted;
  comes from IERS Earth Orientation Parameter files.

**Practical advice:** start with rotation about z by GMST only. That's accurate to ~arcseconds,
which is plenty until you're doing precision orbit determination. Add the rest later, or call
a library (`erfa` / `astropy`) for it.

### Naming discipline

Adopt a convention and never break it: `r_eci`, `v_ecef`, `q_body_from_eci`. A rotation named
`R_A_from_B` composes readably: `R_A_from_C = R_A_from_B @ R_B_from_C`. This one habit will
save you hours.

---

## 3. The two-body problem

The foundation. One point mass orbiting another, no other forces.

### The equation

```
r̈ = −μ r / |r|³        with  μ = GM
```

Earth: μ = 3.986004418e14 m³/s². Note you use **μ**, never G and M separately — μ is measured
far more precisely (to ~9 digits) than either factor alone.

### Conserved quantities

These are your test oracles. In a pure two-body problem all three are exactly constant:

- **Specific energy** (vis-viva): `ε = v²/2 − μ/r = −μ/(2a)`
  → **`v² = μ(2/r − 1/a)`**, the single most useful equation in astrodynamics.
- **Specific angular momentum:** `h = r × v` (a vector — its direction fixes the orbit plane).
- **Eccentricity vector:** `e = (v × h)/μ − r̂`. Points at perigee, magnitude = eccentricity.

### Classical orbital elements (Keplerian elements)

Six numbers that fully describe an orbit, equivalent to the six numbers in `(r, v)`:

| Element | Symbol | Meaning |
|---|---|---|
| Semi-major axis | a | Size (sets the period and energy) |
| Eccentricity | e | Shape (0 = circle, <1 ellipse, 1 parabola, >1 hyperbola) |
| Inclination | i | Tilt of the orbit plane vs equator |
| RAAN | Ω | Where the orbit plane crosses the equator going north |
| Argument of perigee | ω | Orientation of the ellipse within its plane |
| True anomaly | ν | Where the satellite is right now, along the orbit |

Five are geometry (constant in two-body); only ν changes with time.

**Degenerate cases matter:** for a circular orbit ω and ν are undefined individually; for an
equatorial orbit Ω is undefined. Real code needs the alternative element sets
(equinoctial elements) or careful special-casing. This will bite you.

### Anomalies and Kepler's equation

Position along the orbit has three parameterizations:

- **True anomaly ν** — the actual geometric angle from perigee.
- **Eccentric anomaly E** — a geometric construction on the circumscribed circle.
- **Mean anomaly M** — a *fictitious* angle that increases linearly with time: `M = n(t − t_p)`,
  where `n = √(μ/a³)` is the mean motion.

Linking them: **Kepler's equation, `M = E − e·sin E`**. It's transcendental — no closed-form
inverse. Solving E from M requires Newton–Raphson iteration. Implementing this is a great
small exercise and teaches you about convergence for high eccentricity (naive Newton fails
near e→1; you need a better initial guess).

### Numbers worth memorizing

- LEO at 400 km: v ≈ 7.67 km/s, period ≈ 92.6 min
- GEO: r = 42,164 km (altitude 35,786 km), period = 1 sidereal day
- Escape velocity = √2 × circular velocity
- Earth equatorial radius 6378.137 km; mean radius 6371 km (**know which one your formula wants**)

---

## 4. Perturbations

Real orbits aren't two-body. Everything below is added to the two-body acceleration.
Rough magnitudes at LEO, relative to the main term (~8.7 m/s²):

| Perturbation | Relative size at LEO |
|---|---|
| Two-body | 1 |
| J2 (oblateness) | ~1e-3 |
| Higher-order gravity | 1e-6 … 1e-9 |
| Atmospheric drag | 1e-7 … 1e-5 (huge variation) |
| Moon / Sun third-body | ~1e-8 |
| Solar radiation pressure | ~1e-8 |
| Solid/ocean tides, relativity | 1e-9 and below |

### 4.1 Non-spherical gravity

Earth isn't a sphere. Its potential is expanded in **spherical harmonics**:

```
U = (μ/r) [ 1 + Σ_n Σ_m (Re/r)^n P_nm(sin φ) (C_nm cos mλ + S_nm sin mλ) ]
```

- **Zonal terms (m=0)** depend only on latitude. **J2 = −C20 = 1.08263e-3** — the equatorial
  bulge, and by far the largest perturbation. It is *1000× larger* than everything else combined.
- **Tesseral/sectoral terms** depend on longitude → you need ECEF, and thus Earth rotation.
- Models: EGM96, EGM2008 (degree 2190). `pyshtools` — which you've already imported — provides
  these coefficients.

**Physical consequences of J2** (these are why it matters, and are great validation targets):

- **Nodal regression:** `dΩ/dt = −(3/2) n J2 (Re/p)² cos i`. The orbit plane precesses.
  For the ISS this is about **−5°/day**.
- **Sun-synchronous orbits** exploit this: pick i ≈ 98° (retrograde) so the regression exactly
  matches Earth's 0.9856°/day motion around the Sun → the satellite crosses the equator at the
  same local solar time every pass. Essential for Earth observation.
- **Apsidal rotation:** `dω/dt = (3/4) n J2 (Re/p)² (5cos²i − 1)`. This is zero at the
  **critical inclination i = 63.4°**, which is why Molniya orbits use it — perigee stays put.

**What you'll implement:** start with J2 in closed form (a short explicit formula, easy to test
against the regression rate above), then generalize to an N×N field later.

### 4.2 Atmospheric drag

```
a_drag = −(1/2) ρ (Cd·A/m) |v_rel| v_rel
```

- **Ballistic coefficient** `B = m/(Cd·A)` — the single number characterizing drag
  susceptibility. High B = dense/streamlined = decays slowly.
- **`v_rel = v − ω_earth × r`** — velocity relative to the *co-rotating* atmosphere. At LEO the
  rotation term is ~400 m/s vs 7700 m/s orbital, so ignoring it is a ~5% drag error.
- **Cd ≈ 2.2** for compact bodies in free-molecular flow. Note this is *not* the ~1 you'd
  expect from aerodynamics — at these altitudes molecules don't form a continuum; they hit
  and re-emit individually. This is **free-molecular flow**, regime set by the Knudsen number.
- **Density models**, in increasing fidelity:
  1. Single exponential (what you have). Accurate over a narrow band only.
  2. Piecewise-exponential tables (Vallado App. B) — good to a factor of ~2 over 0–1000 km.
  3. NRLMSISE-00 / JB2008 — depend on solar flux (F10.7) and geomagnetic index (Ap).
- **Drag is the least predictable force in the whole model.** Density at 400 km varies by an
  order of magnitude over the 11-year solar cycle. Don't chase precision elsewhere while using
  a crude atmosphere.
- **Effect:** drag is non-conservative — it removes energy, so `a` shrinks. Counter-intuitively
  the satellite *speeds up* (lower orbit = faster). Decay is slow, then suddenly catastrophic.

### 4.3 Third-body gravity

The Moon and Sun pull on both the satellite and Earth; only the *difference* matters:

```
a = μ_3 [ (r_3 − r)/|r_3 − r|³ − r_3/|r_3|³ ]
```

Note the second term. Writing only the first is a classic bug — it gives an absurdly large
force. Numerically the two terms nearly cancel, so this expression suffers catastrophic
cancellation; there are reformulations (Battin's f(q) function) that avoid it.

Requires **planetary ephemerides**: JPL DE430/DE440 kernels, read via SPICE (`spiceypy`) or
`astropy`. Negligible at LEO, dominant for GEO station-keeping and anything cislunar.

### 4.4 Solar radiation pressure (SRP)

Photons carry momentum. At 1 AU, `P = 4.56e-6 N/m²`.

```
a_srp = −ν · P · Cr · (A/m) · r̂_sun · (1 AU / d_sun)²
```

- **Cr** is the reflectivity coefficient: 1 = fully absorbing, 2 = perfect specular reflector.
- **ν is the shadow function** — 0 in umbra, 1 in sunlight, fractional in penumbra. Computing
  it is a nice geometry exercise: the cheap version is a cylindrical shadow, the better version
  is a conical umbra/penumbra model.
- Entering and leaving eclipse causes a *discontinuity* in acceleration. Adaptive integrators
  hate this — it's a good motivation for **event detection** (§5.4).

### 4.5 The rest

Relativistic corrections, solid Earth tides, ocean tides, Earth albedo/IR radiation,
thermal re-radiation (the Yarkovsky effect). Only relevant for cm-level orbit determination.
Know they exist; skip them.

---

## 5. Numerical integration

You have `ṙ = v`, `v̇ = a(t, r, v)`. Turn that into a trajectory.

### 5.1 Formulations

- **Cowell's method:** integrate the Cartesian state directly, with total acceleration.
  Simple, general, what you should build. Downside: the integrator wastes effort re-deriving
  the Keplerian motion it already "knows".
- **Encke's method:** integrate only the *deviation* from a reference Kepler orbit. Larger
  steps possible, but you must periodically "rectify" the reference.
- **Variation of parameters (Gauss/Lagrange planetary equations):** integrate the orbital
  *elements*, which change slowly. Excellent for long-term studies, and the natural language
  for analytic theory.

### 5.2 Integrators

- **Euler:** don't. First-order, unstable for oscillatory problems. Useful only to demonstrate
  how bad it is.
- **RK4:** fixed-step, 4th order, 4 evaluations/step. Write this yourself — it's ~15 lines and
  understanding the intermediate stages is worth it.
- **Adaptive RK (RKF45, Dormand–Prince RK45/DOP853):** estimates local error from two
  embedded solutions of different order, adjusts step size to hold error under a tolerance.
  `scipy.integrate.solve_ivp` gives you these free. DOP853 is the workhorse for orbits.
- **Multistep (Adams–Bashforth–Moulton, Gauss–Jackson):** reuse past evaluations, so very few
  force evaluations per step. **Gauss–Jackson** is the classic choice for precision orbit
  propagation — it's a second-order-ODE method that exploits the fact that acceleration doesn't
  depend on velocity (mostly).
- **Symplectic (leapfrog/Verlet, Yoshida):** preserve the geometric structure of Hamiltonian
  systems. Energy error stays *bounded and oscillating* instead of drifting secularly, even
  though instantaneous accuracy is lower. Ideal for million-orbit studies; incompatible with
  non-conservative forces like drag.

### 5.3 Error concepts

- **Local truncation error** (one step) vs **global error** (accumulated). A 4th-order method
  has O(h⁵) local, O(h⁴) global error.
- **Round-off floor:** shrinking h forever doesn't help. Below some h, float64 round-off
  dominates and error *increases*. There's an optimal step size.
- **Stiffness:** widely separated timescales in one system. Orbits are generally non-stiff;
  attitude dynamics with fast wheels can become stiff.
- **`rtol` vs `atol`:** relative vs absolute tolerance. With positions ~1e7 m and velocities
  ~1e3 m/s in one state vector, a single `atol` is wrong for both — use per-component `atol`
  or non-dimensionalize.

### 5.4 Event detection

"When does it cross the equator / enter eclipse / reach perigee / hit 100 km altitude?"
Formulate each as a scalar function g(t, state) whose **zero crossing** is the event, then
root-find (Brent) on the integrator's **dense output** (continuous interpolant). `solve_ivp`
supports this directly via `events=`. Doing it by scanning output samples is both slower and
less accurate — learn the proper way.

### 5.5 Canonical units

Rescale so μ = 1, distance unit = Earth radius, and derived time unit ≈ 806 s. Numbers become
O(1), conditioning improves, and tolerances become meaningful. Common in serious propagators.

---

## 6. Attitude dynamics (if you go 6-DOF)

Orbit answers *where*; attitude answers *which way is it pointing*. Mathematically it's a
different beast — rotations form the group SO(3), which is not a vector space, and that's
the source of every difficulty here.

### Representations

| Representation | Params | Pros | Cons |
|---|---|---|---|
| **DCM / rotation matrix** | 9 | No singularities, direct use | Redundant, drifts from orthonormality |
| **Euler angles** | 3 | Intuitive | **Gimbal lock** — singular at 90° |
| **Quaternion** | 4 | No singularity, cheap, good for integration | Double cover (q and −q are the same rotation), unit-norm constraint |
| **Modified Rodrigues Params** | 3 | Minimal, no singularity until 360° | Needs shadow-set switching |

**Quaternions are the standard choice.** Understand: Hamilton vs JPL convention (they differ in
sign of the vector part — a real, widespread source of bugs; pick one and document it),
quaternion multiplication as rotation composition, and renormalization after each step.

### Equations of motion

- **Kinematics:** `q̇ = ½ q ⊗ ω` — how orientation evolves given angular rate.
- **Dynamics (Euler's equation):** `I ω̇ + ω × (I ω) = M`
  The `ω × Iω` gyroscopic term is why rotation is non-intuitive: spin about the
  intermediate-inertia axis is unstable (the "tennis racket theorem").
- **Environmental torques:** gravity gradient (dominant in LEO for elongated bodies), magnetic
  dipole residual, aerodynamic, SRP. All scale differently with altitude.

### ADCS (Attitude Determination and Control)

- **Sensors:** star tracker (arcsec-accurate, slow, blinded by Sun/Earth), sun sensor,
  magnetometer, gyroscope (accurate short-term, drifts — model **bias random walk**, not just
  white noise), GPS receiver.
- **Actuators:** reaction wheels (precise, but **saturate** — need momentum dumping),
  magnetorquers (cheap, only torque perpendicular to B, LEO only), thrusters (fast, finite fuel),
  control moment gyros.
- **Determination:** static methods (TRIAD, QUEST/Davenport's q-method) from two vector
  observations; recursive estimation via the **Multiplicative Extended Kalman Filter (MEKF)** —
  multiplicative because you can't add quaternions, so the filter estimates a small error
  rotation instead.
- **Control:** B-dot detumbling after deployment, quaternion-feedback PD for pointing,
  momentum management. This is where control theory enters — stability, bandwidth,
  discretization of a continuous controller at your sampling rate.

---

## 7. Mission-level concepts

If you go the constellation/mission route:

- **Ground station access:** convert satellite ECI → ECEF → topocentric SEZ at the station,
  compute elevation, compare against a mask (typically 5–10°). Access windows are an
  event-detection problem (§5.4).
- **Ground track:** sub-satellite point over time. Its westward drift per orbit = Earth's
  rotation during one period. **Repeat ground tracks** occur when the period is a rational
  fraction of a day.
- **Coverage & revisit time:** what fraction of Earth you see, how often. Drives constellation
  design (Walker constellations parameterized as i: T/P/F).
- **Link budget:** `Received power = EIRP − free-space path loss + G_rx − losses`, with
  `FSPL(dB) = 20 log₁₀(4πd/λ)`. Compare achieved Eb/N0 against what the modulation needs, with
  margin. Sets antenna size and data rate.
- **Power budget:** solar array output × cosine of incidence angle × eclipse duty cycle vs
  load. Battery depth-of-discharge limits.
- **Thermal:** radiative balance — absorbed solar + albedo + Earth IR + internal dissipation =
  emitted IR. Nodal (lumped-mass) models.
- **Δv budget and manoeuvres:** the **rocket equation** `Δv = Isp·g₀·ln(m0/mf)`; Hohmann
  transfers, plane changes (brutally expensive — Δv = 2v·sin(Δi/2)), station-keeping,
  end-of-life deorbit.

---

## 8. Software architecture concepts

This is half the value of the project. The physics is well documented; good structure is what
separates a script from a simulator.

### Core patterns

- **Strategy / plugin force models.** Every perturbation implements the same interface
  `acceleration(t, state) -> np.ndarray`. The propagator sums a *list* of them, knowing nothing
  about their internals. Adding SRP becomes a new class plus a config line, not a code edit.
- **Dependency inversion.** The propagator depends on the *interface*, not on `J2Gravity`.
  This is what makes each force independently testable.
- **Separate model from data.** `Atmosphere` knows planets. `Spacecraft` knows mass and area.
  `DragForce` composes both. Don't pass spacecraft mass into an atmosphere object
  (your current `atmosphere.py` does this — it's the main structural thing to fix).
- **State vector layout.** Decide what's in the state and in what order: `[r(3), v(3)]`, later
  `[r, v, q(4), ω(3), m]`. Wrap it in a class with named accessors rather than remembering
  that index 7 is the quaternion's scalar part.
- **Configuration over code.** Scenarios (epoch, initial state, spacecraft, enabled forces,
  tolerances) belong in YAML/JSON, not in Python. You already started this with `planets.json`.
- **Units.** Pick SI internally, convert only at boundaries, and put units in every docstring
  and ideally every variable name. Optionally use `pint` for checked units — instructive, though
  it costs performance in hot loops.
- **Determinism and seeding.** Any noise (sensors, atmosphere) must come from an explicitly
  seeded RNG so runs reproduce exactly. Non-reproducible sims can't be debugged.

### Discrete/continuous co-simulation

The physics is continuous; the onboard software isn't. A flight computer runs at, say, 10 Hz.
So you need a scheduler: integrate continuously between control updates, hold actuator commands
constant across the interval, and sample sensors at their own rates. This is exactly how real
hardware-in-the-loop simulators are structured, and getting the architecture right here is a
genuinely interesting design problem.

### Testing

- **Unit tests per force model.** Point-mass gravity at a known position; J2 against a
  published value.
- **Analytic-solution tests.** Circular orbit stays circular. Kepler propagation matches the
  numerical result to tolerance.
- **Invariant tests.** Energy and angular momentum conserved to `X` over N orbits in the
  conservative case. This catches integrator bugs *and* force-model sign errors.
- **Known-secular-rate tests.** J2 nodal regression matches the analytic formula within a few
  percent. This is the single best test in the whole project — it validates force model,
  integrator, and frames simultaneously.
- **Reference comparison.** Propagate the same scenario in GMAT, Orekit, or `poliastro`/`astropy`
  and diff. Differences in the RIC frame tell you *what kind* of error you have.
- **Property-based testing** (`hypothesis`) for coordinate conversions: `elements → cartesian →
  elements` must round-trip for arbitrary valid inputs. This is how you find the degenerate-orbit
  bugs from §3.

---

## 9. Performance concepts

Only relevant once it's correct — but worth knowing what the levers are.

- **Where the time goes:** the force evaluation, called 4–13× per step, millions of steps.
  Spherical harmonics of high degree dominate everything else. Profile before optimizing
  (`cProfile`, `line_profiler`, `py-spy`).
- **Vectorization:** for constellations, propagate N satellites simultaneously with arrays
  shaped (N, 3) rather than looping. Turns Python-level loops into single NumPy calls.
- **Memory layout:** structure-of-arrays (separate `x`, `y`, `z` arrays) beats array-of-structs
  for vectorized work — better cache and SIMD behaviour.
- **JIT:** `numba.njit` on the force function often gives 10–100× with almost no code change,
  and is the highest-leverage single step available.
- **Native extensions:** rewriting the inner loop in C++/Rust with `pybind11`/`PyO3`. Worth it
  as a learning exercise in its own right.
- **Parallelism:** independent satellites/Monte-Carlo runs are embarrassingly parallel —
  `multiprocessing` or `joblib`. Threads won't help pure Python (GIL), but do help inside NumPy
  and released-GIL numba.
- **Algorithmic wins beat micro-optimization:** a better integrator that takes 10× fewer steps
  is worth more than making each step 2× faster.

---

## 10. Visualization concepts

- **Static plots (matplotlib):** ground tracks on a map projection, element histories, energy
  drift, RIC-frame error. Unglamorous and by far the most useful for debugging.
- **3D interactive:** `plotly`, `pyvista`, or `vispy` for orbit geometry.
  `Cesium`/`CesiumJS` (via `czml3`) is the industry-standard web globe.
- **Real-time rendering:** the key idea is decoupling — simulation time vs wall-clock time,
  with interpolation between computed states so the renderer can run at 60 fps while the
  propagator runs at whatever rate it likes. Don't couple your physics step to your frame rate.
- **Scale problem:** Earth radius 6.4e6 m rendered in float32 gives visible z-fighting and
  jitter. Solutions: logarithmic depth buffer, or origin-rebasing near the camera.
- **What to plot to find bugs:** energy vs time (integrator health), orbital elements vs time
  (secular vs periodic behaviour — J2 should show a linear Ω trend with small oscillations),
  and difference-vs-reference in RIC.

---

## Suggested learning order

Each step produces something runnable and testable.

1. **Time and frames.** `Epoch` class, ECI↔ECEF by GMST. Boring, foundational, do it first.
2. **Two-body + RK4.** Write your own integrator. Verify energy and angular momentum
   conservation. Reproduce a known ISS-like period.
3. **Orbital elements.** Cartesian ↔ Keplerian both directions, Kepler's equation solver.
   Round-trip property tests including the degenerate cases.
4. **The `ForceModel` abstraction.** Refactor gravity and drag into it. This is the
   architectural spine — do it before you have five force models to migrate.
5. **J2.** Validate against the analytic nodal-regression rate. This is your first real
   physics milestone.
6. **Swap in `solve_ivp`/DOP853.** Compare cost and accuracy vs your RK4 over 100 orbits.
   Learn what adaptive stepping buys you.
7. **Proper drag.** Co-rotating atmosphere, better density model. Watch an orbit decay.
8. **Events.** Eclipse entry/exit, ground station access, apogee/perigee crossings.
9. **Visualization.** Ground track and 3D view. Now the whole thing feels real.
10. **Then branch** toward whichever interests you most: 6-DOF attitude + ADCS, constellations
    and coverage, high-fidelity gravity and orbit determination, or a performance rewrite.

---

## References worth owning

- **Vallado, *Fundamentals of Astrodynamics and Applications*** — the practical bible.
  Algorithms are given in pseudocode ready to implement. If you buy one book, this one.
- **Curtis, *Orbital Mechanics for Engineering Students*** — gentler, good for first exposure.
- **Montenbruck & Gill, *Satellite Orbits*** — the reference for numerical methods and
  high-precision force models. Best treatment of integrators.
- **Markley & Crassidis, *Fundamentals of Spacecraft Attitude Determination and Control*** —
  the attitude reference.
- **Wertz, *Space Mission Engineering: The New SMAD*** — system/mission level.
- **Open-source to read (not copy):** Orekit (Java, exemplary architecture),
  `poliastro`/`hapsira` (Python), Basilisk (C++/Python, full 6-DOF spacecraft sim),
  GMAT (NASA, use it as a validation reference).
