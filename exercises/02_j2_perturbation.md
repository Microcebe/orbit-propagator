# Exercise 2 — Adding a perturbation: Earth's oblateness (J2)

**Prerequisites:** Exercise 1 completed — a working two-body propagator with a `ForceModel`
interface, RK4 integrator, and verified `State` ↔ Keplerian element conversions.

**Estimated time:** 4–6 hours.

**Prior knowledge assumed:** Python (classes, inheritance, abstract base classes), NumPy array
operations, basic linear algebra. No prior astrodynamics required — the necessary physics is
given below.

---

## 1. Context

So far your simulator treats Earth as a point mass. The resulting orbit is a closed ellipse
that never changes: you could have computed it in closed form, and the numerical integration
told you nothing you didn't already know.

Earth is not a point mass. Its rotation flattens it — the equatorial radius exceeds the polar
radius by about 21 km. The gravitational effect of this bulge is called **J2**, and it is by
far the largest departure from point-mass gravity in Earth orbit: roughly 1000× larger than
every other perturbation combined.

J2 has a consequence that is both visible and practically important. It causes the orbital
plane to rotate slowly about Earth's axis — an effect called **nodal regression**. Unlike the
two-body problem, the perturbed motion has no closed-form solution, so the numerical result is
genuinely new information. However, *averaged* over many orbits, theory predicts the mean
rate of rotation exactly. That prediction is what you will verify.

---

## 2. Learning objectives

By the end of this exercise you should be able to:

1. Extend a simulation with a new physical model without modifying existing components,
   demonstrating the value of the abstract interface you built in Exercise 1.
2. Explain why a numerical result requires independent validation, and construct such a
   validation from an analytical prediction.
3. Distinguish *secular* (accumulating) from *periodic* (oscillating) behaviour in a time
   series, and extract a secular rate by linear regression.
4. Recognise and correct phase-wrapping artefacts in angular data.
5. Justify a claim about program correctness with quantitative evidence.

---

## 3. Background physics

### 3.1 The J2 acceleration

Earth's gravitational potential, truncated after the J2 term, produces an additional
acceleration on top of the point-mass term `−μr/|r|³`. In an Earth-centred inertial frame
whose z-axis lies along Earth's rotation axis, this acceleration is:

```
        3         Re²
k  =  ─── · J2 · μ ───
        2          r⁵

a_x  =  −k · x · (1 − 5z²/r²)
a_y  =  −k · y · (1 − 5z²/r²)
a_z  =  −k · z · (3 − 5z²/r²)
```

where `r = |r|`, `Re` is Earth's **equatorial** radius, and `J2 = 1.08262668e-3`
(dimensionless).

Note that the z-component carries a `3` where the others carry a `1`. This asymmetry *is* the
physics — the bulge pulls differently along the polar axis than within the equatorial plane.
A common implementation error is to use `1` in all three components; §6 explains how your
validation will detect this.

### 3.2 Why no coordinate transformation is required

J2 is a *zonal* term: the potential it describes depends on latitude but not on longitude, so
the field is symmetric about the rotation axis. Consequently the expression above is valid
directly in the inertial frame, and no Earth-fixed transformation is needed.

This is a special property of J2. Higher-order terms (J2,2 and beyond) do depend on longitude
and would require converting the position into an Earth-fixed frame at every evaluation.

### 3.3 The predicted nodal regression rate

Averaged over many orbits, first-order perturbation theory predicts that the right ascension
of the ascending node Ω drifts at a constant mean rate:

```
dΩ           3       ⎛ Re ⎞²
── =  −  ─── · n · J2 ⎜ ── ⎟  · cos i
dt           2       ⎝ p  ⎠
```

with mean motion `n = √(μ/a³)` and semi-latus rectum `p = a(1 − e²)`.

Two features are worth noting before you compute anything:

- The rate is proportional to `cos i`. It is therefore **negative for prograde orbits**
  (i < 90°), **zero for polar orbits** (i = 90°), and **positive for retrograde orbits**
  (i > 90°).
- The rate scales as `(Re/p)²`, so it is significant in low Earth orbit and negligible at
  geostationary altitude.

The argument of perigee ω drifts similarly:

```
dω        3       ⎛ Re ⎞²
── =    ─── · n · J2 ⎜ ── ⎟  · (5cos²i − 1)
dt        4       ⎝ p  ⎠
```

---

## 4. Tasks

### Task 1 — Element history plotting (~1 h)

Implement `plot_elements(ts, ys, mu, period=None)` in `plotting.py`. It must produce six
stacked subplots sharing a common time axis, showing `a, e, i, Ω, ω, ν` over the trajectory.

Requirements:

- Lengths displayed in kilometres, angles in degrees.
- The three angles that wrap (`Ω, ω, ν`) must be passed through `np.unwrap` **before**
  conversion to degrees. Explain in a comment why this is necessary.
- Time axis in orbital periods when `period` is supplied, otherwise in seconds.

**Checkpoint.** Run this on a two-body (gravity-only) trajectory. Five of the six elements
must be flat to within numerical noise; only ν may vary. If any other element drifts, stop —
the fault lies in Exercise 1, not in the code you are about to write, and you must resolve it
before continuing.

### Task 2 — The J2 force model (~1 h)

Implement `J2Gravity` in `forces/j2.py`, subclassing your existing `ForceModel`.

Requirements:

- The constructor takes `(mu, radius_equatorial, j2)` and stores them. It must not read
  configuration files or import planet data.
- `acceleration(t, state)` returns the J2 contribution **only** — not the total acceleration.
  The propagator sums contributions; a model that includes the point-mass term would double-count it.
- You must not modify `Propagator`, `ForceModel`, `State`, or any existing force model.
  If you find yourself needing to, your Exercise 1 interface was under-specified: document
  what you would change and why.

**Checkpoint.** At `r = [7000 km, 0, 0]` (equatorial), the J2 acceleration must be purely
radial and its magnitude approximately 1e-3 of the point-mass acceleration at the same point.
Verify this numerically before proceeding.

### Task 3 — Measuring the secular drift (~1.5 h)

Write `examples/scenario_j2.py`:

1. Configure an ISS-like orbit: `a = 6778 km`, `e = 0.0005`, `i = 51.6°`, all angles zero.
2. Propagate for 5 days with the force list `[PointMassGravity, J2Gravity]`, step 10 s.
3. Convert every state to orbital elements.
4. Unwrap Ω, fit a straight line with `np.polyfit(ts, raan_unwrapped, 1)`, and convert the
   slope to degrees per day.
5. Compute the analytical prediction from §3.3 and print both, with the relative difference.

**Success criterion:** the measured rate must agree with the prediction to within 2%.
The expected value is approximately **−5.0 °/day**.

Also report, from the same run:
- the peak-to-peak variation of `a` and `i` (these should oscillate but not drift), and
- the measured drift rate of ω, compared with the §3.3 prediction (≈ +3.74 °/day).

### Task 4 — Sun-synchronous orbits (~1 h)

A sun-synchronous orbit is one whose plane rotates at exactly the rate at which Earth orbits
the Sun, `360°/365.25 days = 0.9856 °/day`. Its orbital plane therefore maintains a fixed
orientation relative to the Sun, so the satellite crosses any given latitude at the same local
solar time on every pass — a property essential to Earth-observation missions.

1. From the formula in §3.3, derive the inclination that produces this rate at
   `a = 7178 km, e = 0.001`. Show your working.
2. Verify numerically, using the same measurement procedure as Task 3.
3. State the measured rate and compare it with 0.9856 °/day.

You should find an inclination near 98.6°, i.e. slightly retrograde. Explain in two or three
sentences why a *prograde* orbit cannot be sun-synchronous.

### Task 5 — Regression tests (~30 min)

Add to `tests/`:

- The nodal regression measurement from Task 3, asserted to within 5% (looser than the 2%
  target, so that the test is not brittle).
- A test asserting that with J2 enabled, `a` and `i` show no secular drift: fit a line to each
  and assert the slope is below a stated threshold.
- Confirm your Exercise 1 two-body tests still pass unchanged.

---

## 5. Deliverables

1. `forces/j2.py`
2. `plot_elements` in `plotting.py`
3. `examples/scenario_j2.py`, printing measured and predicted rates for Tasks 3 and 4
4. Tests from Task 5
5. `REPORT.md` (max 1 page) containing:
   - measured vs predicted dΩ/dt and dω/dt, with relative errors
   - the element-history plot for the ISS case
   - your derivation of the sun-synchronous inclination
   - the answer to the question in §7

---

## 6. Common failure modes

These are the errors this exercise is designed to expose. Each produces a characteristic
symptom.

| Symptom | Likely cause |
|---|---|
| Ω drifts at roughly the right magnitude but the wrong sign | `cos i` sign, or a rotation-matrix convention error in Exercise 1 |
| Ω shows sawtooth discontinuities; fit is meaningless | `np.unwrap` omitted |
| Measured rate is ~3× the prediction | J2 acceleration added on top of a second point-mass term (double-counting) |
| `a` drifts secularly | J2 implemented as a non-conservative force — check the `z` coefficient (3, not 1) |
| Rate is correct for i = 0 but wrong at 51.6° | The `(1 − 5z²/r²)` factor is mis-parenthesised |
| Everything is correct but ~0.2% off | Mean radius used in place of equatorial radius for `Re` |

Note that a plain visual inspection of the trajectory would reveal *none* of these. This is
the point of the exercise: a plot that "looks like an orbit" is not evidence of correctness.

---

## 7. Question for the report

Task 3 validates your implementation against a first-order analytical prediction. But that
prediction is itself an approximation — it is derived by averaging over one orbit and
discarding higher-order terms.

Given this, explain in one paragraph what your 2% agreement does and does not establish.
Specifically: if your measured rate had differed from the prediction by 1.5%, what would be
the possible explanations, and how would you distinguish between them?

---

## 8. Optional extensions

- **J3 and J4.** Extend to the next two zonal harmonics. J3 is the "pear-shape" term and
  produces a secular drift in eccentricity — a qualitatively different effect worth observing.
- **Frozen orbits.** At the critical inclination i = 63.435°, dω/dt = 0. Verify this
  numerically and explain its use in Molniya orbits.
- **Adaptive integration.** Replace RK4 with `scipy.integrate.solve_ivp` (DOP853) and compare
  the number of force evaluations required to achieve the same accuracy over 5 days.
- **Cross-validation.** Reproduce the same scenario in GMAT, Orekit, or `poliastro` and
  compare trajectories in the radial/in-track/cross-track frame.
