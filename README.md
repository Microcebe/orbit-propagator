# Orbit propagator

Satellite orbit propagator in Python. Work in progress.

- Forces: point mass gravity, J2, atmospheric drag with an exponential atmosphere
- Integrators: fixed step RK4, or a SciPy solver (DOP853 by default)
- Conversion between Cartesian state and Keplerian elements
- Planet constants in `environment/planets.json`

`examples/scenarioj2.py` propagates an ISS-like orbit for 5 days and compares the RAAN and argument of perigee drift with the analytical J2 rates. `examples/scenario1.py` plots energy, the 3D orbit and the orbital elements.

## Tests

```
pip install -r requirements.txt
pytest
```
