import pytest
import numpy as np

import environment
from core import State
from helpers import v_circ

MU = environment.Planet.load("earth").mu

@pytest.mark.parametrize("a, e, i, raan, argp, nu", [
    (7000e3, 0.01,   0.9, 0.5, 1.0, 2.0),
    (6778e3, 0.0005, np.radians(51.6), 0.0, 0.0, 0.0),
    (42164e3, 0.001, 0.1, 3.0, 1.5, 4.0),
    (26554e3, 0.74,  np.radians(63.4), 1.0, np.radians(270), 0.5),
])


def test_to_from_elements(a, e, i, raan, argp, nu):
    s = State.from_elements(a, e, i, raan, argp, nu, MU)
    out = s.to_elements(MU)
    assert out == pytest.approx((a, e, i, raan, argp, nu,), rel=1e-9)

@pytest.mark.parametrize("r, v", [
    (v_circ(MU, 7000e3, 0)),
    (v_circ(MU, 6778e3, 0)),
    (v_circ(MU, 7000e3, 0.9)),
    (v_circ(MU, 6778e3, 0.9)),
])

def test_circular_orbit(r,v, earth):
    s = State(r, v, epoch=None, frame="ECI")
    els = s.to_elements(MU)
    assert els[1] == pytest.approx(0.0, rel=1e-9)

    out = State.from_elements(els[0], els[1], els[2], els[3], els[4], els[5], MU, epoch=None, frame="ECI")
    v_norm = np.linalg.norm(out.v)
    assert v_norm == pytest.approx(np.sqrt(MU/els[0]), rel=1e-9)