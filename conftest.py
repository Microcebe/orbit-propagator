import pytest
import numpy as np
from environment.planets import Planet

@pytest.fixture

def earth():
    return Planet.load("earth")
@pytest.fixture
def earth_mu():
    return Planet.load("earth").mu

@pytest.fixture
def iss_state(earth):
    from core import State
    return State.from_elements(6778e3, 0.0005, np.radians(51.6), 0, 0, 0, earth.mu)
