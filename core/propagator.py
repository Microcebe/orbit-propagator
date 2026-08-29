"""Trajectory propagation."""

import numpy as np

from .force_model import ForceModel
from .state import State


class Propagator:
    """Integrates the equations of motion under a list of ForceModels."""

    def __init__(self, forces: list[ForceModel]):
        """forces : list of ForceModel, summed at every evaluation."""
        self.forces = forces

    def derivatives(self, t, y):
        """t [s], y (6,) [m, m/s] -> (6,) [v, total acceleration]."""
        state = State(y[:3], y[3:], epoch=None, frame="ECI")
        a = sum(f.acceleration(t, state) for f in self.forces)
        return np.concatenate([y[3:], a])

    def propagate(self, t0, t1, y0, dt, integrator=None):
        """Integrate t0 -> t1 [s] with fixed step dt [s].

        y0 : (6,) initial state [m, m/s]
        Returns ts (N+1,) [s] and ys (N+1, 6), N = int((t1-t0)/dt).
        """
        return integrator.integrate(self.derivatives, t0, t1, y0, dt)
