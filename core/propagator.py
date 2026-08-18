"""Trajectory propagation."""

import numpy as np

from .force_model import ForceModel
from .state import State
from .integrators import rk4_step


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

    def propagate(self, t0, t1, y0, dt):
        """Integrate t0 -> t1 [s] with fixed step dt [s].

        y0 : (6,) initial state [m, m/s]
        Returns ts (N+1,) [s] and ys (N+1, 6), N = int((t1-t0)/dt).
        """
        n = int((t1 - t0)/dt)
        ts = np.linspace(t0, t0 + n*dt, n+1)
        ys = np.empty((n+1, 6))
        ys[0] = y0
        for k in range(n):
            ys[k+1] = rk4_step(self.derivatives, ts[k], ys[k], dt)
        return ts, ys
