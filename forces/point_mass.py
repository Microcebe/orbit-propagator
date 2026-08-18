"""Point-mass (two-body) gravity."""

import numpy as np

from core.force_model import ForceModel


class PointMassGravity(ForceModel):
    """Gravity of a spherically symmetric central body."""

    def __init__(self, mu):
        """mu : GM [m^3/s^2]."""
        self.mu = mu

    def acceleration(self, t, state):
        """-mu * r / |r|^3 -> (3,) [m/s^2]."""
        r = state.r
        return -self.mu * r / np.linalg.norm(r)**3
