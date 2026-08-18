"""Atmospheric drag."""

import numpy as np

from core import ForceModel


class Drag(ForceModel):
    """Aerodynamic drag from a co-rotating exponential atmosphere."""

    def __init__(self, atmosphere, spacecraft, planet_radius, omega):
        """atmosphere    : provides get_density(h) [kg/m^3]
        spacecraft    : provides mass [kg], area [m^2], cd [-]
        planet_radius : reference radius [m] for altitude (use the mean radius)
        omega         : rotation rate [rad/s] about +z
        """
        self.atmosphere = atmosphere
        self.spacecraft = spacecraft
        self.planet_radius = planet_radius
        self.omega = np.array([0.0, 0.0, float(omega)])
        self.bc = spacecraft.cd * spacecraft.area / spacecraft.mass

    def acceleration(self, t, state):
        """-0.5 * rho * bc * |v_rel| * v_rel -> (3,) [m/s^2].

        v_rel = v - omega x r. Returns zero above 1000 km altitude.
        """
        h = np.linalg.norm(state.r) - self.planet_radius

        if h > 1e6 :
            return np.zeros(3)

        v_rel = state.v - np.cross(self.omega, state.r)

        rho = self.atmosphere.get_density(h)
        v_norm = np.linalg.norm(v_rel)

        if v_norm == 0 :
            return np.zeros(3)

        return -0.5 * rho * self.bc * v_norm * v_rel
