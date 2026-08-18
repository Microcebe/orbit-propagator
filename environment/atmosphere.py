"""Atmospheric density model."""

import numpy as np

from .planets import AtmosphereParams


class Atmosphere:
    """Exponential (barometric) density model."""

    def __init__(self, params: AtmosphereParams):
        """params : AtmosphereParams, from Planet.atmosphere."""
        self.rho_0 = params.rho_0
        self.h_0 = params.h_0
        self.scale_height = params.scale_height

    def get_density(self, h: float) -> float:
        """rho(h) = rho_0 * exp(-(h - h_0) / H).

        h : altitude [m]. Returns density [kg/m^3].
        """
        return self.rho_0 * np.exp(-(h - self.h_0) / self.scale_height)
