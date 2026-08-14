import numpy as np
from .planets import AtmosphereParams
import pyshtools as pysh

class Atmosphere:
    def __init__(self, params: AtmosphereParams):

        self.rho_0 = params.rho_0
        self.h_0 = params.h_0
        self.scale_height = params.scale_height
        
    def get_density(self, h: float) -> float :
        """
        Calculates the atmospheric density given the altitude (h) using the barometric formula
        Formula : rho(h) = rho_0 * exp(- (h - h_0) / H), where 
        rho_0 : reference density at a specific baseline altitude (h_0)
        h_0 : baseline altitude
        H : scale height of the planet's atmosphere

        :param h: The satellite's current altitude
        """

        # If the satellite is below the surface, density is effectively at max (or crashed)
        return self.rho_0 * np.exp(-(h - self.h_0) / self.scale_height)        
    