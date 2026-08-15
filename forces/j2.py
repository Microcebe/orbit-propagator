import numpy as np
from core import ForceModel

class J2Gravity(ForceModel):
    def __init__(self, mu, radius_equatorial, j2):
        self.mu = mu
        self.radius_equatorial = radius_equatorial
        self.j2 = j2

    def acceleration(self, t, state):
        r_norm = np.linalg.norm(state.r)
        k = self.j2 * self.mu * (self.radius_equatorial**2 / r_norm**5) * 3/2

        z2 = 5 * state.r[2]**2 / r_norm**2
        
        return -k * state.r * np.array([1 - z2, 1 - z2, 3 - z2])

    

