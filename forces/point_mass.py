import numpy as np
from core.force_model import ForceModel

class PointMassGravity(ForceModel):
    def __init__(self, mu):
        
        self.mu = mu
        
    def acceleration(self, t, state):
        r = state.r
        return -self.mu * r / np.linalg.norm(r)**3