import numpy as np
from .force_model import ForceModel

class Propagator:
    def __init__(self, forces: list[ForceModel], mu=None):
        self.forces = forces

    def derivatives(self, t, state):
        a = sum(f.acceleration(t, state) for f in self.forces)
        return np.concatenate([state.v, a])