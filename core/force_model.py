from abc import ABC, abstractmethod
import numpy as np
from .state import State

class ForceModel(ABC):
    @abstractmethod
    def acceleration(self, t: float, state: State) -> np.ndarray:
        """Acceleration contribution in m/s², in the state's frame."""

    def name(self):
        return type(self).__name__