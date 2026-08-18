"""Interface every perturbation implements."""

from abc import ABC, abstractmethod

import numpy as np

from .state import State


class ForceModel(ABC):
    """Base class for anything producing acceleration on the spacecraft."""

    @abstractmethod
    def acceleration(self, t: float, state: State) -> np.ndarray:
        """t [s], State -> (3,) acceleration [m/s^2], this model's share only."""

    def name(self):
        """Class name, as a string."""
        return type(self).__name__
