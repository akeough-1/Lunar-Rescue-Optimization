import numpy as np
import warnings

from helper_functions import cart_vector_norm

# preventing circular imports - only import for type checking
from typing import TYPE_CHECKING
if TYPE_CHECKING:
    from orbit_handler import Orbit

class Vehicle:
    def __init__(self, dV_capacity:float, orbit:Orbit):

        self.dV_capacity = dV_capacity
        self.dV_remaining = self.dV_capacity
        self.orbit = orbit

    def burn(self, dV:np.ndarray):
        """Modeled as an instantaneous velocity change from current position"""

        # verifies orbit inside vector_norm function
        dV_magnitude = cart_vector_norm(dV)
        if dV_magnitude > self.dV_remaining:
            warnings.warn(f"Warning, dV expended!", RuntimeWarning, stacklevel=2)

        self.dV_remaining -= dV_magnitude

        v1 = self.orbit.state_history[-1,3:]
        v2 = v1 + dV

        self.orbit.state_history[-1,3:] = v2

    def reset(self):
        self.dV_remaining = self.dV_capacity
        self.orbit.reset()