import numpy as np
import warnings

from helper_functions import cart_vector_norm
from orbit_calculator import Orbit

class Vehicle:
    def __init__(self, dV_capacity:float, orbit : Orbit):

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

        v1 = self.orbit.current_state[3:]
        v2 = v1 + dV

        self.orbit.current_state[3:] = v2

if __name__ == "__main__":
    from orbit_calculator import Earth, Kepl_Params, Moon

    untitled_spacecraft = Vehicle(100, Orbit(Moon, Kepl_Params(1e7, 0, 50, 50.0, 0.0, 90)))
    untitled_spacecraft.orbit.update_position(2e5)
    untitled_spacecraft.burn(np.array([0,1000,0]))
    untitled_spacecraft.orbit.update_position(2e5)