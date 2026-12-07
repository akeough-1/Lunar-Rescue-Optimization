import numpy as np

from helper_functions import Bounds, cart_vector_norm
from orbit_calculator import Orbit, Grav_Body
from vehicle_handler import Vehicle

class System:

    def __init__(self,
                 interceptor : Vehicle,
                 target : Vehicle,
                 ):
        """Class to communicate between system classes and MDO classes"""

        self.interceptor = interceptor
        self.target = target

        self.time_elapsed = 0.0
        self.target_separation = self._calculate_separation()

    def _calculate_separation(self) -> float:
        disp = self.target.orbit.universal_history[-1,:3] - self.interceptor.orbit.universal_history[-1,:3]
        return cart_vector_norm(disp)

    def _update_soi(self):
        """need a way to update which soi a vehicle is under"""

    def burn_interceptor(self,
                         time : float,
                         direction : tuple[float],
                         magnitude_m_s : float,
                         ):

        pass

if __name__ == "__main__":
    from orbit_calculator import Earth

    target = Vehicle(10, 5, 0, 0, Orbit(Earth))
    target.orbit.update_position(5e6)
    target.orbit.plot(0)