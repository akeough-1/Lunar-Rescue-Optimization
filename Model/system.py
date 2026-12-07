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
        self.target_separation : float|None = None #wait until lunar injection

    def _update_soi(self):
        """need a way to update which soi a vehicle is under"""

    def burn_interceptor(self,
                         time : float,
                         direction : tuple[float],
                         magnitude_m_s : float,
                         ):

        pass