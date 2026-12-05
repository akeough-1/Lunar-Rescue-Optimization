import numpy as np
from dataclasses import dataclass

from helper_functions import Bounds
from gravitational_bodies import Grav_Body

@dataclass
class Kepl_Params:
    a : float       # semi-major axis
    ecc : float     # eccentricity
    theta : float   # true anomaly
    raan : float    # right ascension of the ascending node
    incl : float    # inclination
    argp : float    # percienter anomaly

class Orbit:
    NUM_POINTS = 1e2
    THETA_BOUNDS = Bounds(0, 360)
    RAAN_BOUNDS = Bounds(0, 360)
    INCL_BOUNDS = Bounds(0, 90)
    ARGP_BOUNDS = Bounds(0, 360)

    @staticmethod
    def true2mean(theta : float) -> float:
        pass

    def _kep2cart(self) -> np.ndarray:
        pass

    def _generate_orbit(self) -> Kepl_Params:
        pass

    def __init__(self,
                 body : Grav_Body,
                 kepl_params : Kepl_Params|None = None,
                 ):

        if kepl_params is None:
            self.kepl_params = self._generate_orbit()
        else:
            self.kepl_params = kepl_params

        self.coordinates = self._kep2cart()

    def position2time(self,
                      theta1 : float,
                      theta2 : float,
                      ) -> float:
        
        pass

    def time2position(self,
                      theta1 : float,
                      transit_time : float,
                      ) -> float:

        pass

    def plot_orbit(self):
        pass