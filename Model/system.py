import numpy as np
from enum import Enum

class Bounds:
    def __init__(self, min : float, max : float):
        self.min = min
        self.max = max


def cart_vector_norm(vector : np.ndarray) -> float:
    if np.shape(vector) != (1,3):
        raise ValueError("Incorrect shape of cartesian vector")

    norm = float(np.sqrt(vector[0]**2 + vector[1]**2 + vector[2]**2))

    return norm
            

class Space_Object:
    # check all of these values from the textbook
    # use textbook over Google result always for consistency
    GRAV_CONST = 6.6743e-11
    MASS_SUN = 1.9885e30

    def __init__(self,
                 mass_kg : float,
                 radius_km : float,
                 central_semi_major_km : float,
                 atmosphere_alt : float|None = None,
                 ):

        self.mass = mass_kg
        self.rad = radius_km*1000

        self.mu = self.mass * self.GRAV_CONST
        self.soi = central_semi_major_km*(self.mass/self.MASS_SUN)**0.2

        if atmosphere_alt is None:
            min = self.rad
        else:
            min = self.rad + atmosphere_alt
        max = self.soi

        self.altitude_bounds = Bounds(min, max)

class Kepl_Params(Enum):
    theta : float
    argp : float
    incl : float
    raan : float

class Orbit:
    NUM_POINTS = 1e3
    THETA_BOUNDS = Bounds(0, 360)
    ARGP_BOUNDS = Bounds(0, 360)
    INCL_BOUNDS = Bounds(0, 90)
    RAAN_BOUNDS = Bounds(0, 360)

    @staticmethod
    def true2mean(theta : float) -> float:
        pass

    def _kep2cart(self) -> np.ndarray:
        pass

    def _generate_orbit(self) -> Kepl_Params:
        pass

    def __init__(self,
                 body : Space_Object,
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

class Vehicle:
    def __init__(self,
                 dry_mass_kg : float,
                 thrust_kN : float,
                 initial_fuel_kg : float,
                 fuel_cons_rate_kg_kN : float,
                 orbit : Orbit,
                 ):

        self.thrust = thrust_kN*1000
        self.mass = dry_mass_kg + initial_fuel_kg
        self.cons_rate = fuel_cons_rate_kg_kN #idk if this is feasible
        self.orbit = orbit

        self.location : np.ndarray = orbit.coordinates[0,:]

    def burn(self,
             magnitude_m_s : float,
             direction : tuple[float],
             ):
        pass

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

    def burn_interceptor(self,
                         time : float,
                         direction : tuple[float],
                         magnitude_m_s : float,
                         ):

        pass