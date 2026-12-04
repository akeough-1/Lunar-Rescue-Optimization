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
    ecc : float
    raan : float

class Orbit:
    NUM_POINTS = 1e3
    THETA_BOUNDS = Bounds(0, 360)
    ARGP_BOUNDS = Bounds(0, 360)
    INCL_BOUNDS = Bounds(0, 90)
    RAAN_BOUNDS = Bounds(0, 360)

    def true2mean(self, theta : float) -> float:
        """Converts the true anomaly (theta, deg) of an orbit to the mean anolmaly (M, rad). Returns mean anomaly"""

        theta_rad = np.deg2rad(theta)
        ecc = self.kepl_params.ecc

        if ecc == 0:    # circle
            E = theta_rad

        elif ecc < 1:   # ellipse
            E = 2*np.atan(np.sqrt((1-ecc)/(1+ecc)) * np.tan(theta_rad/2))

        elif ecc == 1:  # parabola
            E = np.tan(theta_rad/2)

        else:           # hyperbola
            E = np.real(2*np.atanh(np.sqrt((ecc-1)/(1+ecc)) * np.tan(theta_rad/2)))

        # correct for negative radians
        if E < 0:
            E = E + 2*np.pi

        if ecc < 1:     # circle
            M = E - ecc*np.sin(E)

        elif ecc == 1:  # parabola
            M = (E + E**3/3)/2

        else:           # hyperbola
            M = np.real(ecc*np.sinh(E) - E)

        if M < 0:
            M += 2*np.pi

        return M

    def mean2true(self, M : float) -> float:
        """converts the mean anomaly (M, rad) to true anomaly (theta, deg). Returns true anomaly"""

        ecc = self.kepl_params.ecc

        if ecc < 1: # circle
            if M < np.pi:
                E0 = M + ecc/2
            else:
                E0 = M - ecc/2

            E1 = E0 + 1

            E_res = E0
            while abs(E1 - E_res) > 1e-4:
                E_res = E0
                E1 = E0 - (E0 - ecc*np.sin(E0) - M)/(1 - ecc*np.cos(E0))
                E0 = E1

            E = E1

        elif ecc == 1: # parabola
            z = (3*M + np.sqrt(1 + (3*M)**2))**(1/3)
            E = z - 1/z

        else: # hyperbola
            E0 = M
            E1 = E0 + 1

            E_res = E0
            while abs(E1 - E_res) > 1e-4:
                E_res = E0
                E1 = E0 - (ecc*np.sinh(E0) - E0 - M)/(ecc*np.cosh(E0) - 1)
                E0 = E1

            E = E1

        if ecc == 0:
            theta_rad = E

        elif ecc < 1:
            theta_rad = 2*np.atan(np.sqrt((1+ecc)/(1-ecc)) * np.tan(E/2))

        elif ecc == 1:
            theta_rad = 2*np.atan(E)

        else:
            theta_rad = 2*np.atan(np.sqrt((1+ecc)/(ecc-1)) * np.tanh(E/2))

        if theta_rad < 0:
            theta_rad += 2*np.pi

        return np.rad2deg(theta_rad)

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