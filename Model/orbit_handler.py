import numpy as np
import warnings
from dataclasses import dataclass
from random import randint
from mpl_toolkits.mplot3d import Axes3D

from helper_functions import Bounds, BoundsInt, cart_vector_norm
from system import System

@dataclass
class Kepl_Params:
    a : float       # semi-major axis
    ecc : float     # eccentricity
    incl : float    # inclination
    raan : float    # right ascension of the ascending node
    argp : float    # percienter anomaly
    theta : float   # true anomaly

class Orbit:
    ECC_BOUNDS = BoundsInt(1, 5)
    THETA_BOUNDS = BoundsInt(0, 359)
    RAAN_BOUNDS = BoundsInt(0, 359)
    INCL_BOUNDS = BoundsInt(0, 89)
    ARGP_BOUNDS = BoundsInt(0, 359)

    def __init__(self,
                 system : System,
                 central_body : Grav_Body,
                 kepl_params : Kepl_Params|None = None,
                 ):
        """Make sure to use system.<central_body> for central_body"""

        warnings.simplefilter("default", RuntimeWarning)

        self.system = system
        
        self.central_body = central_body

        if kepl_params is None:
            self.kepl_params = self._generate_random()
        else:
            self.kepl_params = kepl_params
            if self.kepl_params.ecc >= 1.0:
                raise ValueError("Warning, orbit must be circular or elliptical at initialization")

        self.reset()

    def __repr__(self):
        out = ""
        for atr in self.__dict__:
            out += f"{atr} = {getattr(self,atr)}\n"
        return out

    def reset(self, body_mu:float=0):
        self.initial_state = self._kep2cart(body_mu) + self.central_body.initial_state
        self.state_history = np.zeros((1,6))
        self.state_history[-1, :] = self.initial_state

    def orbit_min_max(self) -> Bounds:
        path = self.state_history[:,:3]
        min = cart_vector_norm(path[0,:])
        max = min
        for row in path[1:,:]:
            row_norm = cart_vector_norm(row)
            if row_norm < min:
                min = row_norm

            if row_norm > max:
                max = row_norm

        return Bounds(min, max)

    def _generate_random(self) -> Kepl_Params:
        # placeholder values to force loop entry
        ecc = 0.0
        a_range = BoundsInt(min = 0, max = 0)

        ecc = randint(self.ECC_BOUNDS.min, self.ECC_BOUNDS.max)/10.0

        a_range.max = int(self.central_body.altitude_bounds.max/(1 + ecc))
        a_range.min = int(self.central_body.altitude_bounds.min/(1 - ecc))

        a = randint(a_range.min, a_range.max)

        theta = randint(self.THETA_BOUNDS.min, self.THETA_BOUNDS.max)
        argp = randint(self.ARGP_BOUNDS.min, self.ARGP_BOUNDS.max)
        incl = randint(self.INCL_BOUNDS.min, self.INCL_BOUNDS.max)
        raan = randint(self.RAAN_BOUNDS.min, self.RAAN_BOUNDS.max)

        return Kepl_Params(a, ecc, theta, raan, incl, argp)

    def _kep2cart(self, body_mu:float=0, theta_override : float|None = None) -> np.ndarray:
        a = self.kepl_params.a
        ecc = self.kepl_params.ecc
        incl = np.deg2rad(self.kepl_params.incl)
        raan = np.deg2rad(self.kepl_params.raan)
        argp = np.deg2rad(self.kepl_params.argp)

        if theta_override is None:
            theta = np.deg2rad(self.kepl_params.theta)

        else:
            theta = np.deg2rad(theta_override)

        mu = self.central_body.mu + body_mu

        p = a*(1 - ecc**2)
        r = p/(1 + ecc*np.cos(theta))

        # unit position/velocity
        r_e = r*np.cos(theta)
        r_p = r*np.sin(theta)
        r_k = 0.0

        v_e = -np.sqrt(mu/p) * np.sin(theta)
        v_p = np.sqrt(mu/p) * (ecc + np.cos(theta))
        v_k = 0.0

        kep_pos = np.array([[r_e, r_p, r_k]]).T
        kep_vel = np.array([[v_e, v_p, v_k]]).T

        rotation_matrix = np.array([[np.cos(argp)*np.cos(raan)-np.sin(argp)*np.cos(incl)*np.sin(raan) , -np.sin(argp)*np.cos(raan)-np.cos(argp)*np.cos(incl)*np.sin(raan) ,  np.sin(incl)*np.sin(raan)], 
        [np.cos(argp)*np.sin(raan)+np.sin(argp)*np.cos(incl)*np.cos(raan) , -np.sin(argp)*np.sin(raan)+np.cos(argp)*np.cos(incl)*np.cos(raan) , -np.sin(incl)*np.cos(raan)],
        [np.sin(argp)*np.sin(incl) , np.cos(argp)*np.sin(incl) , np.cos(incl)]])

        cart_pos = rotation_matrix @ kep_pos
        cart_vel = rotation_matrix @ kep_vel

        cart_vec = np.append(cart_pos, cart_vel)

        return cart_vec

@dataclass
class Body_Parameters:
    mass_kg : float
    radius_km : float
    grav_parameter_mu_km : float
    kepl_params : Kepl_Params
    color : str
    soi_radius_km : float
    atmosphere_alt_km : float|None = None

class Grav_Body(Orbit):
    GRAV_CONST = 6.6742e-11
    MASS_SUN = 1.989e30

    def __init__(self, 
                 name : str,
                 params : Body_Parameters,
                 system : System|None = None,
                 central_body : str|None = None,
                 ):

        self.name = name
        self.mass = params.mass_kg
        self.rad = params.radius_km*1000
        self.mu = params.grav_parameter_mu_km * 1e9

        if system is not None:
            if central_body is None:
                raise ValueError("Must input central body name to non-central body")

            if central_body == system.central_body.name:
                self.central_body = system.central_body

            elif central_body not in system.grav_bodies:
                raise ValueError(f"Body {central_body} not in system bodies")

            else:
                self.central_body = system.grav_bodies[central_body]

            self.system = system
            self.kepl_params = params.kepl_params
            self.reset(self.mu) # sets initial state and state history
            self.period = 2*np.pi*np.sqrt(self.kepl_params.a**3 / (self.mu + self.central_body.mu))
            self.time = np.zeros(0)

        else:
            self.system = None
            self.initial_state = np.zeros(6)
            self.state_history = np.array([self.initial_state])

        self.soi = params.soi_radius_km*1000

        if params.atmosphere_alt_km is None:
            min = self.rad
        else:
            min = self.rad + params.atmosphere_alt_km*1000
        max = self.soi

        self.altitude_bounds = Bounds(min, max)

        self.color = params.color

    def get_state(self, time:float) -> np.ndarray:
        if self.system is None:
            return np.zeros(6)

        if time < 0:
            raise ValueError("Cannot input negative time")

        crnt_state = np.zeros(6)

        while time > self.period:
            time -= self.period

        for col in range(6):
            crnt_state[col] = np.interp(time, self.time[:], self.state_history[:,col])

        return crnt_state

    def plot_body(self, axis:Axes3D, time:float):
        """Plots this body onto the given axis"""

        # got most of this function from AI
        u = np.linspace(0, 2*np.pi, 50)
        v = np.linspace(0, np.pi, 50)

        # add offset for universal plot, may just be adding zero if central to system
        x = self.rad * np.outer(np.cos(u), np.sin(v)) + self.get_state(time)[0]
        y = self.rad * np.outer(np.sin(u), np.sin(v)) + self.get_state(time)[1]
        z = self.rad * np.outer(np.ones_like(u), np.cos(v)) + self.get_state(time)[2]

        axis.plot_surface(x, y, z, color=self.color, edgecolor="none")

EARTH_PARAMETERS = Body_Parameters(mass_kg = 5.974e24,
                                   radius_km = 6378.0,
                                   grav_parameter_mu_km = 398600.0,
                                   kepl_params = Kepl_Params(149.6e9, 0.0167, 0.0, 0.0, 23.45, 0.0),
                                   color = "#2B39F6",
                                   soi_radius_km = 925000,
                                   atmosphere_alt_km = 100,
                                  )

MOON_PARAMETERS = Body_Parameters(mass_kg = 73.48e21,
                                  radius_km = 1737.0,
                                  grav_parameter_mu_km = 4903,
                                  kepl_params = Kepl_Params(384.4e6, 0.0549, 0.0, 0.0, 6.68, 0.0),
                                  color = "#B8B8B8",
                                  soi_radius_km = 30000, # intentionally much lower due to tidal effect
                                 )