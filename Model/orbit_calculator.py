import numpy as np
import warnings
from scipy.integrate import solve_ivp
from dataclasses import dataclass
from random import randint
from mpl_toolkits.mplot3d import Axes3D

from helper_functions import Bounds, BoundsInt, cart_vector_norm, verify_cart_vector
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
    NUM_POINTS = 1000
    ECC_BOUNDS = BoundsInt(1, 9)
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
        self.origin = self.central_body.current_state[:3]

        if kepl_params is None:
            self.kepl_params = self._generate_random()
        else:
            self.kepl_params = kepl_params
            if self.kepl_params.ecc >= 1.0:
                raise ValueError("Warning, orbit must be circular or elliptical at initialization")

        self.initial_time = self.system.time_elapsed
        self.reset()

    def __repr__(self):
        out = ""
        for atr in self.__dict__:
            out += f"{atr} = {getattr(self,atr)}\n"
        return out

    def reset(self):
        self.current_state = self._kep2cart()
        self.state_history = np.zeros((1,len(self.current_state)))
        self.state_history[-1, :] = self.current_state
        self.universal_history = self.state_history.copy()
        self.time_vector = np.array([self.initial_time])

    def update_position(self, time_dif : float):
        """Generates the path that the orbit takes to its new location, updates the current position,
        and stores state history"""

        self.origin = self.central_body.current_state[:3]
        
        self.generate_orbit(time_dif=time_dif)
        #self.verify_orbit()

        self.current_state = self.state_history[-1,:]
        
    def generate_orbit(self, time_dif:float, override_num_points:int|None = None, rtol:float = 1e-5, atol:float = 1e-7):
        """Calculate the complete state matrix (Cartesian position and velocity) from the current state vector"""

        if override_num_points is None:
            num_points = self.NUM_POINTS
        else:
            num_points = override_num_points

        current_time = self.time_vector[-1]
        max_step_size = time_dif/num_points

        solution = solve_ivp(self._orbit_ode, (current_time,current_time+time_dif), self.current_state, method="RK45", max_step=max_step_size, rtol=rtol, atol=atol)

        self.time_vector : np.ndarray = np.append(self.time_vector, solution.t[1:])
        self.state_history : np.ndarray = np.vstack((self.state_history, solution.y.T[1:,:]))

        self.universal_history = self.state_history.copy()
        for r in range(len(self.universal_history)):
            self.universal_history[r,:3] += self.origin

    def verify_orbit(self):
        path = self.state_history[:,:3]
        for row in path:
            if cart_vector_norm(row) < self.central_body.altitude_bounds.min:
                warnings.warn("Warning, orbit too low!", RuntimeWarning, stacklevel=3)

            if cart_vector_norm(row) > self.central_body.altitude_bounds.max:
                warnings.warn("Warning, orbit escapes SOI!", RuntimeWarning, stacklevel=3)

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

    def _orbit_ode(self, t, state : np.ndarray):
        # one way to burn over time would be to input the accel vector from thrust here
        location = state[:3]
        verify_cart_vector(location)
        norm = cart_vector_norm(location)

        xdot = np.zeros(6)
        xdot[:3] = state[3:]
        xdot[3:] = -self.central_body.mu*state[:3]/norm**3

        return xdot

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

    def _kep2cart(self, theta_override : float|None = None) -> np.ndarray:
        a = self.kepl_params.a
        ecc = self.kepl_params.ecc
        incl = np.deg2rad(self.kepl_params.incl)
        raan = np.deg2rad(self.kepl_params.raan)
        argp = np.deg2rad(self.kepl_params.argp)

        if theta_override is None:
            theta = np.deg2rad(self.kepl_params.theta)

        else:
            theta = np.deg2rad(theta_override)

        mu = self.central_body.mu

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
    GRAV_CONST = 6.6742e11
    MASS_SUN = 1.989e30

    def __init__(self, 
                 name : str,
                 params : Body_Parameters,
                 system : System|None = None,
                 central_body : str|None = None,
                 ):

        self.name = name

        if system is not None:
            if central_body is None:
                raise ValueError("Must input central body name to non-central body")

            if central_body not in system.grav_bodies:
                raise ValueError(f"Body {central_body} not in system bodies")
            
            super().__init__(system=system, central_body=system.grav_bodies[central_body], kepl_params=params.kepl_params)

        else:
            self.current_state = np.zeros(6)

        self.mass = params.mass_kg
        self.rad = params.radius_km*1000

        self.mu = params.grav_parameter_mu_km * 1e9

        self.soi = params.soi_radius_km*1000

        if params.atmosphere_alt_km is None:
            min = self.rad
        else:
            min = self.rad + params.atmosphere_alt_km*1000
        max = self.soi

        self.altitude_bounds = Bounds(min, max)

        self.color = params.color

    def plot_body(self, axis:Axes3D):
        """Plots this body onto the given axis"""

        # got most of this function from AI
        u = np.linspace(0, 2*np.pi, 50)
        v = np.linspace(0, np.pi, 50)

        # add offset for universal plot, may just be adding zero if central to system
        x = self.rad * np.outer(np.cos(u), np.sin(v)) + self.current_state[0]
        y = self.rad * np.outer(np.sin(u), np.sin(v)) + self.current_state[1]
        z = self.rad * np.outer(np.ones_like(u), np.cos(v)) + self.current_state[2]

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
                                  soi_radius_km = 66200,
                                 )