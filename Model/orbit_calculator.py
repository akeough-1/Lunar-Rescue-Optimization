import numpy as np
from dataclasses import dataclass

from helper_functions import Bounds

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
        a = self.kepl_params.a
        ecc = self.kepl_params.ecc
        incl = np.deg2rad(self.kepl_params.incl)
        raan = np.deg2rad(self.kepl_params.raan)
        argp = np.deg2rad(self.kepl_params.argp)
        theta = np.deg2rad(self.kepl_params.theta)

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
        kep_vel = np.array([[v_e, v_p, r_k]]).T

        rotation_matrix = np.array([[np.cos(argp)*np.cos(raan)-np.sin(argp)*np.cos(incl)*np.sin(raan) , -np.sin(argp)*np.cos(raan)-np.cos(argp)*np.cos(incl)*np.sin(raan) ,  np.sin(incl)*np.sin(raan)], 
        [np.cos(argp)*np.sin(raan)+np.sin(argp)*np.cos(incl)*np.cos(raan) , -np.sin(argp)*np.sin(raan)+np.cos(argp)*np.cos(incl)*np.cos(raan) , -np.sin(incl)*np.cos(raan)],
        [np.sin(argp)*np.sin(incl) , np.cos(argp)*np.sin(incl) , np.cos(incl)]])

        cart_pos = rotation_matrix @ kep_pos
        cart_vel = rotation_matrix @ kep_vel

        cart_vec = np.append(cart_pos, cart_vel)

        return cart_vec

    def __init__(self,
                 central_body : Grav_Body,
                 kepl_params : Kepl_Params|None = None,
                 ):

        self.central_body = central_body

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

    def __repr__(self):
        out = ""
        for atr in self.__dict__:
            out += f"{atr} = {getattr(self,atr)}\n"
        return out

class Grav_Body(Orbit):
    GRAV_CONST = 6.6743e-11
    MASS_SUN = 1.989e30

    EARTH_KEPL = Kepl_Params(149.6e6, 0.0167, 0.0, 0.0, 23.45, 0.0)
    MOON_KEPL = Kepl_Params(384.4e3, 0.0549, 0.0, 0.0, 6.68, 0.0)

    def __init__(self,
                 mass_kg : float,
                 radius_km : float,
                 kepl_params : Kepl_Params,
                 soi_radius_km : float,
                 central_body : Grav_Body|None = None,
                 atmosphere_alt_km : float|None = None,
                 ):

        if central_body is not None:
            super().__init__(central_body,kepl_params)

        self.mass = mass_kg
        self.rad = radius_km*1000

        self.mu = self.mass * self.GRAV_CONST

        self.soi = soi_radius_km*1000

        if atmosphere_alt_km is None:
            min = self.rad
        else:
            min = self.rad + atmosphere_alt_km*1000
        max = self.soi

        self.altitude_bounds = Bounds(min, max)

Earth = Grav_Body(mass_kg = 5.974e24,
                  radius_km = 6378.0,
                  kepl_params = Grav_Body.EARTH_KEPL,
                  soi_radius_km = 925000,
                  atmosphere_alt_km = 100,
                 )

Moon = Grav_Body(mass_kg = 73.48e21,
                 radius_km = 1737.0,
                 kepl_params = Grav_Body.MOON_KEPL,
                 soi_radius_km = 66200,
                 central_body = Earth,
                )

if __name__ == "__main__":
    print(Moon)