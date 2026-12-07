import numpy as np
from scipy.integrate import solve_ivp
from dataclasses import dataclass
from random import randint
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D

from helper_functions import Bounds, BoundsInt, simplifiy_position_theta, cart_vector_norm, verify_cart_vector

@dataclass
class Kepl_Params:
    a : float       # semi-major axis
    ecc : float     # eccentricity
    incl : float    # inclination
    raan : float    # right ascension of the ascending node
    argp : float    # percienter anomaly
    theta : float   # true anomaly

class Orbit:
    NUM_POINTS = 5
    ECC_BOUNDS = BoundsInt(1, 10)
    THETA_BOUNDS = BoundsInt(0, 360)
    RAAN_BOUNDS = BoundsInt(0, 360)
    INCL_BOUNDS = BoundsInt(0, 90)
    ARGP_BOUNDS = BoundsInt(0, 360)

    TRACE_PERCENT = 0.2
    GRID_SCALE_FACTOR = 0.1
    GRID_DENSITY = 20

    def _orbit_ode(self, t, state : np.ndarray):
        location = state[:3]
        verify_cart_vector(location)
        norm = cart_vector_norm(location)

        xdot = np.zeros(6)
        xdot[:3] = state[3:]
        xdot[3:] = -self.central_body.mu*state[:3]/norm**3

        return xdot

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

    def position2time(self, theta1 : float, theta2 : float) -> float:
        m1 = self.true2mean(theta1)
        m2 = self.true2mean(theta2)

        if m1 > m2:
            dm = 2*np.pi - (m1 - m2)
            transit_time = np.sqrt(abs(self.kepl_params.a)**3 / self.central_body.mu) * dm

        elif m1 < m2:
            dm = m2 - m1
            transit_time = np.sqrt(abs(self.kepl_params.a)**3 / self.central_body.mu) * dm

        else:
            transit_time = np.sqrt(abs(self.kepl_params.a)**3 * 4*np.pi**2 / self.central_body.mu)

        return transit_time

    def time2position(self, theta1 : float, transit_time : float) -> float:
        m1 = self.true2mean(theta1)
        dm = transit_time * np.sqrt(self.central_body.mu / self.kepl_params.a**3)

        m2 = m1 + dm
        theta2 = self.mean2true(m2)

        return theta2

    def _gen_random(self) -> Kepl_Params:
        # placeholder values to force loop entry
        ecc = 0.0
        a_range = BoundsInt(min = 0, max = 0)

        while a_range.max <= a_range.min or ecc < self.ECC_BOUNDS.min:
            ecc = randint(self.ECC_BOUNDS.min, self.ECC_BOUNDS.max)/10.0

            a_range.max = int(self.central_body.altitude_bounds.min/(1 - ecc))
            a_range.min = int(self.central_body.altitude_bounds.max/(1 - ecc))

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

    def generate_orbit(self, time_dif:float, override_num_points:int|None = None, rtol:float = 1e-5, atol:float = 1e-7):
        """Calculate the complete state matrix (Cartesian position and velocity) from the current orbital parameters"""

        # don't make this predict, make it propagate along the time difference (huge)
        
        if override_num_points is None:
            num_points = self.NUM_POINTS
        else:
            num_points = override_num_points

        current_time = self.time_vector[-1]
        time = np.linspace(current_time, time_dif, num_points)

        solution = solve_ivp(self._orbit_ode, (current_time,time_dif), self.current_state, method="RK45", t_eval=time, rtol=rtol, atol=atol)

        self.time_vector : np.ndarray = np.append(self.time_vector, solution.t[1:])
        self.state_matrix : np.ndarray = np.vstack((self.state_matrix, solution.y.T[1:,:]))

        self.universal_matrix = self.state_matrix.copy()
        for r in range(len(self.universal_matrix)):
            self.universal_matrix[r,:3] += self.origin

    def __init__(self,
                 central_body : Grav_Body,
                 initial_time : float = 0,
                 kepl_params : Kepl_Params|None = None,
                 initial_prediction_time_s : float = 100000,
                 ):

        self.central_body = central_body
        self.origin = self.central_body.current_state[:3] # set origin coordinates for a simple transform

        if kepl_params is None:
            self.kepl_params = self._gen_random()
        else:
            self.kepl_params = kepl_params
            if self.kepl_params.ecc >= 1.0:
                raise ValueError("Warning, orbit must be circular or elliptical at initialization")

        self.last_update_time = initial_time

        self.current_state = self._kep2cart()
        self.state_matrix = self.current_state.copy() #np.zeros((1,6))
        #self.state_matrix[0,:] = self.current_state
        self.time_vector = np.zeros(1)
        self.generate_orbit(time_dif=initial_prediction_time_s) # NO PREDICT!!!

        self.verify_orbit()

    def verify_orbit(self):
        path = self.state_matrix[:,:3]
        for row in path:
            if cart_vector_norm(row) < self.central_body.altitude_bounds.min:
                raise ValueError("Warning, orbit too low!")

            if cart_vector_norm(row) > self.central_body.altitude_bounds.max:
                raise ValueError("Warning, orbit escapes SOI!")

    def update_position(self, time_dif : float):
        # need a way to freeze the existing trajectory and continue from the current position
        if time_dif > self.time_vector[-1]:
            self.generate_orbit(time_dif)

        for i in range(len(self.current_state)):
            self.current_state[i] = np.interp(time_dif, self.time_vector, self.state_matrix[:,i])

    def plot(self, fig_num : int, axes_on : bool = False):
        total_len = len(self.universal_matrix)
        trace_len = int(total_len*self.TRACE_PERCENT)
        trace_index = total_len - trace_len

        x = self.universal_matrix[:,0]
        y = self.universal_matrix[:,1]
        z = self.universal_matrix[:,2]

        fig = plt.figure(fig_num)
        ax = fig.add_subplot(projection="3d")

        # plot current location
        ax.scatter(self.current_state[0]+self.origin[0], self.current_state[1]+self.origin[1], self.current_state[2]+self.origin[2], color="#000000", s=10)

        # plot 1 index past trace index so no gap
        ax.plot(x[:trace_index+1], y[:trace_index+1], z[:trace_index+1], color="#4DBEEE")

        # plot trace
        ax.plot(x[trace_index:], y[trace_index:], z[trace_index:], color="#0072BD")

        # a number of things can go wrong here, just ask for forgiveness instead of over-complicating
        try:
            self.central_body.central_body.plot_body(ax)
        except AttributeError:
            pass

        self.central_body.plot_body(ax)

        if axes_on == False:
            # plot a little reference surface on the xy plane
            max_coordinate = max(abs(max(x)), abs(min(x)), abs(max(y)), abs(min(y)))
            axis_scaling = max_coordinate*self.GRID_SCALE_FACTOR

            spacing = np.linspace(-max_coordinate - axis_scaling, max_coordinate + axis_scaling, self.GRID_DENSITY)
            gx, gy = np.meshgrid(spacing, spacing)
            gz = np.full_like(gx, 0)

            ax.plot_surface(gx, gy, gz, color="steelblue", alpha=0.15, edgecolor="gray", linewidth=0.5, zorder=0)

            ax.set_axis_off()

        else:
            ax.set_xlabel("x")
            ax.set_ylabel("y")
            ax.set_zlabel("z")

        ax.set_aspect("equal")
        fig.subplots_adjust(left=0, right=1, bottom=0, top=1)

        plt.show()

    def __repr__(self):
        out = ""
        for atr in self.__dict__:
            out += f"{atr} = {getattr(self,atr)}\n"
        return out

class Grav_Body(Orbit):
    GRAV_CONST = 6.6742e11
    MASS_SUN = 1.989e30

    EARTH_KEPL = Kepl_Params(149.6e9, 0.0167, 0.0, 0.0, 23.45, 0.0)
    MOON_KEPL = Kepl_Params(384.4e6, 0.0549, 0.0, 0.0, 6.68, 0.0)

    EARTH_COLOR = "#2B39F6"
    MOON_COLOR = "#B8B8B8"

    def __init__(self,
                 mass_kg : float,
                 grav_parameter_mu_km : float,
                 radius_km : float,
                 kepl_params : Kepl_Params,
                 soi_radius_km : float,
                 color : str,
                 central_body : Grav_Body|None = None,
                 atmosphere_alt_km : float|None = None,
                 ):

        if central_body is not None:
            super().__init__(central_body,kepl_params)

        else:
            self.current_state = np.zeros(6)

        self.mass = mass_kg
        self.rad = radius_km*1000

        self.mu = grav_parameter_mu_km * 1e9

        self.soi = soi_radius_km*1000

        if atmosphere_alt_km is None:
            min = self.rad
        else:
            min = self.rad + atmosphere_alt_km*1000
        max = self.soi

        self.altitude_bounds = Bounds(min, max)

        self.color = color

    def plot_body(self, axis : Axes3D):
        """pass the return of this function directly into ax.plot_surface"""

        # got this from AI
        u = np.linspace(0, 2*np.pi, 50)
        v = np.linspace(0, np.pi, 50)

        # add offset for universal plot
        x = self.rad * np.outer(np.cos(u), np.sin(v)) + self.current_state[0]
        y = self.rad * np.outer(np.sin(u), np.sin(v)) + self.current_state[1]
        z = self.rad * np.outer(np.ones_like(u), np.cos(v)) + self.current_state[2]

        axis.plot_surface(x, y, z, color=self.color, edgecolor="none")

Earth = Grav_Body(mass_kg = 5.974e24,
                  radius_km = 6378.0,
                  grav_parameter_mu_km = 398600.0,
                  kepl_params = Grav_Body.EARTH_KEPL,
                  color = Grav_Body.EARTH_COLOR,
                  soi_radius_km = 925000,
                  atmosphere_alt_km = 100,
                 )

Moon = Grav_Body(mass_kg = 73.48e21,
                 radius_km = 1737.0,
                 grav_parameter_mu_km = 4903,
                 kepl_params = Grav_Body.MOON_KEPL,
                 color = Grav_Body.MOON_COLOR,
                 soi_radius_km = 66200,
                 central_body = Earth,
                )

if __name__ == "__main__":
    print(Moon.state_matrix[:,:3])
    Moon.update_position(2e5)
    print()
    print()
    print(Moon.state_matrix[:,:3])
    Moon.plot(0)