import numpy as np
from dataclasses import dataclass
from random import randint
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D

from helper_functions import Bounds, BoundsInt, simplifiy_position_theta, cart_vector_norm

@dataclass
class Kepl_Params:
    a : float       # semi-major axis
    ecc : float     # eccentricity
    theta : float   # true anomaly
    raan : float    # right ascension of the ascending node
    incl : float    # inclination
    argp : float    # percienter anomaly

class Orbit:
    NUM_POINTS = int(1e2)
    ECC_BOUNDS = BoundsInt(1, 10)
    THETA_BOUNDS = BoundsInt(0, 360)
    RAAN_BOUNDS = BoundsInt(0, 360)
    INCL_BOUNDS = BoundsInt(0, 90)
    ARGP_BOUNDS = BoundsInt(0, 360)

    TRACE_PERCENT = 0.2
    GRID_SCALE_FACTOR = 0.5
    GRID_DENSITY = 10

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
            dm = 2*np.pi - (m1 - m2);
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

    def generate_orbit(self, 
                       override_theta_bounds : Bounds|None = None,
                       override_initial_state : np.ndarray|None = None,
                       override_num_points : int|None = None
                       ):

        # verify that final theta is simplified
        if override_theta_bounds is None:
            self.position_bounds = simplifiy_position_theta(self.position_bounds)
        else:
            self.position_bounds = simplifiy_position_theta(override_theta_bounds)

        # then unsimplify it lmao
        if self.position_bounds.max < self.position_bounds.min:
            self.position_bounds.max += 360

        if override_num_points is None:
            num_points = self.NUM_POINTS
        else:
            num_points = override_num_points
            self.theta_indicies = np.linspace(self.position_bounds.min, self.position_bounds.max, num_points)

        state_matrix = np.zeros([num_points, 6])

        if override_initial_state is None:
            state_matrix[0,:] = self.current_state
        else:
            state_matrix[0,:] = override_initial_state

        for i in range(1, num_points):
            state_matrix[i,:] = self._kep2cart(theta_override=self.theta_indicies[i])

        self.state_matrix = state_matrix

        self.position_bounds = simplifiy_position_theta(self.position_bounds)

    def __init__(self,
                 central_body : Grav_Body,
                 kepl_params : Kepl_Params|None = None,
                 ):

        self.central_body = central_body

        if kepl_params is None:
            self.kepl_params = self._gen_random()
        else:
            self.kepl_params = kepl_params

        theta_bounds = Bounds(self.kepl_params.theta, self.kepl_params.theta+360.0)
        self.position_bounds = simplifiy_position_theta(theta_bounds)
        self.theta_indicies = np.linspace(self.position_bounds.min, self.position_bounds.max, self.NUM_POINTS)

        self.current_state = self._kep2cart()
        self.state_matrix = self.current_state # technically useless
        self.generate_orbit(override_num_points=360)

        self.verify_orbit()

    def verify_orbit(self):
        path = self.state_matrix[:,:3]
        for row in path:
            if cart_vector_norm(row) < self.central_body.altitude_bounds.min:
                raise ValueError("Warning, orbit too low!")

            if cart_vector_norm(row) > self.central_body.altitude_bounds.max:
                raise ValueError("Warning, orbit escapes SOI!")

    def update_position(self, theta : float):
        self.position_bounds.min = theta
        self.position_bounds.max = theta + 360.0
        self.position_bounds = simplifiy_position_theta(self.position_bounds)

        for i in range(len(self.current_state)):
            self.current_state[i] = np.interp(theta, self.theta_indicies, self.state_matrix[:,i])

    def plot(self, fig_num : int):
        total_len = len(self.state_matrix)
        trace_len = int(total_len*self.TRACE_PERCENT)
        trace_index = total_len - trace_len

        x = self.state_matrix[:,0]
        y = self.state_matrix[:,1]
        z = self.state_matrix[:,2]

        fig = plt.figure(fig_num)
        ax = fig.add_subplot(projection="3d")

        # plot final location
        ax.scatter(x[-1], y[-1], z[-1], color="#000000", s=10)

        # plot 1 index past trace index so no gap
        ax.plot(x[:trace_index+1], y[:trace_index+1], z[:trace_index+1], color="#4DBEEE")

        # plot trace
        ax.plot(x[trace_index:], y[trace_index:], z[trace_index:], color="#0072BD")

        # plot a little reference surface on the xy plane (got most of this from AI and it's actually really nice)
        x_limit = Bounds(min = min(x) - abs(min(x)*self.GRID_SCALE_FACTOR), max = max(x) + abs(max(x)*self.GRID_SCALE_FACTOR))
        y_limit = Bounds(min = min(y) - abs(min(y)*self.GRID_SCALE_FACTOR), max = max(y) + abs(max(y)*self.GRID_SCALE_FACTOR))

        grid_x = np.linspace(x_limit.min, x_limit.max, self.GRID_DENSITY)
        grid_y = np.linspace(y_limit.min, y_limit.max, self.GRID_DENSITY)
        gx, gy = np.meshgrid(grid_x, grid_y)
        gz = np.full_like(gx, 0)

        ax.plot_surface(gx, gy, gz,
                        color="steelblue",
                        alpha=0.15,
                        edgecolor="gray",
                        linewidth=0.5,
                        zorder=0)

        self.central_body.plot_body(ax)

        ax.set_aspect("equal")
        ax.set_axis_off()
        fig.subplots_adjust(left=0, right=1, bottom=0, top=1)

        plt.show()

    def __repr__(self):
        out = ""
        for atr in self.__dict__:
            out += f"{atr} = {getattr(self,atr)}\n"
        return out

class Grav_Body(Orbit):
    GRAV_CONST = 6.6743e-11
    MASS_SUN = 1.989e30

    EARTH_KEPL = Kepl_Params(149.6e9, 0.0167, 0.0, 0.0, 23.45, 0.0)
    MOON_KEPL = Kepl_Params(384.4e6, 0.0549, 0.0, 0.0, 6.68, 0.0)

    EARTH_COLOR = "#2B39F6"
    MOON_COLOR = "#B8B8B8"

    def __init__(self,
                 mass_kg : float,
                 radius_km : float,
                 kepl_params : Kepl_Params,
                 soi_radius_km : float,
                 color : str,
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

        self.color = color

    def plot_body(self, axis : Axes3D):
        """pass the return of this function directly into ax.plot_surface"""

        # also got this from AI
        u = np.linspace(0, 2*np.pi, 50)
        v = np.linspace(0, np.pi, 50)

        x = self.rad * np.outer(np.cos(u), np.sin(v))
        y = self.rad * np.outer(np.sin(u), np.sin(v))
        z = self.rad * np.outer(np.ones_like(u), np.cos(v))

        axis.plot_surface(x, y, z, color=self.color, edgecolor="none")

Earth = Grav_Body(mass_kg = 5.974e24,
                  radius_km = 6378.0,
                  kepl_params = Grav_Body.EARTH_KEPL,
                  color = Grav_Body.EARTH_COLOR,
                  soi_radius_km = 925000,
                  atmosphere_alt_km = 100,
                 )

Moon = Grav_Body(mass_kg = 73.48e21,
                 radius_km = 1737.0,
                 kepl_params = Grav_Body.MOON_KEPL,
                 color = Grav_Body.MOON_COLOR,
                 soi_radius_km = 66200,
                 central_body = Earth,
                )

if __name__ == "__main__":
    """vel = Moon.state_matrix[:,3:6].copy()
    for row in range(0,len(vel)):
        for col in (0,1,2):
            vel[row,col] = round(vel[row,col],4)
        print(vel[row,:])"""

    Moon.update_position(0)
    print(Moon.current_state)