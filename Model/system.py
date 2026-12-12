import numpy as np

from helper_functions import Bounds, cart_vector_norm
from orbit_calculator import Orbit, Kepl_Params, Grav_Body
from vehicle_handler import Vehicle
from lambert import Lambert_Solver
from matplotlib import pyplot as plt

class System:
    TIME_TOO_SMALL = 1e-8

    def __init__(self,
                 interceptor : Vehicle,
                 target : Vehicle,
                 *gravitational_bodies : Grav_Body
                 ):
        """Class to communicate between system classes and MDO classes"""

        self.grav_bodies = gravitational_bodies

        self.interceptor = interceptor
        self.target = target

        self.time_elapsed = 0.0
        self.target_separation = self.calculate_separation()

    def calculate_separation(self) -> float:
        disp = self.target.orbit.universal_history[-1,:3] - self.interceptor.orbit.universal_history[-1,:3]
        return cart_vector_norm(disp)

    def _update_soi(self):
        """need a way to update which soi a vehicle is under"""

    def pass_time(self, time_dif : float):
        if time_dif < self.TIME_TOO_SMALL:
            return
        
        for body in self.grav_bodies:
            try:
                body.update_position(time_dif)
            except AttributeError:
                pass

        self.interceptor.orbit.update_position(time_dif)
        self.target.orbit.update_position(time_dif)

    def lambert_solver(self, wait_time:float, dt:float, tol:float=1e-8, max_iter:int=5000):
        
        self.pass_time(wait_time)

        self.target.orbit.update_position(dt)
        sol = Lambert_Solver(mu = self.target.orbit.central_body.mu,
                             r1 = self.interceptor.orbit.current_state[:3],
                             r2 = self.target.orbit.current_state[:3],
                             dt = dt,
                             prograde=True,
                             tol=tol,
                             max_iter=max_iter)

        # burn towards predicted target position
        dV1 = sol.v1 - self.interceptor.orbit.current_state[3:]
        self.interceptor.burn(dV1)
        self.interceptor.orbit.update_position(dt)

        # burn to match target velocity
        dV2 = self.target.orbit.current_state[3:] - self.interceptor.orbit.current_state[3:]
        self.interceptor.burn(dV2)

        # return the total dV used
        self.dV = cart_vector_norm(dV1) + cart_vector_norm(dV2)

        # return the new separation
        self.target_separation = self.calculate_separation()

        # compare orbit to legal parameters
        bnds = self.interceptor.orbit.orbit_min_max()
        self.orbit_min = bnds.min - self.interceptor.orbit.central_body.altitude_bounds.min
        self.orbit_max = bnds.max - self.interceptor.orbit.central_body.altitude_bounds.max

    def reset(self):
        self.interceptor.orbit.reset()
        self.target.orbit.reset()

    def plot_system(self, 
                    traceback_time : float = 1e6, 
                    fig_num : int = 0, 
                    axes_on : bool = False, 
                    grid_scale : float = 0.1, 
                    grid_density : int = 20,
                    ):
        
        fig = plt.figure(fig_num)
        ax = fig.add_subplot(projection="3d")

        max_coordinate = 0
        for orb in (self.target.orbit, self.interceptor.orbit):

            time_elapsed = orb.time_vector[-1] - orb.time_vector[0]
            trace_index = 0
            while orb.time_vector[trace_index] < time_elapsed - traceback_time:
                trace_index += 1

            x = orb.universal_history[:,0]
            y = orb.universal_history[:,1]
            z = orb.universal_history[:,2]

            temp_max = max(abs(max(x)), abs(min(x)), abs(max(y)), abs(min(y)))
            if temp_max > max_coordinate:
                max_coordinate = temp_max

            # plot current location
            ax.scatter(orb.current_state[0]+orb.origin[0], orb.current_state[1]+orb.origin[1], orb.current_state[2]+orb.origin[2], color="#000000", s=10)

            # plot 1 index past trace index so no gap
            ax.plot(x[:trace_index+1], y[:trace_index+1], z[:trace_index+1], color="#4DBEEE")

            # plot trace
            ax.plot(x[trace_index:], y[trace_index:], z[trace_index:], color="#0072BD")

        for body in self.grav_bodies:
            body.plot_body(ax)
        
        if axes_on == False:
            # plot a little reference surface on the xy plane
            axis_scaling = max_coordinate*grid_scale

            spacing = np.linspace(-max_coordinate - axis_scaling, max_coordinate + axis_scaling, grid_density)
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

if __name__ == "__main__":
    from orbit_calculator import Earth

    default_target = Kepl_Params(2e7, 0.5, 45, 45, 45, 45)
    target = Vehicle(10, 5, 0, 0, Orbit(Earth, Kepl_Params(8e7, 0.8, 35, 13, 87, 69)))
    interceptor = Vehicle(10, 5, 10, 0.1, Orbit(Earth, Kepl_Params(5e7,0,0,0,0,0)))

    system = System(interceptor, target, Earth)
    system.lambert_solver(2.631543e+03, 2.631543e+03, tol = 1e-8, max_iter=5000)
    system.pass_time(1e5)
    system.plot_system(traceback_time=2e4)