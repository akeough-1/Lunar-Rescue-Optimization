import numpy as np

from helper_functions import cart_vector_norm
from vehicle_handler import Vehicle
from lambert import Lambert_Solver
from matplotlib import pyplot as plt
from scipy.integrate import solve_ivp

# preventing circular imports - only import for type checking
from typing import TYPE_CHECKING
if TYPE_CHECKING:
    from orbit_handler import Grav_Body

class System:
    BODY_MIN_NUM_POINTS = 1000

    def __init__(self, central_body:Grav_Body):
        """Defines the gravitational bodies in an orbital system. Add vehicles using the add_vehicle function."""

        self.central_body = central_body
        self.grav_bodies : dict[str,Grav_Body] = dict()

        self.vehicles : dict[str,Vehicle] = dict()

        self.time = np.zeros(1)

    def _single_orbit_ode(self, t, state:np.ndarray, orbit:Grav_Body):
        xdot = np.zeros(6)

        # velocity
        xdot[:3] = state[3:]

        # acceleration
        r = state[:3]
        r_norm = cart_vector_norm(r)
        xdot[3:] = -(orbit.mu + orbit.central_body.mu) * r / r_norm**3

        return xdot

    def _multi_orbit_ode(self, t, state:np.ndarray, num_bodies:int, num_vehicles:int):
        total_objects = num_bodies + num_vehicles

        xdot = np.zeros(6*total_objects)

        # velocities of all objects
        for n in range(total_objects):
            xdot[(6*n):(6*n+3)] = state[(6*n + 3):(6*n + 6)]

        # acceleration vectors of bodies relative to system central body
        body_positions : dict[str, np.ndarray] = dict()
        n = 0
        for key in self.grav_bodies.keys():
            r = state[(6*n):(6*n+3)]
            body_positions[key] = r
            r_norm = cart_vector_norm(r)
            xdot[(6*n + 3):(6*n + 6)] = -self.central_body.mu*r/r_norm**3
            n += 1

        # acceleration vectors of all vehicles relative to all bodies
        for v in range(num_vehicles):
            # central body
            r = state[(6*n):(6*n+3)]
            r_norm = cart_vector_norm(r)
            xdot[(6*n + 3):(6*n + 6)] = -self.central_body.mu*r/r_norm**3

            # other bodies
            for key, body in self.grav_bodies.items():
                body_r = body_positions[key]
                body_r_norm = cart_vector_norm(body_r)
                disp = body_r - r
                disp_norm = cart_vector_norm(disp)
                xdot[(6*n + 3):(6*n + 6)] = xdot[(6*n + 3):(6*n + 6)] + body.mu * (disp/disp_norm**3 - body_r/body_r_norm**3)

            n += 1

        return xdot
    
    def add_grav_body(self, body:Grav_Body, rtol:float=1e-4, atol:float=1e-5):
        """Adds a gravitational body to the system's grav_bodies dict and creates a constant state matrix about the entire period"""

        self.grav_bodies[body.name] = body

        crnt_time = self.time[-1]
        period = 2*np.pi*np.sqrt(body.kepl_params.a**3 / body.GRAV_CONST / body.mass)
        max_step = period/self.BODY_MIN_NUM_POINTS
        solution = solve_ivp(self._single_orbit_ode, (crnt_time, crnt_time+period), body.initial_state, method="RK45", rtol=rtol, atol=atol, max_step=max_step, args=(body,))
        
        body.state_history = solution.y.T
        body.time = np.array(solution.t)

    def add_vehicle(self, vehicle:Vehicle, name:str):
        """Adds a vehicle object to the system's vehicles dictionary"""

        if name in self.vehicles:
            raise ValueError(f"Vechicle {name} already used!")

        self.vehicles[name] = vehicle

    def calculate_separation(self, vehicle1:str, vehicle2:str) -> float:
        """Returns the magnitude of the distance vector between two vehicles, given by their str names"""

        coords1 = self.vehicles[vehicle1].orbit.state_history[-1,:3]
        coords2 = self.vehicles[vehicle2].orbit.state_history[-1,:3]
        dist = coords1 - coords2
        return cart_vector_norm(dist)

    def pass_time(self, time_dif:float, rtol:float = 1e-5, atol:float = 1e-7, predict_vehicle:str|None=None) -> np.ndarray|None:
        """Updates the coordinate position of all bodies and orbits in system"""

        if time_dif < 0.0:
            raise ValueError("Time propogation must be forward")

        if time_dif == 0.0: 
            return

        current_time = self.time[-1]

        num_vehicles = len(self.vehicles)
        num_bodies = len(self.grav_bodies)
        all_orbits : list[Orbit] = list(self.grav_bodies.values())
        for vehicle in self.vehicles.values():
            all_orbits.append(vehicle.orbit)

        initial_state = np.zeros(6*(num_bodies + num_vehicles))
        n = 0
        for body in self.grav_bodies.values():
            start = 6*n
            end = 6*n + 6
            initial_state[start:end] = body.state_history[-1]
            n += 1

        for vehicle in self.vehicles.values():
            start = 6*n
            end = 6*n + 6
            initial_state[start:end] = vehicle.orbit.state_history[-1]
            n += 1

        solution = solve_ivp(self._multi_orbit_ode, (current_time,current_time+time_dif), initial_state, method="RK45", rtol=rtol, atol=atol, args=(num_bodies, num_vehicles))

        sol = solution.y.T[1:,:] # exclude initial state

        # if this is just for prediction, do not update anyone's state
        if predict_vehicle is not None:
            i = list(self.vehicles.keys()).index(predict_vehicle) + num_bodies
            start = 6*i
            end = 6*i + 6
            return sol[-1,start:end]

        self.time = np.append(self.time, solution.t[1:])
        for o_num in range(len(all_orbits)):
            crnt_orbit = all_orbits[o_num]
            start = 6*o_num
            end = 6*o_num + 6
            crnt_orbit.state_history = np.vstack((crnt_orbit.state_history, sol[:,start:end]))

    def lambert_solver(self, 
                       vehicle1 : str, 
                       vehicle2 : str, 
                       wait_time : float, 
                       dt : float, 
                       tol : float=1e-8, 
                       max_iter : int=5000) -> tuple[np.ndarray, float]:
        
        """Calculates the total impulse required, final separation, and proximity to the allowable orbit 
        of a rendezvous manuever from vehicle1 to vehicle2. Propogates system time forward to match the 
        maneuver, so all other entities update as well. Enter the time to wait before the manuever from 
        the current system time and the amount of time the manuever takes. Optionally enter the tolerance
        and max iteration count of the Newton solver inside."""

        if dt <= 0:
            raise ValueError("Time of flight (dt) must be positive")
        
        self.pass_time(wait_time)

        state2 = self.pass_time(dt, predict_vehicle=vehicle2)
        if state2 is None:
            raise ValueError("target state not found")
        
        sol = Lambert_Solver(mu = self.central_body.mu,
                             r1 = self.vehicles[vehicle1].orbit.state_history[-1,:3],
                             r2 = state2[:3],
                             dt = dt,
                             prograde=True,
                             tol=tol,
                             max_iter=max_iter)

        # burn towards predicted target position
        dV1 = sol.v1 - self.vehicles[vehicle1].orbit.state_history[-1,3:]
        self.vehicles[vehicle1].burn(dV1)
        self.pass_time(dt)

        # burn to match target velocity
        dV2 = self.vehicles[vehicle2].orbit.state_history[-1,3:] - self.vehicles[vehicle1].orbit.state_history[-1,3:]
        self.vehicles[vehicle1].burn(dV2)

        # return the total dV used
        self.dV = cart_vector_norm(dV1) + cart_vector_norm(dV2)

        # compare orbit to legal parameters
        bnds = self.vehicles[vehicle1].orbit.orbit_min_max()
        self.orbit_min = bnds.min - self.vehicles[vehicle1].orbit.central_body.altitude_bounds.min
        self.orbit_max = bnds.max - self.vehicles[vehicle1].orbit.central_body.altitude_bounds.max

        # return final separation (ideally would be 0)
        return (dV1, self.calculate_separation(vehicle1, vehicle2))

    def reset(self):
        # Just a simple way of reseting the orbit unless grav body is central
        for vehicle in self.vehicles.values():
            vehicle.reset()

        for body in self.grav_bodies.values():
            try:
                body.reset()
            except AttributeError:
                pass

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
        time_elapsed = self.time[-1] - self.time[0]
        for vehicle in self.vehicles.values():

            trace_index = 0
            while self.time[trace_index] < time_elapsed - traceback_time:
                trace_index += 1

            x = vehicle.orbit.state_history[:,0]
            y = vehicle.orbit.state_history[:,1]
            z = vehicle.orbit.state_history[:,2]

            temp_max = max(abs(max(x)), abs(min(x)), abs(max(y)), abs(min(y)))
            if temp_max > max_coordinate:
                max_coordinate = temp_max

            # plot current location
            ax.scatter(vehicle.orbit.state_history[-1,0], vehicle.orbit.state_history[-1,1], vehicle.orbit.state_history[-1,2], color="#000000", s=10)

            # plot 1 index past trace index so no gap
            ax.plot(x[:trace_index+1], y[:trace_index+1], z[:trace_index+1], color="#4DBEEE")

            # plot trace
            ax.plot(x[trace_index:], y[trace_index:], z[trace_index:], color="#0072BD")

        self.central_body.plot_body(ax)
        for body in self.grav_bodies.values():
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
    from orbit_handler import Orbit, Grav_Body, Kepl_Params, EARTH_PARAMETERS, MOON_PARAMETERS

    system = System(Grav_Body("Earth", EARTH_PARAMETERS))
    system.add_grav_body(Grav_Body("Moon", MOON_PARAMETERS, system, "Earth"))
    print(len(system.grav_bodies["Moon"].state_history))
    
    """
    target = Vehicle(0, Orbit(system, system.grav_bodies["Moon"]))
    interceptor = Vehicle(10000, Orbit(system, system.central_body, Kepl_Params(5e7,0,0,0,0,0)))

    system.add_vehicle(target, "target")
    system.add_vehicle(interceptor, "interceptor")
    #print(system.lambert_solver("interceptor", "target", 2e7, 4e5))
    system.pass_time(1e7)
    system.plot_system(traceback_time=1e7)
    """