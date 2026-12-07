import numpy as np

from helper_functions import verify_cart_vector, cart_vector_norm
from orbit_calculator import Orbit

class Vehicle:
    def __init__(self,
                 dry_mass_kg : float,
                 thrust_kN : float,
                 initial_fuel_kg : float,
                 specific_impulse : float,
                 orbit : Orbit,
                 ):

        self.thrust = thrust_kN*1000
        self.mass = dry_mass_kg + initial_fuel_kg
        self.isp = specific_impulse
        self.orbit = orbit

    def burn(self, dV : np.ndarray):
        """Modeled as an instantaneous velocity change from current position"""

        verify_cart_vector(dV)

        v1 = self.orbit.current_state[3:]
        v2 = v1 + dV

        self.orbit.current_state[3:] = v2
        self.orbit.generate_orbit(self.orbit.time_vector[-1])

if __name__ == "__main__":
    from orbit_calculator import Earth, Kepl_Params, Moon

    untitled_spacecraft = Vehicle(10, 2, 20, 0.8, Orbit(Moon, Kepl_Params(1e7, 0, 50, 50.0, 0.0, 90)))
    untitled_spacecraft.orbit.plot(0)

    untitled_spacecraft.burn(np.array([1000,0,0]))
    untitled_spacecraft.orbit.plot(0)

    untitled_spacecraft.orbit.update_position(10000)
    untitled_spacecraft.orbit.plot(0)