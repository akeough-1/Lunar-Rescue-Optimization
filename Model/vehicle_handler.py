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
        print(v1)
        print(v2)

        self.orbit.current_state[:3] = v2
        self.orbit.generate_orbit()

if __name__ == "__main__":
    from orbit_calculator import Earth, Kepl_Params

    print(Earth.mu)
    
    untitled_spacecraft = Vehicle(10, 2, 20, 0.8, Orbit(Earth, Kepl_Params(1e8, 0, 0.0, 0.0, 0.0, 0.0)))

    print(untitled_spacecraft.orbit.state_matrix[:,3:])