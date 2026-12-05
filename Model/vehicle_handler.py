import numpy as np

from orbit_calculator import Orbit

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