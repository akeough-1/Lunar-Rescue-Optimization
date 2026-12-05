from helper_functions import Bounds

class Grav_Body:
    # check all of these values from the textbook
    # use textbook over Google result always for consistency
    GRAV_CONST = 6.6743e-11
    MASS_SUN = 1.9885e30

    def __init__(self,
                 mass_kg : float,
                 radius_km : float,
                 central_semi_major_km : float,
                 atmosphere_alt : float|None = None,
                 ):

        self.mass = mass_kg
        self.rad = radius_km*1000

        self.mu = self.mass * self.GRAV_CONST
        self.soi = central_semi_major_km*(self.mass/self.MASS_SUN)**0.2

        if atmosphere_alt is None:
            min = self.rad
        else:
            min = self.rad + atmosphere_alt
        max = self.soi

        self.altitude_bounds = Bounds(min, max)