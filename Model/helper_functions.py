import numpy as np
from dataclasses import dataclass

@dataclass
class Bounds:
    min : float
    max : float

@dataclass
class BoundsInt:
    min : int
    max : int

def simplifiy_position_theta(theta_bounds : Bounds) -> Bounds:
    while theta_bounds.max > 360.0:
        theta_bounds.max -= 360.0

    while theta_bounds.max < 0.0:
        theta_bounds.max += 360.0

    return Bounds(theta_bounds.min, theta_bounds.max)

def cart_vector_norm(vector : np.ndarray) -> float:
    if np.shape(vector) != (1,3):
        raise ValueError("Incorrect shape of cartesian vector")

    norm = float(np.sqrt(vector[0]**2 + vector[1]**2 + vector[2]**2))

    return norm