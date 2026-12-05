import numpy as np

class Bounds:
    def __init__(self, min : float, max : float):
        self.min = min
        self.max = max


def cart_vector_norm(vector : np.ndarray) -> float:
    if np.shape(vector) != (1,3):
        raise ValueError("Incorrect shape of cartesian vector")

    norm = float(np.sqrt(vector[0]**2 + vector[1]**2 + vector[2]**2))

    return norm