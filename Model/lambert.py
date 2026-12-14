import numpy as np
from helper_functions import verify_cart_vector, cart_vector_norm

# Everything in this file comes directly from the textbook algorithms, translated from MATLAB
class Lambert_Solver:
    @staticmethod
    def stumpS(z:float) -> float:
        if z > 0:
            s = (np.sqrt(z) - np.sin(np.sqrt(z)))/(np.sqrt(z))**3
        elif z < 0:
            s = (np.sinh(np.sqrt(-z)) - np.sqrt(-z))/(np.sqrt(-z))**3
        else:
            s = 1/6
        return s

    @staticmethod
    def stumpC(z:float) -> float:
        if z > 0:
            c = (1 - np.cos(np.sqrt(z)))/z
        elif z < 0:
            c = (np.cosh(np.sqrt(-z)) - 1)/(-z)
        else:
            c = 1/2
        return c    

    def y(self, z:float) -> float:
        return self.R1 + self.R2 + self.A*(z*self.stumpS(z) - 1)/np.sqrt(self.stumpC(z))

    def F(self, z:float, t:float) -> float:
        return (self.y(z)/self.stumpC(z))**1.5 * self.stumpS(z) + self.A*np.sqrt(self.y(z)) - np.sqrt(self.mu)*t

    def dFdz(self, z:float) -> float:
        if z == 0:
            return np.sqrt(2)/40*self.y(0)**1.5 + self.A/8*(np.sqrt(self.y(0)) + self.A*np.sqrt(1/2/self.y(0)))
        else:
            return (self.y(z)/self.stumpC(z))**1.5 * (1/2/z*(self.stumpC(z) - 3*self.stumpS(z)/2/self.stumpC(z)) + 3*self.stumpS(z)**2/4/self.stumpC(z)) + self.A/8*(3*self.stumpS(z)/self.stumpC(z)*np.sqrt(self.y(z)) + self.A*np.sqrt(self.stumpC(z)/self.y(z)))
    
    def __init__(self, mu:float, r1:np.ndarray, r2:np.ndarray, dt:float, prograde:bool, tol:float, max_iter:int):
        verify_cart_vector(r1)
        verify_cart_vector(r2)

        if dt <= 0:
            raise ValueError("Time of flight (dt) must be positive.")

        # Note: for simplicity, the gravitational constant of the largest body in the system should be used
        self.mu = mu

        self.R1 = cart_vector_norm(r1)
        self.R2 = cart_vector_norm(r2)

        c12 = np.cross(r1, r2)
        cos_theta = np.clip(np.dot(r1, r2) / (self.R1 * self.R2), -1.0, 1.0)
        theta12 = np.acos(cos_theta)

        if prograde:
            if c12[2] <= 0:
                theta12 = 2 * np.pi - theta12
        else:
            if c12[2] >= 0:
                theta12 = 2 * np.pi - theta12

        denom = 1.0 - np.cos(theta12)
        if denom < 1e-12:
            raise ValueError("Transfer angle is 0 or 360 degrees; Lambert transfer undefined.")

        self.A = np.sin(theta12) * np.sqrt(self.R1 * self.R2 / denom)

        # Advance z until y(z) >= 0 (needed when A < 0 for transfer angles > 180 deg)
        z = 0.0
        z_max = 4.0 * np.pi**2 - 1e-6
        while self.y(z) < 0.0:
            z += 0.1
            if z >= z_max:
                raise ValueError("Could not find valid z where y(z) >= 0.")

        # Bracket F(z, dt) >= 0 below the single-revolution asymptote (4 * pi^2)
        while self.F(z, dt) < 0.0:
            z += 0.1
            if z >= z_max:
                raise ValueError("TOF exceeds single-revolution Lambert limit.")

        # Solve via damped Newton's method so z never enters y(z) < 0 or z >= 4*pi^2
        ratio = 1.0
        n = 0
        while (abs(ratio) > tol) and (n <= max_iter):
            n += 1
            f_val = self.F(z, dt)
            df_val = self.dFdz(z)
            if not np.isfinite(f_val) or not np.isfinite(df_val) or abs(df_val) < 1e-14:
                raise ValueError("Lambert derivative became singular or non-finite.")

            ratio = f_val / df_val
            z_next = z - ratio

            # Halve the Newton step if it overshoots into invalid regions
            alpha = 1.0
            while (z_next >= z_max or self.y(z_next) < 0.0) and alpha > 1e-8:
                alpha *= 0.5
                z_next = z - alpha * ratio

            if self.y(z_next) < 0.0 or z_next >= z_max:
                raise ValueError("Lambert solver could not keep y(z) >= 0.")

            z = z_next

        if n >= max_iter:
            raise RuntimeWarning(f"Number of Lambert iterations exceeded ({max_iter})")

        y_final = self.y(z)
        if y_final <= 0.0:
            raise ValueError("Final y(z) is non-positive; invalid Lambert solution.")

        f = 1.0 - y_final / self.R1
        g = self.A * np.sqrt(y_final / self.mu)
        gdot = 1.0 - y_final / self.R2

        self.v1 = (1.0 / g) * (r2 - f * r1)
        self.v2 = (1.0 / g) * (gdot * r2 - r1)

if __name__ == "__main__":
    MU = 398600
    r1 = np.array([5000, 10000, 2100])
    r2 = np.array([-14600, 2500, 7000])
    dt = 3600

    sol = Lambert_Solver(MU, r1, r2, dt, prograde=True, tol=1e-8, max_iter=5000)
    print(sol.v1, sol.v2)