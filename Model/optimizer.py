import numpy as np
import openmdao.api as om

from helper_functions import cart_vector_norm
from orbit_calculator import Orbit, Kepl_Params, Earth
from vehicle_handler import Vehicle
from system import System
"""
Case 1:
    Objective: Total dV expenditure
    Constraints: separation < 100m
    Design Vars: wait time, intercept dV
    
Case 2:
    Objective: total time
    Constraints: dV < 1000m/s, separation < 100m
    Design Vars: wait time
"""

"""
Thoughts:
I need a way to search for the right wait time without including it in the optimizer.
There are too many local minimums and it's going to get stuck. 
Genetic Algorithm feels like the lore accurate choice.
"""

TARGET_ORBIT = Kepl_Params(8e7, 0.8, 35, 13, 87, 69)
INTERCEPTOR_ORBIT = Kepl_Params(5e7,0,0,0,0,0)

class Lambert_Opt(om.ExplicitComponent):
    def setup(self):
        self.add_input("wait_time", val=1.0)
        self.add_input("tof", val=1.0)

        self.add_output("dV", val=1.0)
        self.add_output("sep", val=1.0)

    def setup_partials(self):
        self.declare_partials("*", "*", method="fd", step=1.0, step_calc="abs")

    def compute(self, inputs, outputs, discrete_inputs=None, discrete_outputs=None):
        wait_time = float(inputs["wait_time"][0])
        tof = float(inputs["tof"][0])

        try:
            target = Vehicle(10, 5, 0, 0, Orbit(Earth, TARGET_ORBIT))
            interceptor = Vehicle(10, 5, 10, 0.1, Orbit(Earth, INTERCEPTOR_ORBIT))
        
            system = System(interceptor, target, Earth)
            system.pass_time(wait_time)
        
            system.lambert_solver(tof, tol = 1e-8, max_iter=5000)

            outputs["dV"] = system.dV
            outputs["sep"] = system.target_separation

        except ValueError:
            outputs["dV"] = 1e6
            outputs["sep"] = 1e8

# Baseline
target = Vehicle(10, 5, 0, 0, Orbit(Earth, TARGET_ORBIT))
interceptor = Vehicle(10, 5, 10, 0.1, Orbit(Earth, INTERCEPTOR_ORBIT))

system = System(interceptor, target, Earth)
system.pass_time(2e6)
system.lambert_solver(3e5, tol = 1e-8, max_iter=5000)
system.pass_time(3e5)
system.plot_system(1e4)

print(f"initial dV = {system.dV} m/s")
print(f"wait time = {2e6} s, transfer time = {3e5} s")

prob = om.Problem()
model = prob.model
model.add_subsystem("lambert_opt", Lambert_Opt(), promotes=["*"])
prob.driver = om.ScipyOptimizeDriver(optimizer="SLSQP", tol=1e-8)

prob.model.add_design_var("wait_time", lower=0.0, upper=1e7, scaler=1e-5)
prob.model.add_design_var("tof", lower=1000, upper=1e7, scaler=1e-5)

prob.model.add_objective("dV", scaler=1e-3)
prob.model.add_constraint("sep", upper=100.0, scaler=1e-3)

prob.setup()
prob.set_val("wait_time", 2e6)
prob.set_val("tof", 3e5)
prob.run_driver()

dv_opt = prob.get_val("dV")[0]
print(f"dV = {dv_opt} m/s")
wait_time_opt = prob.get_val("wait_time")[0]
tof_opt = prob.get_val("tof")[0]
print(f"wait time = {wait_time_opt} s, tof = {tof_opt} s")
sep_opt = prob.get_val("sep")[0]
print(f"separation = {sep_opt} m")

target = Vehicle(10, 5, 0, 0, Orbit(Earth, TARGET_ORBIT))
interceptor = Vehicle(10, 5, 10, 0.1, Orbit(Earth, INTERCEPTOR_ORBIT))

system = System(interceptor, target, Earth)
system.pass_time(wait_time_opt)
    
system.lambert_solver(tof_opt, tol = 1e-8, max_iter=5000)
system.pass_time(3e5)
system.plot_system(1e4)