import numpy as np
import openmdao.api as om
from pymoo.operators.sampling.lhs import LHS
from pymoo.termination.default import DefaultSingleObjectiveTermination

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
    def initialize(self):
        self.options.declare("interceptor", default=None, types=Vehicle)
        self.options.declare("target", default=None, types=Vehicle)

    def setup(self):
        self.interceptor : Vehicle = self.options["interceptor"]
        self.target : Vehicle = self.options["target"]

        self.add_input("wait_time", val=1.0)
        self.add_input("tof", val=1.0)

        self.add_output("dV", val=1.0)
        self.add_output("orbit_min", val=1.0)
        self.add_output("orbit_max", val=1.0)

    def compute(self, inputs, outputs, discrete_inputs=None, discrete_outputs=None):
        wait_time = float(inputs["wait_time"][0])
        tof = float(inputs["tof"][0])

        try:
            self.interceptor.orbit.reset()
            self.target.orbit.reset()
            print("reset orbit")

            system = System(self.interceptor, self.target, Earth)
            system.pass_time(wait_time)
        
            system.lambert_solver(tof, tol = 1e-8, max_iter=1000)

            outputs["dV"] = system.dV
            outputs["orbit_min"] = system.orbit_min
            outputs["orbit_max"] = system.orbit_max

        except ValueError:
            outputs["dV"] = 1e6
            outputs["orbit_min"] = -1e6 
            outputs["orbit_max"] = 1e6 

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
prob.model.add_subsystem("lambert_opt", Lambert_Opt(interceptor=interceptor, target=target), promotes=["*"])

prob.driver = om.pymooDriver()
prob.driver.options['optimizer'] = 'GA'
prob.driver.alg_settings['pop_size'] = 50
prob.driver.alg_settings['sampling'] = LHS()

prob.driver.run_settings['termination'] = DefaultSingleObjectiveTermination(
    xtol=1e-5, ftol=1e-4, cvtol=1e-6, period=5, n_max_gen=50
)

prob.model.add_design_var("wait_time", lower=0.0, upper=1e7, ref=1e6)
prob.model.add_design_var("tof", lower=1000, upper=1e7, ref=1e6)

prob.model.add_objective("dV", ref=1e3)
prob.model.add_constraint("orbit_min", lower=0.0, ref=1e6)
prob.model.add_constraint("orbit_max", upper=0.0, ref=1e6)

prob.setup()
prob.set_val("wait_time", 2e6)
prob.set_val("tof", 3e5)
prob.run_driver()

dv_opt = prob.get_val("dV")[0]
print(f"dV = {dv_opt} m/s")
wait_time_opt = prob.get_val("wait_time")[0]
tof_opt = prob.get_val("tof")[0]
print(f"wait time = {wait_time_opt} s, tof = {tof_opt} s")

target.orbit.reset()
interceptor.orbit.reset()
system = System(interceptor, target, Earth)
system.pass_time(wait_time_opt)
    
system.lambert_solver(tof_opt, tol = 1e-8, max_iter=5000)
system.pass_time(3e5)
system.plot_system(1e4)