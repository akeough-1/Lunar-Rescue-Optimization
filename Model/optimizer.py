import numpy as np
import openmdao.api as om
from pymoo.operators.sampling.lhs import LHS
from pymoo.termination.default import DefaultSingleObjectiveTermination
from pathlib import Path

from helper_functions import cart_vector_norm
from orbit_calculator import Orbit, Kepl_Params, Earth
from vehicle_handler import Vehicle
from system import System

TARGET_ORBIT = Kepl_Params(8e7, 0.8, 35, 13, 87, 69)
INTERCEPTOR_ORBIT = Kepl_Params(5e7,0,0,0,0,0)

class Lambert_Opt(om.ExplicitComponent):
    def initialize(self):
        self.options.declare("system", default=None, types=System)
        self.options.declare("res_file", default=None)

    def setup(self):
        self.system : System = self.options["system"]

        self.add_input("wait_time", val=1.0)
        self.add_input("tof", val=1.0)

        self.add_output("dV", val=1.0)
        self.add_output("orbit_min", val=1.0)
        self.add_output("orbit_max", val=1.0)

    def compute(self, inputs, outputs, discrete_inputs=None, discrete_outputs=None):
        wait_time = float(inputs["wait_time"][0])
        tof = float(inputs["tof"][0])

        try:
            self.system.reset()
        
            self.system.lambert_solver(wait_time, tof, tol = 1e-8, max_iter=1000)

            dV_out = self.system.dV
            min_out = self.system.orbit_min
            max_out = self.system.orbit_max

        except ValueError:
            dV_out = 1e6
            min_out = -1e6 
            max_out = 1e6 

        outputs["dV"] = dV_out
        outputs["orbit_min"] = min_out
        outputs["orbit_max"] = max_out

        print(f"wait={wait_time}, tof={tof}, dV={dV_out}, min_dist={min_out}, max_dist={max_out}", file=res)

# Baseline
target = Vehicle(10, 5, 0, 0, Orbit(Earth, TARGET_ORBIT))
interceptor = Vehicle(10, 5, 10, 0.1, Orbit(Earth, INTERCEPTOR_ORBIT))

base_wait = 2e6
base_tof = 4e5

system = System(interceptor, target, Earth)
system.lambert_solver(base_wait, base_tof, tol = 1e-8, max_iter=5000)
system.pass_time(3e5)
system.plot_system(1e4)

print(f"initial dV = {system.dV} m/s")
print(f"wait time = {base_wait} s, transfer time = {base_tof} s")

filename = Path(__file__).stem + "_out/residuals.txt"
with open(filename, "w", encoding="utf-8") as res: 
    prob = om.Problem()
    prob.model.add_subsystem("lambert_opt", Lambert_Opt(system=system, res_file=res), promotes=["*"])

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
    prob.set_val("wait_time", base_wait)
    prob.set_val("tof", base_tof)

    prob.run_driver()

dv_opt = prob.get_val("dV")[0]
print(f"dV = {dv_opt} m/s")
wait_time_opt = prob.get_val("wait_time")[0]
tof_opt = prob.get_val("tof")[0]
print(f"wait time = {wait_time_opt} s, tof = {tof_opt} s")

system.reset()
system.lambert_solver(wait_time_opt, tof_opt, tol = 1e-8, max_iter=5000)
system.pass_time(3e5)
system.plot_system(1e4)