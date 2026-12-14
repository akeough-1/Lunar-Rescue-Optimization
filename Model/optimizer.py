import numpy as np
import openmdao.api as om
from matplotlib import pyplot as plt
from pymoo.operators.sampling.lhs import LHS
from pymoo.termination.default import DefaultSingleObjectiveTermination

from orbit_handler import Orbit, Grav_Body, Kepl_Params, EARTH_PARAMETERS, MOON_PARAMETERS
from vehicle_handler import Vehicle
from system import System

TARGET_ORBIT = Kepl_Params(8e7, 0.8, 35, 13, 87, 69)
INTERCEPTOR_ORBIT = Kepl_Params(5e7,0,0,0,0,0)

LAMBERT_TOL = 1e-8
LAMBERT_MAX_ITER = 5000

class Lambert_Opt(om.ExplicitComponent):
    def initialize(self):
        self.options.declare("system", default=None, types=System)

    def setup(self):
        self.system : System = self.options["system"]

        self.add_input("wait_time", val=1.0)
        self.add_input("tof", val=1.0)

        self.add_output("dV", val=1.0)
        self.add_output("orbit_min", val=1.0)
        self.add_output("orbit_max", val=1.0)

        # not used for optimization
        self.add_output("dV1", val=np.zeros(3))
        self.add_output("dV2", val=np.zeros(3))

    def setup_partials(self):
        self.declare_partials("*", "*")

    def compute(self, inputs, outputs, discrete_inputs=None, discrete_outputs=None):
        wait_time = float(inputs["wait_time"][0])
        tof = float(inputs["tof"][0])

        try:
            self.system.reset()
            system.pass_time(wait_time)
            dV1, dV2, min, max = system.lambert_solver("interceptor", "target", wait_time, tof, tol=LAMBERT_TOL, max_iter=LAMBERT_MAX_ITER)

            outputs["dV"] = system.dV
            outputs["orbit_min"] = min
            outputs["orbit_max"] = max

        except ValueError:
            outputs["dV"] = 1e6
            outputs["orbit_min"] = -1e6 
            outputs["orbit_max"] = 1e6 

        outputs["dV1"] = dV1
        outputs["dV2"] = dV2

# Baseline
print("Baseline: ")
base_wait = 1e3
base_tof = 1e4
system = System(Grav_Body("Earth", EARTH_PARAMETERS))
system.add_grav_body(Grav_Body("Moon", MOON_PARAMETERS, system, "Earth"))

target = Vehicle(0, Orbit(system, system.grav_bodies["Moon"]))
interceptor = Vehicle(10000, Orbit(system, system.grav_bodies["Moon"], Kepl_Params(2e7,0,0,0,0,0)))

system.add_vehicle(target, "target")
system.add_vehicle(interceptor, "interceptor")
system.lambert_solver("interceptor", "target", base_wait, base_tof, tol=LAMBERT_TOL, max_iter=LAMBERT_MAX_ITER)
system.plot_system(traceback_time=1e4, fig_num=0)

print(f"initial dV = {system.dV} m/s")
print(f"wait time = {base_wait} s, transfer time = {base_tof} s")

prob = om.Problem()
prob.model.add_subsystem("lambert_opt", Lambert_Opt(system=system), promotes=["*"])

prob.driver = om.pymooDriver()
prob.driver.options['optimizer'] = 'GA'
prob.driver.alg_settings['pop_size'] = 50
prob.driver.alg_settings['sampling'] = LHS()

prob.driver.run_settings['termination'] = DefaultSingleObjectiveTermination(
    xtol=1e-5, ftol=1e-4, cvtol=1e-6, period=5, n_max_gen=50
)

prob.model.add_design_var("wait_time", lower=0.0, upper=1e5, ref=1e4)
prob.model.add_design_var("tof", lower=100, upper=1e5, ref=1e4)

prob.model.add_objective("dV", ref=1e3)
prob.model.add_constraint("orbit_min", lower=0.0, ref=1e6)
prob.model.add_constraint("orbit_max", upper=0.0, ref=1e6)

prob.setup()
prob.set_val("wait_time", base_wait)
prob.set_val("tof", base_tof)
prob.run_driver()

# Optimized Design
print("Optimized Design")

dv_opt = prob.get_val("dV")[0]
print(f"dV = {dv_opt} m/s")
wait_time_opt = prob.get_val("wait_time")[0]
tof_opt = prob.get_val("tof")[0]
print(f"wait time = {wait_time_opt} s, tof = {tof_opt} s")

dV1_opt = prob.get_val("dV1")
dV2_opt = prob.get_val("dV2")

system.reset()
system.pass_time(wait_time_opt)
system.vehicles["interceptor"].burn(dV1_opt)
system.pass_time(tof_opt)
system.plot_system(1e4, fig_num=1)

plt.show()