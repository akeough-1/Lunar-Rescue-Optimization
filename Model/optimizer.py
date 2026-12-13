import numpy as np
from matplotlib import pyplot as plt
import openmdao.api as om
from pymoo.operators.sampling.lhs import LHS
from pymoo.termination.default import DefaultSingleObjectiveTermination
from pathlib import Path
from warnings import filterwarnings

from helper_functions import cart_vector_norm
from orbit_handler import Orbit, Kepl_Params, Grav_Body, EARTH_PARAMETERS, MOON_PARAMETERS
from vehicle_handler import Vehicle
from system import System

TARGET_ORBIT = Kepl_Params(2e6,0,0,0,0,0)
INTERCEPTOR_ORBIT = Kepl_Params(5e7,0,0,0,0,0)
RTOL = 1e-5
ATOL = 1e-7

# Ignore dV warnings from vechicle class
filterwarnings("ignore")

class Rendezvous_Opt(om.ExplicitComponent):
    def initialize(self):
        self.options.declare("system", default=None, types=System)
        self.options.declare("res_file", default=None)

    def setup(self):
        self.system : System = self.options["system"]

        self.add_input("wait_time", val=1.0)
        self.add_input("tof", val=1.0)
        self.add_input("dV_x", val=1.0)
        self.add_input("dV_y", val=1.0)
        self.add_input("dV_z", val=1.0)

        self.add_output("dV", val=1.0)
        self.add_output("separation", val=1.0)
        self.add_output("orbit_min", val=1.0)
        self.add_output("orbit_max", val=1.0)

    def setup_partials(self):
        # maybe this will get rid of that annoying error message (this function never run in GA)
        self.declare_partials("*", "*")

    def compute(self, inputs, outputs, discrete_inputs=None, discrete_outputs=None):
        wait_time = float(inputs["wait_time"][0])
        tof = float(inputs["tof"][0])

        dV = np.array([inputs["dV_x"][0], inputs["dV_y"][0], inputs["dV_z"][0]])

        self.system.reset()

        self.system.pass_time(wait_time, rtol=RTOL, atol=ATOL)
        self.system.vehicles["interceptor"].burn(dV)
        self.system.pass_time(tof, rtol=RTOL, atol=ATOL)
        dV2 = self.system.vehicles["target"].orbit.state_history[-1,3:] - self.system.vehicles["interceptor"].orbit.state_history[-1,3:]
        self.system.vehicles["interceptor"].burn(dV2)

        # calculate final separation
        sep_out = self.system.calculate_separation("interceptor", "target")
        outputs["separation"] = sep_out

        # calculate total impulse
        dV_out = cart_vector_norm(dV1) + cart_vector_norm(dV2)
        outputs["dV"] = dV_out

        # compare orbit to legal parameters about System central body
        bnds = self.system.vehicles["interceptor"].orbit.orbit_min_max()
        min_out = bnds.min - self.system.central_body.altitude_bounds.min
        max_out = bnds.max - self.system.central_body.altitude_bounds.max
        outputs["orbit_min"] = min_out
        outputs["orbit_max"] = max_out

        print(f"wait={wait_time}, tof={tof}, dV_x={dV[0]}, dV_y={dV[1]}, dV_z={dV[2]}, dV={dV_out}, separation={sep_out}, min_dist={min_out}, max_dist={max_out}", file=res)

# Baseline
print("Baseline: ")
base_wait = 1e6
base_tof = 5e5

system = System(Grav_Body("Earth", EARTH_PARAMETERS))
system.add_grav_body(Grav_Body("Moon", MOON_PARAMETERS, system, "Earth"))

target = Vehicle(0, Orbit(system, system.grav_bodies["Moon"]))
interceptor = Vehicle(10000, Orbit(system, system.central_body, Kepl_Params(5e7,0,0,0,0,0)))

system.add_vehicle(target, "target")
system.add_vehicle(interceptor, "interceptor")
dV1, sep = system.lambert_solver("interceptor", "target", base_wait, base_tof)
print(f"Intercept Burn = [{round(dV1[0],0)} {round(dV1[1],0)} {round(dV1[2],0)}] m/s, Separation = {round(sep/1e3,0)} km")
system.plot_system(traceback_time=1e7)

print(f"dV = {round(system.dV,2)} m/s")
print(f"Wait Time = {base_wait} s, Transfer Time = {base_tof} s")

# Optimization
out_dir = Path(f"{Path(__file__).stem}_out")
out_dir.mkdir(exist_ok=True)

filename = out_dir / "residuals.txt"
    
with open(filename, "w", encoding="utf-8") as res: 
    prob = om.Problem()
    prob.model.add_subsystem("rendezvous_opt", Rendezvous_Opt(system=system, res_file=res), promotes=["*"])

    prob.driver = om.pymooDriver()
    prob.driver.options['optimizer'] = 'GA'
    prob.driver.alg_settings['pop_size'] = 50
    prob.driver.alg_settings['sampling'] = LHS()

    prob.driver.run_settings['seed'] = 10
    prob.driver.run_settings['termination'] = DefaultSingleObjectiveTermination(
        xtol=1e-6, ftol=1e-6, cvtol=1e-6, period=5, n_max_gen=100
    )

    prob.model.add_design_var("wait_time", lower=0.0, upper=2e4, ref=1e3)
    prob.model.add_design_var("tof", lower=5e5, upper=6e5, ref=1e5)
    prob.model.add_design_var("dV_x", lower=-2e3, upper=4.5e3, ref=1e3)
    prob.model.add_design_var("dV_y", lower=-2e3, upper=4.5e3, ref=1e3)
    prob.model.add_design_var("dV_z", lower=-1e3, upper=1e3, ref=1e3)

    prob.model.add_objective("dV", ref=1e5)
    prob.model.add_constraint("separation", upper=1e3, ref=1e6)
    prob.model.add_constraint("orbit_min", lower=0.0, ref=1e6)
    prob.model.add_constraint("orbit_max", upper=0.0, ref=1e6)

    prob.setup()
    prob.set_val("wait_time", base_wait)
    prob.set_val("tof", base_tof)
    prob.set_val("dV_x", dV1[0])
    prob.set_val("dV_y", dV1[1])
    prob.set_val("dV_z", dV1[2])

    prob.run_driver()

# Confirmation
print("Solution: ")

dv_int_opt = np.array([prob.get_val("dV_x")[0], prob.get_val("dV_y")[0], prob.get_val("dV_z")[0]])
print(f"Intercept Impulse = {dv_int_opt} m/s")
dV_opt = prob.get_val("dV")[0]
print(f"Total Impulse = {dV_opt} m/s")
wait_time_opt = prob.get_val("wait_time")[0]
tof_opt = prob.get_val("tof")[0]
print(f"Wait Time = {wait_time_opt} s, TOF = {tof_opt} s")
sep_opt = prob.get_val("separation")[0]
print(f"Final Separation = {round(sep_opt/1000,0)} km")

system.plot_system(1e6, 1)
plt.show()