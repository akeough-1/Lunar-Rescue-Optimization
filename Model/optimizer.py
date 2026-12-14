import numpy as np
from matplotlib import pyplot as plt
import openmdao.api as om
from pymoo.operators.sampling.lhs import LHS
from pymoo.operators.mutation.pm import PM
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
filterwarnings("error", category=RuntimeWarning)

class LambertComp(om.ExplicitComponent):
    def initialize(self):
        self.options.declare("system", default=None, types=System)

    def setup(self):
        self.add_input("wait_time", val=1.0)
        self.add_input("tof", val=1.0)

        self.add_output("dV_lambert", val=np.zeros(3))

    def setup_partials(self):
        self.declare_partials("*", "*")

    def compute(self, inputs, outputs):
        system: System = self.options["system"]
        wait_time = float(inputs["wait_time"][0])
        tof = float(inputs["tof"][0])

        try:
            dV_lambert, sep = system.lambert_solver("interceptor", "target", wait_time, tof)
            print(sep)
        except ValueError:
            dV_lambert = np.full(3, 1e6)

        outputs["dV_lambert"] = dV_lambert

class PropagateComp(om.ExplicitComponent):
    def initialize(self):
        self.options.declare("system", default=None, types=System)
        self.options.declare("res_file", default=None)

    def setup(self):
        self.add_input("wait_time", val=1.0)
        self.add_input("tof", val=1.0)
        self.add_input("dV_lambert", val=np.zeros(3))
        self.add_input("dV_adjust", val=np.zeros(3))

        self.add_output("dV", val=1.0)
        self.add_output("separation", val=1.0)

    def setup_partials(self):
        self.declare_partials("*", "*")

    def compute(self, inputs, outputs):
        system: System = self.options["system"]
        wait_time = float(inputs["wait_time"][0])
        tof = float(inputs["tof"][0])

        dV1 = inputs["dV_lambert"] + inputs["dV_adjust"]

        system.reset()
        system.pass_time(wait_time, rtol=RTOL, atol=ATOL)
        system.vehicles["interceptor"].burn(dV1)
        system.pass_time(tof, rtol=RTOL, atol=ATOL)

        dV2 = (system.vehicles["target"].orbit.state_history[-1, 3:] - system.vehicles["interceptor"].orbit.state_history[-1, 3:])
        system.vehicles["interceptor"].burn(dV2)

        sep_out = system.calculate_separation("interceptor", "target")
        dV_out = cart_vector_norm(dV1) + cart_vector_norm(dV2)

        outputs["separation"] = sep_out
        outputs["dV"] = dV_out

        res_file = self.options["res_file"]
        if res_file is not None:
            print(f"wait={wait_time}, tof={tof}, dV={dV_out}, separation={sep_out}",file=res_file)

# Baseline
print("Baseline: ")
base_wait = 1e2
base_tof = 5e5

system = System(Grav_Body("Earth", EARTH_PARAMETERS))
system.add_grav_body(Grav_Body("Moon", MOON_PARAMETERS, system, "Earth"))

target = Vehicle(0, Orbit(system, system.grav_bodies["Moon"], TARGET_ORBIT))
interceptor = Vehicle(10000, Orbit(system, system.central_body, INTERCEPTOR_ORBIT))
int_period = 2*np.pi*np.sqrt((interceptor.orbit.kepl_params.a)**3/system.central_body.mu)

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


    rendezvous_group = om.Group()
    rendezvous_group.add_subsystem("lambert", LambertComp(system=system), promotes=["*"])
    rendezvous_group.add_subsystem("propagate", PropagateComp(system=system, res_file=res), promotes=["*"])

    prob.model.add_subsystem("rendezvous", rendezvous_group, promotes=["*"])

    prob.driver = om.pymooDriver()
    prob.driver.options['optimizer'] = 'GA'
    prob.driver.alg_settings['pop_size'] = 100
    prob.driver.alg_settings['sampling'] = LHS()
    prob.driver.alg_settings['mutation'] = PM(prob=1.0, prob_var=0.4, eta=10)

    prob.driver.run_settings['seed'] = 10
    prob.driver.run_settings['verbose'] = True
    prob.driver.run_settings['termination'] = DefaultSingleObjectiveTermination(
        xtol=1e-8, ftol=1e-6, cvtol=0.0, period=40, n_max_gen=50
    )

    prob.model.add_design_var("wait_time", lower=0.0, upper=int_period, ref=1e5)
    prob.model.add_design_var("tof", lower=5e5, upper=6e5, ref=1e5)
    prob.model.add_design_var("dV_adjust", lower=np.array([-250,-250,-50]), upper=np.array([250,250,50]), ref=np.array([100,100,10]))

    prob.model.add_objective("dV", ref=1e3)
    prob.model.add_constraint("separation", upper=1e3, ref=1e3)

    prob.setup()
    prob.set_val("wait_time", base_wait)
    prob.set_val("tof", base_tof)
    prob.set_val("dV_adjust", np.zeros(3))
    prob.run_driver()

# Confirmation
print("Solution: ")

#dv_int_opt = np.array([prob.get_val("delta_vx")[0], prob.get_val("delta_vy")[0], prob.get_val("delta_vz")[0]])
#print(f"Intercept Impulse = {dv_int_opt} m/s")
dV_opt = prob.get_val("dV")[0]
print(f"Total Impulse = {dV_opt} m/s")
wait_time_opt = prob.get_val("wait_time")[0]
tof_opt = prob.get_val("tof")[0]
print(f"Wait Time = {wait_time_opt} s, TOF = {tof_opt} s")
sep_opt = prob.get_val("separation")[0]
print(f"Final Separation = {round(sep_opt/1000,0)} km")

system.plot_system(1e6, 1)
plt.show()