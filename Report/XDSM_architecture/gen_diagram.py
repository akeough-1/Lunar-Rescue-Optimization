import os
import pyxdsm.XDSM as xd

# Change `use_sfmath` to False to use computer modern
x = xd.XDSM(use_sfmath=True)

x.add_system("Orbit", xd.FUNC, "Orbit Propagator")
x.add_system("Lambert", xd.OPT, "Lambert Solver")
x.add_system("Burn", xd.FUNC, "Burn Propagator")

x.add_input("Orbit", "t_{wait}, tof")
x.add_input("Lambert", "tof")

x.connect("Orbit", "Lambert", "r_1, r_2")
x.connect("Orbit", "Burn", "r_1, r_2")
x.connect("Lambert", "Burn", "dV_1, dV_2")

x.add_output("Lambert", "dV", side="right")
x.add_output("Burn", "alt_{min}", side="right")

target_dir : str = os.path.dirname(os.path.abspath(__file__))

if not os.path.exists(target_dir):
    os.mkdir(target_dir)

x.write("arch", build=True, outdir=target_dir)